// Optional fast path over immutable BAM byte strings. No BAM or VCF decoding.
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <algorithm>
#include <cstdint>
#include <climits>
#include <cstring>

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define USE_SIMD 1
#endif

namespace {
using I=Py_ssize_t;
using U=unsigned char;
struct Inputs {
    const U *ref, *bases, *qual;
    I n, len, qlen, start;

    bool valid() const {
        // BAM windows are far smaller. Keep all indexing arithmetic in range.
        if (len!=qlen || len>INT_MAX || n>INT_MAX || start<INT_MIN || start>INT_MAX) {
            PyErr_SetString(PyExc_ValueError, "invalid alignment dimensions");
            return false;
        }
        return true;
    }
    bool parse(PyObject* args) {
        return PyArg_ParseTuple(args, "y#y#y#n", &ref,&n,&bases,&len,&qual,&qlen,&start) && valid();
    }
};
inline bool acgt(U c) {
    return c=='A' || c=='C' || c=='G' || c=='T';
}

// The ungapped penalty treats non-ACGT as unknown. Aligned mismatch
// penalties deliberately count them, but exclude reference overhangs.
static PyObject* scores(PyObject*, PyObject* args) {
    Inputs x;
    if (!x.parse(args)) return nullptr;
    I raw=0, aligned=0;
    for (I j=0; j<x.len; ++j) {
        I k=x.start+j;
        if (k<0 || k>=x.n) { if (raw<=INT_MAX) raw+=99; }
        else if (x.bases[j]!=x.ref[k]) {
            aligned+=x.qual[j];
            if (raw<=INT_MAX && acgt(x.bases[j]) && acgt(x.ref[k])) raw+=x.qual[j];
        }
    }
    return Py_BuildValue("nn", raw, aligned);
}

static I cost(const Inputs& x, I pos, I cutoff) {
    I score=0;
    if (pos>=0 && pos+x.len<=x.n) {
        const U *p=x.ref+pos;
        for (I j=0;j<x.len;++j) {
            if (x.bases[j]!=p[j] && acgt(p[j]) && acgt(x.bases[j])) {
                score+=x.qual[j];
                if (score>cutoff) break;
            }
        }
    } else {
        for (I j=0;j<x.len;++j) {
            I k=pos+j;
            if (k<0 || k>=x.n) score+=99;
            else if (x.bases[j]!=x.ref[k] && acgt(x.ref[k]) && acgt(x.bases[j]))
                score+=x.qual[j];
            if (score>cutoff) break;
        }
    }
    return score;
}

#ifdef USE_SIMD
// Score 32 adjacent full-length alignments. Costs never decrease. If all
// lanes reach the current best there cannot be a strict improvement.
// The caller caps the threshold at UINT16_MAX by dispatching larger
// scores to the scalar search. Saturated lanes are therefore never chosen.
__attribute__((target("avx512f,avx512bw")))
static I scan32(const Inputs& x, I& pos, I& score) {
    I k=0;
    for (; score && k+32<=x.n-x.len+1; k+=32) {
        __m512i costs=_mm512_setzero_si512();
        const __m512i cap=_mm512_set1_epi16(static_cast<short>(score));
        for (I j=0;j<x.len;++j) {
            U b=x.bases[j];
            if (!acgt(b) || x.qual[j]==0) continue;
            __m512i ref=_mm512_cvtepu8_epi16(_mm256_loadu_si256(
                                reinterpret_cast<const __m256i*>(x.ref+k+j)));
            __mmask32 valid=_mm512_cmpeq_epi16_mask(ref,_mm512_set1_epi16('A'))
                          | _mm512_cmpeq_epi16_mask(ref,_mm512_set1_epi16('C'))
                          | _mm512_cmpeq_epi16_mask(ref,_mm512_set1_epi16('G'))
                          | _mm512_cmpeq_epi16_mask(ref,_mm512_set1_epi16('T'));
            __mmask32 diff=valid & _mm512_cmpneq_epi16_mask(ref,_mm512_set1_epi16(b));
            costs=_mm512_mask_adds_epu16(costs,diff,costs,_mm512_set1_epi16(x.qual[j]));
            if ((j&3)==3 && !_mm512_cmplt_epu16_mask(costs,cap)) break;
        }
        unsigned winners=_mm512_cmplt_epu16_mask(costs,cap);
        if (!winners) continue;
        alignas(64) uint16_t values[32];
        _mm512_store_si512(values,costs);
        while (winners) {
            unsigned i=__builtin_ctz(winners);
            if (values[i]<score) {pos=k+i; score=values[i];}
            winners&=winners-1;
        }
    }
    return k;
}
#endif

static PyObject* best(PyObject*, PyObject* args) {
    Inputs x;
    if (!x.parse(args)) return nullptr;
    I pos=x.start, score=cost(x,pos,INT_MAX);
    const I stop=std::max(x.start,x.n-x.len+1);
    I first=std::min<I>(0,x.start+1);
#ifdef USE_SIMD
    if (first==0 && score>0 && score<=UINT16_MAX && __builtin_cpu_supports("avx512bw"))
        first=scan32(x,pos,score);
#endif
    for (I k=first; score && k<stop; ++k) {
        if (k==x.start) continue;
        I v=cost(x,k,score);
        if (v<score) {score=v; pos=k;}
    }
    return Py_BuildValue("nn",pos,score);
}

// Called only for one ungapped match covering the full read.
// The old loop breaks on an out-of-range position; the new loop skips it.
static PyObject* accumulate(PyObject*, PyObject* args) {
    Inputs x;
    I updated;
    PyObject* obj;
    if (!PyArg_ParseTuple(args,"y#y#y#nnO",&x.ref,&x.n,&x.bases,&x.len,&x.qual,&x.qlen,&x.start,&updated,&obj)
        || !x.valid()) return nullptr;
    if (!x.n) Py_RETURN_NONE;  // Empty references have no tally positions.
    Py_buffer buf{};
    if (PyObject_GetBuffer(obj,&buf,PyBUF_WRITABLE|PyBUF_FORMAT|PyBUF_C_CONTIGUOUS)<0)
        return nullptr;
    if (updated<INT_MIN || updated>INT_MAX || buf.len!=I(4*sizeof(long long))*x.n ||
        !buf.format || std::strcmp(buf.format,"q") || buf.itemsize!=sizeof(long long) ||
        reinterpret_cast<uintptr_t>(buf.buf)%alignof(long long)) {
        PyBuffer_Release(&buf);
        PyErr_SetString(PyExc_ValueError,"invalid entropy buffer");
        return nullptr;
    }
    auto *a=static_cast<long long*>(buf.buf);
    for (I j=0;j<x.len;++j) {
        I k=x.start+j;
        if (k<0 || k>=x.n) break;
        a[k]+=x.qual[j];
        if (x.bases[j]!=x.ref[k]) a[x.n+k]+=x.qual[j];
    }
    for (I j=0;j<x.len;++j) {
        I k=updated+j;
        if (k<0 || k>=x.n) continue;
        a[2*x.n+k]+=x.qual[j];
        if (x.bases[j]!=x.ref[k]) a[3*x.n+k]+=x.qual[j];
    }
    PyBuffer_Release(&buf);
    Py_RETURN_NONE;
}
PyMethodDef methods[]={
    {"scores",scores,METH_VARARGS,nullptr},
    {"best",best,METH_VARARGS,nullptr},
    {"accumulate",accumulate,METH_VARARGS,nullptr},
    {nullptr,nullptr,0,nullptr}
};
PyModuleDef module={PyModuleDef_HEAD_INIT,"_realign_scores",nullptr,-1,methods};
}
PyMODINIT_FUNC PyInit__realign_scores() { return PyModule_Create(&module); }
