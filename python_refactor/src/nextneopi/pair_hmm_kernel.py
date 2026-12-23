"""CUDA C++ source for the single-precision forward recurrence.

The caller computes transition rows, the final split logarithm and all double
precision fallbacks on the CPU using the release functions.
"""

SOURCE = r"""
struct State { float m, i, d; };
struct Weights { float b, correct, error, stay, ins, del, extend, close; };

__device__ __forceinline__ float normal(float v) {
    return v >= 0x1p-126f ? v : 0.0f;
}

__device__ __forceinline__ State advance(State diag, State up, State left, Weights w, float base) {
    const bool same = (w.b == base) || (w.b == 78.0f) || (base == 78.0f);
    float mi = __fmaf_rn(diag.i, w.close, __fmul_rn(diag.m, w.stay));
    float m = __fmul_rn(__fmaf_rn(diag.d, w.close, mi), same ? w.correct : w.error);
    float i = __fmaf_rn(up.i, w.extend, __fmul_rn(up.m, w.ins));
    float d = __fmaf_rn(left.d, w.extend, __fmul_rn(left.m, w.del));
    return State{normal(m), normal(i), normal(d)};
}

// One warp per read/haplotype pair. Lane n computes a vertical strip one
// column behind lane n-1. The final row accumulates strictly left to right.
template<int ROWS>
__device__ __forceinline__ float forward(const Weights *rows, int height,
                                         const unsigned char *bases, int width) {
    int lane = threadIdx.x & 31;
    int last = (height - 1) / ROWS;
    int tail = (height - 1) % ROWS;
    float prior = __fdiv_rn(0x1p120f, float(width));
    State left[ROWS];
    Weights w[ROWS];
    #pragma unroll
    for (int k = 0; k < ROWS; ++k) {
        int r = lane * ROWS + k;
        w[k] = rows[r < height ? r : 0];
        left[k] = State{0.f, 0.f, 0.f};
    }
    State prev = {0.f, 0.f, lane == 0 ? prior : 0.f};
    float sm = 0.f, si = 0.f;
    for (int step = 0; step < width + last; ++step) {
        int col = step - lane;
        State top = {__shfl_up_sync(0xffffffffU, left[ROWS-1].m, 1),
                     __shfl_up_sync(0xffffffffU, left[ROWS-1].i, 1),
                     __shfl_up_sync(0xffffffffU, left[ROWS-1].d, 1)};
        if (lane == 0) top = State{0.f, 0.f, prior};
        if (col >= 0 && col < width && lane <= last) {
            float base = float(bases[col]);
            State diag = prev;
            prev = top;
            #pragma unroll
            for (int k = 0; k < ROWS; ++k) {
                State value = advance(diag, top, left[k], w[k], base);
                diag = left[k];
                top = value;
                left[k] = value;
                if (tail == k) {
                    sm = __fadd_rn(sm, value.m);
                    si = __fadd_rn(si, value.i);
                }
            }
        }
    }
    return __shfl_sync(0xffffffffU, __fadd_rn(sm, si), last);
}

extern "C" __global__ void likelihood(const Weights *rows, const unsigned char *bases,
                 const int *rstart, const int *hstart, int n, int h, float *result) {
    int index = (blockIdx.x * blockDim.x + threadIdx.x) >> 5;
    if (index >= n*h) return;
    int read = index / h, hap = index % h;
    int nr = rstart[read+1] - rstart[read];
    int nh = hstart[hap+1] - hstart[hap];
    rows += rstart[read];
    bases += hstart[hap];
    float p;
    if (nr <= 64) p = forward<2>(rows,nr,bases,nh);
    else if (nr <= 96) p = forward<3>(rows,nr,bases,nh);
    else if (nr <= 128) p = forward<4>(rows,nr,bases,nh);
    else p = forward<5>(rows,nr,bases,nh);
    if ((threadIdx.x & 31)==0) result[index] = p;
}
"""
