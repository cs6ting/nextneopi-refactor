// Independent lanes of _baq_array._banded for interior single-block reads.
// Each lane uses the same double-precision evaluation order. Do not enable
// contraction or reassociation. All other shapes use the scalar code.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <new>
#include <memory>

namespace {
using Vec = double __attribute__((vector_size(64)));
using Byte = unsigned char;
constexpr int lanes = 8;

struct Cell { Vec m, i, d; };
struct Row {
    Cell f[17];
    Vec emission[15], scale;
    int first, size;
    Byte score[lanes];
};
struct Back { Vec m, i; };

double base(Byte value) {
    return (value == 'A' || value == 'C' || value == 'G' || value == 'T') ? value : 0;
}

bool packet(int n, const Byte *data, Byte *dst, const float *errors, double open, double ext,
            Row *rows, Vec *ref) {
    const int length = n + 6, stride = n * 3 + 6;
    const double stop = 1.0 / (2 * n + 2);
    const double mm = (1 - 2 * open) * (1 - stop), mi = open * (1 - stop);
    const double im = (1 - ext) * (1 - stop), ii = ext * (1 - stop), dm = 1 - ext;
    const double begin_m = (1 - open) / length, begin_i = 0.25 * open / length;
    const Vec zero{};
    for (int j = 0; j < length; ++j)
        for (int l = 0; l < lanes; ++l)
            ref[j][l] = base(data[l * stride + j]);

    for (int i = 0; i < n; ++i) {
        Row &r = rows[i];
        const int a = std::max(0, i - 7);
        const int size = std::min(length, i + 8) - a;
        r.first = a;
        r.size = size;
        r.f[0] = r.f[size+1] = Cell{zero,zero,zero};
        Vec query, e;
        for (int l = 0; l < lanes; ++l) {
            const Byte *q = data + l * stride + length;
            query[l] = base(q[i]);
            e[l] = errors[q[n+i]];
        }
        Vec correct = 1.0 - e, wrong = e * 0.33333333333;
        for (int j = 0; j < size; ++j) {
            Vec symbol = ref[a+j];
            Vec p = (symbol == query) ? correct : wrong;
            r.emission[j] = ((symbol == zero) | (query == zero)) ? (zero+1.0) : p;
        }
        Vec total{};
        if (!i) {
            for (int j = 1; j <= size; ++j) {
                Vec m = r.emission[j-1] * begin_m;
                r.f[j] = {m, zero + begin_i, zero};
                total += m + begin_i;
            }
        } else {
            const Row &prev = rows[i-1];
            Vec inv = 1.0 / prev.scale;
            Vec mm1 = mm * inv, im1 = im * inv, dm1 = dm * inv;
            Vec mi1 = (0.25 * mi) * inv, ii1 = (0.25 * ii) * inv;
            Vec left_m{}, left_d{};
            int shift = a - prev.first;
            for (int j = 1; j <= size; ++j) {
                const Cell &b = prev.f[j+shift-1], &u = prev.f[j+shift];
                Vec m = r.emission[j-1] * (mm1*b.m + im1*b.i + dm1*b.d);
                Vec ins = mi1*u.m + ii1*u.i;
                Vec d = mi*left_m + ext*left_d;
                r.f[j] = {m, ins, d};
                left_m = m; left_d = d;
                total += m + ins + d;
            }
        }
        for (int l=0; l<lanes; ++l)
            if (!(total[l]>0 && std::isfinite(total[l]))) return false;
        r.scale = total;
    }

    const Row &last = rows[n-1];
    Vec end{};
    for (int j=1; j<=last.size; ++j)
        end += (last.f[j].m/last.scale)*stop + (last.f[j].i/last.scale)*stop;
    for (int l=0; l<lanes; ++l)
        if (!(end[l]>0 && std::isfinite(end[l]))) return false;
    Vec final = stop / last.scale / end;
    Back buf[2][18]{};
    Back *curr=buf[0], *next=buf[1];
    for (int j=1; j<=last.size; ++j) curr[j] = {final,final};

    for (int i=n-1; i>=0; --i) {
        Row &r=rows[i];
        Vec inv=1.0/r.scale, best{}, expected{}, sum{};
        for (int j=1; j<=r.size; ++j) {
            Vec m=inv*r.f[j].m*curr[j].m;
            Vec ins=inv*r.f[j].i*curr[j].i;
            sum += m + ins;
            // A strict improvement selects the first maximum. At a tie
            // between the two states, match takes precedence.
            if (r.first+j-1==i+3)
                expected=((m>best)&(ins<=m)) ? m : zero;
            Vec candidate=(ins>m) ? ins : m;
            best=(candidate>best) ? candidate : best;
        }
        for (int l=0; l<lanes; ++l) {
            int phred=0;
            if (sum[l]>0 && expected[l]>0 && expected[l]==best[l]) {
                double p=std::min(1.0,best[l]/sum[l]);
                phred=p<1 ? int(-4.343*std::log1p(-p)+0.499) : 99;
            }
            r.score[l]=phred>100 ? 99 : phred;
        }
        if (!i) break;
        Row &prev=rows[i-1];
        Vec right{};
        Vec scale=1.0/prev.scale;
        int shift=prev.first-r.first;
        next[0]=next[prev.size+1]=Back{zero,zero};
        for (int j=prev.size; j>=1; --j) {
            int k=j+shift;
            Vec m=(k>=0 && k<r.size) ? r.emission[k]*curr[k+1].m : zero;
            Vec ins=0.25*curr[k].i;
            Vec x=mm*m + mi*ins + mi*right;
            Vec y=im*m + ii*ins;
            right=(i>1) ? dm*m + ext*right : zero;
            next[j]={x*scale,y*scale};
        }
        std::swap(curr,next);
    }
    for (int l=0; l<lanes; ++l) {
        const Byte *q=data+l*stride+length+n;
        Byte *out=dst+l*n;
        Byte best=0;
        for (int i=0; i<n; ++i) {
            best=std::max(best,rows[i].score[l]);
            out[i]=std::min(best,q[i]);
        }
        best=0;
        for (int i=n-1; i>=0; --i) {
            best=std::max(best,rows[i].score[l]);
            out[i]=std::min(out[i],best);
        }
    }
    return true;
}
}

extern "C" int seqz_batch(int n, int count, const Byte *data, Byte *dst,
                          const float *errors, double open, double ext) {
    if (n<8 || n>1000 || count<8 || count>8192 || count%8 || !data || !dst || !errors) return 0;
    std::unique_ptr<Row[]> rows(new(std::nothrow) Row[n]);
    std::unique_ptr<Vec[]> ref(new(std::nothrow) Vec[n+6]);
    if (!rows || !ref) return 0;
    for (int i=0; i<count; i+=lanes)
        if (!packet(n,data+i*(3*n+6),dst+i*n,errors,open,ext,rows.get(),ref.get())) return 0;
    return 1;
}
