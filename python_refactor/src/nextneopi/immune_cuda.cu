// Optional bounded local-alignment scores for the human RNA preset.
#include <cuda_runtime.h>
#include <stdint.h>
#include <stddef.h>

// One warp per alignment. Each lane holds 16 contiguous columns in registers.
// An adjacent lane starts one query row later and receives its left boundary
// via a warp shuffle. Packed maxima preserve the earliest row and column.
static __global__ void score(const unsigned char *queries, int pitch, int n,
                      const unsigned char *refs, int columns, int lanes,
                      unsigned *out) {
    int pair = (blockIdx.x * blockDim.x + threadIdx.x) / 32;
    if (pair >= n * lanes) return;
    int lane = threadIdx.x & 31;
    int subj = pair % lanes;
    const unsigned char *query = queries + (pair / lanes) * pitch;
    int len = query[0] + 256 * int(query[1]);
    int top[16] = {};
    unsigned char bases[16];
    #pragma unroll
    for (int k = 0; k < 16; ++k) {
        int col = 16 * lane + k;
        bases[k] = col < columns ? refs[col * lanes + subj] : 0;
    }
    int left = 0, prev = 0, best = 0, end = 0;
    for (int t = 0; t < len + 31; ++t) {
        int row = t - lane;
        int from_prev = __shfl_up_sync(0xffffffff, left, 1);
        if (row < 0 || row >= len) continue;
        int diagonal = prev;
        prev = left = lane ? from_prev : 0;
        int b = query[2 + row];
        int symbol = b == 'N' ? -1 : b;
        #pragma unroll
        for (int k = 0; k < 16; ++k) {
            int above = top[k];
            int sub = diagonal + (symbol == bases[k] ? 5 : -11);
            left = max(0, max(sub, max(left, above) - 21));
            top[k] = left;
            diagonal = above;
            if (left > best && best < 255) {
                best = min(255, left);
                end = ((row + 1) << 12) | (lane * 16 + k + 1);
            }
        }
    }
    // Scores above 255 cannot precede the first saturated cell.
    unsigned peak = (unsigned(best) << 24) | (0xffffff - end);
    unsigned highest = __reduce_max_sync(0xffffffff, peak);
    if (lane == 0) out[pair] = highest;
}

struct State {
    unsigned char *query, *ref;
    unsigned *out;
    int pitch, capacity, columns, lanes;
};
#define TRY(call) do { cudaError_t e = (call); if(e != cudaSuccess) return (int)e; } while(0)

extern "C" int immune_init(State **handle, const unsigned char *refs, int columns, int lanes,
                    int capacity, int pitch) {
    if(columns < 1 || columns > 512 || pitch < 3 || pitch > 4097 || lanes < 1 ||
       lanes > 4096 || capacity < 1 || capacity > 4096) return -1;
    State *s = new State{nullptr, nullptr, nullptr, pitch, capacity, columns, lanes};
    *handle = s;
    TRY(cudaMalloc(&s->query, capacity * pitch));
    TRY(cudaMalloc(&s->ref, columns * lanes));
    TRY(cudaMalloc(&s->out, 4 * capacity * lanes));
    TRY(cudaMemcpy(s->ref, refs, columns * lanes, cudaMemcpyHostToDevice));
    return 0;
}
extern "C" int immune_batch(State *s, const unsigned char *q, int n, unsigned *out) {
    if(n <= 0 || n > s->capacity) return -1;
    for (int i=0; i<n; ++i) {
        const auto row = q + i*s->pitch;
        if(row[0] + 256*int(row[1]) > s->pitch - 2) return -1;
    }
    TRY(cudaMemcpy(s->query, q, n*s->pitch, cudaMemcpyHostToDevice));
    score<<<(n*s->lanes + 3)/4,128>>>(s->query,s->pitch,n,s->ref,s->columns,s->lanes,s->out);
    TRY(cudaGetLastError());
    TRY(cudaMemcpy(out, s->out, 4*n*s->lanes, cudaMemcpyDeviceToHost));
    return 0;
}
extern "C" void immune_destroy(State *s) {
    if(s) {cudaFree(s->query); cudaFree(s->ref); cudaFree(s->out); delete s;}
}
