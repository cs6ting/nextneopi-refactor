// The overlap loop mirrors trim_stream_kernel._one. All other work stays on the host.
#include <cuda_runtime.h>
#include <stdint.h>

__global__ void overlaps(const uint8_t* seq,const int64_t* bounds,const uint8_t* comp,
                         int64_t* hits,int n) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i>=n) return;
    const int64_t a=bounds[2*i], b=bounds[2*i+1], end=bounds[2*i+2];
    const int64_t first=b-a, second=end-b;
    hits[2*i]=hits[2*i+1]=0;
    if (first<30 || second<30) return;
    for (int dir=0;dir<2;++dir) {
        for (int64_t distance=0; distance<(dir?second:first)-30; ++distance) {
            int64_t left=dir?0:distance, right=dir?distance:0;
            int64_t overlap=first-left < second-right ? first-left : second-right;
            int errors=0;
            for (int j=0;j<50 && j<overlap;++j) {
                if (seq[a+left+j]!=comp[seq[end-right-1-j]] && ++errors>5) break;
            }
            if (errors<=5) {
                hits[2*i]=left-right;
                hits[2*i+1]=overlap;
                return;
            }
        }
    }
}

template<typename T> struct Block {
    T* data=nullptr;
    ~Block() { if (data) cudaFree(data); }
};
#define TRY(expr) do { cudaError_t err=(expr); if (err!=cudaSuccess) return int(err); } while(0)
extern "C" int search_batch(const uint8_t* seq,size_t size,const int64_t* bounds,
                            const uint8_t* comp,int64_t* hits,int n) {
    if(n<1 || n>8192 || bounds[0]!=0 || bounds[2*n]!=int64_t(size)) return -1;
    for(int i=1;i<=2*n;++i) if(bounds[i]<=bounds[i-1]) return -2;
    const size_t out_bytes=2*n*sizeof(int64_t);
    Block<uint8_t> s,c;
    Block<int64_t> b,h;
    TRY(cudaMalloc(&s.data,size));
    TRY(cudaMalloc(&c.data,256));
    TRY(cudaMalloc(&b.data,out_bytes+sizeof(int64_t)));
    TRY(cudaMalloc(&h.data,out_bytes));
    TRY(cudaMemcpy(s.data,seq,size,cudaMemcpyHostToDevice));
    TRY(cudaMemcpy(c.data,comp,256,cudaMemcpyHostToDevice));
    TRY(cudaMemcpy(b.data,bounds,out_bytes+sizeof(int64_t),cudaMemcpyHostToDevice));
    overlaps<<<(n+63)/64,64>>>(s.data,b.data,c.data,h.data,n);
    TRY(cudaGetLastError());
    TRY(cudaMemcpy(hits,h.data,out_bytes,cudaMemcpyDeviceToHost));
    return 0;
}
