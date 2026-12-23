/* Default paired-read stream. Each reader has one owner. The compute
 * function is reentrant and owns no global counters or output files. */
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <string_view>
#include <libdeflate.h>

namespace {
using std::string_view;
using U = uint8_t;
using I = int64_t;
constexpr int W = 512, S = 16*W+1026;
struct Reader {
    FILE* fp;
    libdeflate_decompressor* decoder = libdeflate_alloc_decompressor();
    U in[65536], plain[65536];
    size_t pos=0, len=0;
    explicit Reader(const char* path): fp(fopen(path, "rb")) {}
    ~Reader() { if(fp) fclose(fp); if(decoder) libdeflate_free_decompressor(decoder); }
    int block() {
        size_t n = fread(in,1,18,fp);
        if (!n && feof(fp) && !ferror(fp)) return 0;
        if (n!=18 || memcmp(in,"\x1f\x8b\x08\x04",4) ||
            memcmp(in+10,"\x06\x00\x42\x43\x02\x00",6)) return -1;
        n = 1+in[16]+256*in[17];
        if (n<28 || fread(in+18,1,n-18,fp)!=n-18) return -1;
        size_t used=0;
        if(libdeflate_gzip_decompress_ex(decoder,in,n,plain,sizeof(plain),&used,&len)
           != LIBDEFLATE_SUCCESS || used!=n) return -1;
        pos=0;
        return 1;
    }
};
struct Read {
    string_view name, seq, qual;
    bool parse(string_view& buf) {
        string_view lines[4];
        for (auto& line:lines) {
            auto p=buf.find('\n');
            if (p==string_view::npos) return false;
            line=buf.substr(0,p);
            buf.remove_prefix(p+1);
        }
        name=lines[0];seq=lines[1];qual=lines[3];
        return name.size()>1 && name[0]=='@' && name[1]!=' ' && name.back()!=' '
            && name.find_first_of("\t\r\v\f")==string_view::npos &&
            !seq.empty() && seq.size()<=W && seq.size()==qual.size() &&
            !lines[2].empty() && lines[2][0]=='+';
    }
};
int overlap(string_view a, string_view b, const U* comp, int& offset) {
    int n=a.size(),m=b.size();
    if(std::min(n,m)<30) return 0;
    char rev[W];
    for(int j=0;j<m;++j) rev[j]=comp[U(b[m-j-1])];
    // Six mismatches in the first 16 positions already exclude the offset.
    for(int side=0;side<2;++side) {
        for(int i=0;i<(side?m:n)-30;++i) {
            int x=side?0:i,y=side?i:0;
            int len=std::min(n-x,m-y);
            int errors=0;
            for(int j=0;j<16;++j) errors+=a[x+j]!=rev[y+j];
            if(errors>5) continue;
            for(int j=16;j<std::min(len,50) && errors<=5;++j)
                errors+=a[x+j]!=rev[y+j];
            if(errors<=5) { offset=x-y;return len; }
        }
    }
    return 0;
}
void measure(const Read& r,int n,I* s) {
    int code=0,clean=0,q20=0,q30=0;
    for(int i=0;i<n;++i) {
        int c=U(r.seq[i]),q=r.qual[i]-33,bin=(c&7)*W+i;
        ++s[bin];s[8*W+bin]+=q;
        q20+=q>=20;q30+=q>=30;
        int b=c=='A'?0:c=='T'?1:c=='C'?2:c=='G'?3:-1;
        if(b<0) { clean=code=0; continue; }
        code=((code<<2)|b)&1023;
        if(++clean>=5) ++s[16*W+code];
    }
    s[S-2]+=q20;s[S-1]+=q30;
}
}
extern "C" void* open_input(const char* path) {
    auto p=new(std::nothrow) Reader(path);
    if(p && p->fp && p->decoder) return p;
    delete p;return nullptr;
}
extern "C" void close_input(Reader* r) {delete r;}
extern "C" int take_reads(Reader* r,U* buf,int cap,int count,int* size) {
    int lines=0,n=0,partial=0;
    while(lines<4*count) {
        if(r->pos==r->len) {
            int rc=r->block();
            if(rc<0) return -1;
            if(!rc) { if(lines%4 || partial) return -2; break; }
            continue;
        }
        const U* q=r->plain+r->pos;
        const U* e=(const U*)memchr(q,10,r->len-r->pos);
        int m=e?int(e-q+1):int(r->len-r->pos);
        if(m>cap-n) return -3;
        memcpy(buf+n,q,m);r->pos+=m;n+=m;
        partial=!e;lines+=e!=nullptr;
    }
    *size=n;return lines/4;
}
// aux slots: four cycle widths, output sizes, adapter sizes, adapter reads,
// adapter bases, filter codes (offset 10), then the insert histogram (offset 40).
extern "C" int paired_block(const char* p,int n,const char* q,int m,int count,
    I start,int stride,const U* comp,const uint64_t* weights,const U* dup,
    I* stats,I* aux,uint32_t* hashes,U* out1,U* out2,char* ad1,char* ad2,int cap) try {
    string_view buf[2]={{p,size_t(n)},{q,size_t(m)}};
    U* dst[2]={out1,out2};char* adapter[2]={ad1,ad2};
    std::string text[2];
    text[0].reserve(n);text[1].reserve(m);
    for(int i=0;i<count;++i) {
        Read reads[2];
        if(!reads[0].parse(buf[0]) || !reads[1].parse(buf[1])) return 1;
        int offset=0,hit=overlap(reads[0].seq,reads[1].seq,comp,offset);
        int size=offset>0?int(reads[0].seq.size()+reads[1].seq.size())-hit:hit;
        if(((start+i)/256)%stride==0) ++aux[40+(hit?std::min(size,512):512)];
        int keep[2],reason=0,pos=0;
        uint32_t h=0;
        for(int k=0;k<2;++k) {
            auto& r=reads[k];int len=r.seq.size();
            keep[k]=offset<0?hit:len;
            int low=0,ns=0;
            for(int j=0;j<len;++j,++pos) {
                U c=r.seq[j],v=r.qual[j];
                if(c<33 || c>126 || v<33 || v>126) return 2;
                h+=uint32_t((dup[c]+pos)*weights[pos%512]);
                if(j<keep[k]) {low+=v<48;ns+=c=='N';}
            }
            reason=std::max(reason,low*100>keep[k]*40?20:ns>5?12:keep[k]<15?16:0);
            if(offset<0) {
                ++aux[8];aux[9]+=len-hit;
                if(len>hit) {
                    auto& z=aux[6+k];
                    if(z+len-hit+1>cap) return 3;
                    memcpy(adapter[k]+z,r.seq.data()+hit,len-hit);
                    z+=len-hit;adapter[k][z++]='\n';
                }
            }
            aux[k]=std::max(aux[k],I(len));
            measure(r,len,stats+k*S);
        }
        hashes[i]=h;aux[10+reason]+=2;
        if(reason) continue;
        for(int k=0;k<2;++k) {
            auto& r=reads[k];int len=keep[k];
            aux[2+k]=std::max(aux[2+k],I(len));
            measure(r,len,stats+(k+2)*S);
            text[k].append(r.name).append("\n").append(r.seq.substr(0,len))
                .append("\n+\n").append(r.qual.substr(0,len)).append("\n");
        }
    }
    if(!buf[0].empty() || !buf[1].empty()) return 4;
    std::unique_ptr<libdeflate_compressor,decltype(&libdeflate_free_compressor)>
        compressor(libdeflate_alloc_compressor(4),libdeflate_free_compressor);
    if(!compressor) return 5;
    for(int k=0;k<2;++k) {
        aux[4+k]=libdeflate_gzip_compress(compressor.get(),text[k].data(),text[k].size(),dst[k],cap);
        if(!aux[4+k]) return 6;
    }
    return 0;
} catch(...) {return 7;}
