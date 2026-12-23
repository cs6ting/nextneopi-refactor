// Paired FASTQ to Picard queryname BAM. Link to the active pysam's HTSlib.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <queue>
#include <stdexcept>
#include <string>
#include <vector>
#include <zlib.h>
#include <htslib/kseq.h>
#include <htslib/bgzf.h>
KSEQ_INIT(gzFile, gzread)
using namespace std;
namespace {
using ByteT = unsigned char;
struct Unsupported {};
void check(bool ok,const char *what) { if (!ok) throw runtime_error(what); }
void put32(ByteT *p,uint32_t v) { memcpy(p,&v,4); }
uint32_t get32(const ByteT *p) { uint32_t n; memcpy(&n,p,4); return n; }
struct Reader {
    gzFile f;
    kseq_t *s;
    explicit Reader(const char *path):f(gzopen(path,"rb")) {
        check(f,"open FASTQ");
        gzbuffer(f,1<<18);
        s=kseq_init(f);
    }
    ~Reader(){ kseq_destroy(s); gzclose(f); }
    bool next() {
        int len=kseq_read(s),err;
        gzerror(f,&err);
        check(err==Z_OK || err==Z_STREAM_END,"gzip input error");
        if(len==-1) return false;
        check(len>0 && s->qual.l==s->seq.l,"invalid sequence or quality");
        auto &n=s->name;
        while(n.l>=2 && n.s[n.l-2]=='/' && (n.s[n.l-1]=='1'||n.s[n.l-1]=='2')) n.l-=2;
        check(n.l && n.l<=254,"invalid query name");
        for(size_t j=0;j<n.l;++j) if(n.s[j]<33 || n.s[j]>126) throw Unsupported{};
        n.s[n.l]=0;
        return true;
    }
};
// Each block holds complete on-disk BAM records. Sorting moves pointers only.
struct Arena {
    vector<unique_ptr<ByteT[]>> blocks;
    size_t left=0;
    ByteT *next=nullptr;
    ByteT *alloc(size_t size){
        if(size>960) throw Unsupported{};
        if(size>left){
            left=4<<20;
            blocks.emplace_back(new ByteT[left]);
            next=blocks.back().get();
        }
        ByteT *p=next;
        next+=size; left-=size;
        return p;
    }
};
struct Encoder {
    array<ByteT,256> bases{};
    const ByteT *decoder;
    string tag;
    Encoder(const ByteT *table,const char *group):decoder(table),tag(string("RGZ")+group){
        tag.push_back('\0');
        bases.fill(255);
        const char *abc="=ACMGRSVTWYHKDBN";
        for(int j=0;j<16;++j){
            bases[unsigned(abc[j])]=j;
            if(j) bases[unsigned(abc[j])+32]=j;
        }
    }
    ByteT *encode(Arena &arena,const kseq_t &s,unsigned flag) const {
        const size_t qn=s.name.l+1,n=s.seq.l,np=(n+1)/2,total=36+qn+np+n+tag.size();
        auto p=arena.alloc(total);
        // Unplaced reads have bin=0 in the accepted pysam AlignedSegment.
        put32(p,total-4); put32(p+4,-1); put32(p+8,-1);
        put32(p+12,qn); put32(p+16,flag<<16); put32(p+20,n);
        put32(p+24,-1); put32(p+28,-1); put32(p+32,0);
        memcpy(p+36,s.name.s,qn);
        ByteT *seq=p+36+qn,*qual=seq+np;
        for(size_t k=0;k<n;k+=2){
            unsigned a=bases[ByteT(s.seq.s[k])],b=k+1<n?bases[ByteT(s.seq.s[k+1])]:0;
            if((a|b)>15) throw Unsupported{};
            seq[k/2]=(a<<4)|b;
        }
        for(size_t k=0;k<n;++k){
            qual[k]=decoder[ByteT(s.qual.s[k])];
            check(qual[k]!=255,"quality outside detected encoding");
        }
        memcpy(qual+n,tag.data(),tag.size());
        return p;
    }
};
int compare(const ByteT *a,const ByteT *b){
    int cmp=strcmp(reinterpret_cast<const char*>(a+36),reinterpret_cast<const char*>(b+36));
    return cmp?cmp:int(a[18])-int(b[18]); // 77 before 141, including repeated names.
}
struct BG {
    BGZF *f;
    BG(const string &path,const char *mode):f(bgzf_open(path.c_str(),mode)){check(f,"open BGZF");}
    ~BG(){ if(f) bgzf_close(f); }
    void close(){auto fp=f; f=nullptr; check(bgzf_close(fp)==0,"close BGZF");}
    void write(const void *p,size_t n){check(bgzf_write(f,p,n)==ssize_t(n),"write BGZF");}
    void record(const ByteT *p){
        size_t n=get32(p)+4;
        check(bgzf_flush_try(f,n)>=0,"flush BAM block");
        write(p,n);
    }
    void header(const char *text,int workers){
        if(workers>1) check(bgzf_mt(f,workers,128)==0,"BGZF threads");
        uint32_t n=strlen(text),zero=0;
        write("BAM\1",4); write(&n,4); write(text,n); write(&zero,4);
        check(bgzf_flush(f)==0,"write BAM header");
    }
};
struct Cursor:BG {
    ByteT buf[960];
    size_t rank;
    Cursor(const string &path,size_t i):BG(path,"r"),rank(i){check(bgzf_check_EOF(f)==1,"incomplete run");}
    bool advance(){
        auto got=bgzf_read(f,buf,4);
        if(!got) return false;
        check(got==4,"short run length");
        size_t n=get32(buf);
        check(n>32 && n<=sizeof(buf)-4 && bgzf_read(f,buf+4,n)==ssize_t(n),"short run");
        check(buf[12]>0 && 32u+buf[12]<=n && buf[35+buf[12]]==0,"bad run name");
        return true;
    }
};
void merge_runs(const vector<string>& runs,BG &dest,const vector<ByteT*>& tail={}){
    vector<unique_ptr<Cursor>> cursors;
    auto greater=[](Cursor *a,Cursor *b){
        int c=compare(a->buf,b->buf);
        return c?c>0:a->rank>b->rank;
    };
    priority_queue<Cursor*,vector<Cursor*>,decltype(greater)> heap(greater);
    for(auto &path:runs){
        cursors.emplace_back(new Cursor(path,cursors.size()));
        if(cursors.back()->advance()) heap.push(cursors.back().get());
    }
    // The final partial run already fits. Equal keys from earlier files always win.
    auto current=tail.begin();
    while(!heap.empty()){
        Cursor *p=heap.top(); heap.pop();
        while(current!=tail.end() && compare(*current,p->buf)<0)
            dest.record(*current++);
        dest.record(p->buf);
        if(p->advance()) heap.push(p);
    }
    while(current!=tail.end()) dest.record(*current++);
}
}
extern "C" int paired_ubam(const char *r1,const char *r2,const char *dest,const char *tmp,
    const char *group,const char *header,const ByteT *table,size_t cap,int workers,char *error,size_t size){
    try {
        Reader a(r1),b(r2);
        Encoder enc(table,group);
        vector<string> runs;
        bool eof=false;
        while(!eof){
            Arena arena;
            vector<ByteT*> records;
            while(records.size()<cap){
                bool one=a.next(),two=b.next();
                check(one==two,"mate count mismatch");
                if(!one){eof=true;break;}
                check(strcmp(a.s->name.s,b.s->name.s)==0,"mate name mismatch");
                records.push_back(enc.encode(arena,*a.s,77));
                records.push_back(enc.encode(arena,*b.s,141));
            }
            if(records.empty()) break;
            stable_sort(records.begin(),records.end(),[](auto x,auto y){return compare(x,y)<0;});
            if(eof){
                BG out(dest,"w6"); out.header(header,workers);
                merge_runs(runs,out,records);
                out.close();
                return int(runs.size());
            }
            if(runs.size()>=128) throw Unsupported{};
            runs.push_back(string(tmp)+"/part-"+to_string(runs.size()));
            BG part(runs.back(),"w1");
            if(workers>1) check(bgzf_mt(part.f,workers,128)==0,"run workers");
            for(auto p:records) part.record(p);
            part.close();
        }
        BG out(dest,"w6"); out.header(header,workers);
        merge_runs(runs,out);
        out.close();
        return int(runs.size());
    } catch(const Unsupported&){ return -2; }
      catch(const exception &e){ snprintf(error,size,"%s",e.what()); return -1; }
      catch(...){ snprintf(error,size,"native exception"); return -1; }
}
