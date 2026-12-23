// Use the active pysam HTSlib for the same stable coordinate merge and BAI.
#include <htslib/sam.h>
#include <htslib/thread_pool.h>
#include <algorithm>
#include <memory>
#include <queue>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace {
using Key=std::tuple<uint32_t,hts_pos_t,bool>;
using File=std::unique_ptr<htsFile,decltype(&hts_close)>;
using Header=std::unique_ptr<sam_hdr_t,decltype(&sam_hdr_destroy)>;
using Record=std::unique_ptr<bam1_t,decltype(&bam_destroy1)>;
void require(bool valid){if(!valid) throw std::runtime_error("HTSlib failure");}
struct Unsorted {};
struct Reader {
    File file{nullptr,hts_close};
    Header header{nullptr,sam_hdr_destroy};
    Record record{bam_init1(),bam_destroy1};
    Key key{};
    int rank;
    bool started=false;
    Reader(const char *name,int number,htsThreadPool *pool):file(sam_open(name,"rb"),hts_close),rank(number){
        require(file && record && file->format.format==bam);
        require(hts_check_EOF(file.get())==1);
        require(hts_set_thread_pool(file.get(),pool)==0);
        header.reset(sam_hdr_read(file.get()));
        require(bool(header));
    }
    bool advance(){
        int n=sam_read1(file.get(),header.get(),record.get());
        if(n==-1) return false;
        require(n>=0);
        const auto &core=record->core;
        Key next(uint32_t(core.tid),core.pos,bool(core.flag & BAM_FREVERSE));
        if(started && next<key) throw Unsorted{};
        started=true;
        key=next;
        return true;
    }
};
struct Later {
    bool operator()(const Reader *a,const Reader *b) const {
        return a->key==b->key ? a->rank>b->rank : a->key>b->key;
    }
};
}
extern "C" int gather(const char **paths,int count,const char *template_path,const char *dest,
                      const char *index,int threads){
    try{
        File canonical(sam_open(template_path,"rb"),hts_close);
        require(bool(canonical));
        Header header(sam_hdr_read(canonical.get()),sam_hdr_destroy);
        require(bool(header));
        const int readers=std::max(1,std::min(4,threads/3));
        std::unique_ptr<hts_tpool,decltype(&hts_tpool_destroy)> pool(hts_tpool_init(readers),hts_tpool_destroy);
        require(bool(pool));
        htsThreadPool shared{pool.get(),8};
        std::vector<std::unique_ptr<Reader>> opened;
        std::priority_queue<Reader*,std::vector<Reader*>,Later> queue;
        for(int j=0;j<count;++j){
            opened.emplace_back(new Reader(paths[j],j,&shared));
            if(opened.back()->advance()) queue.push(opened.back().get());
        }
        File out(sam_open(dest,"wb"),hts_close);
        require(bool(out));
        require(hts_set_threads(out.get(),threads-readers)==0);
        require(sam_hdr_write(out.get(),header.get())==0);
        require(sam_idx_init(out.get(),header.get(),0,index)==0);
        while(!queue.empty()){
            auto *r=queue.top();
            queue.pop();
            // Same shard wins ties indefinitely, exactly as heapq.merge.
            require(sam_write1(out.get(),header.get(),r->record.get())>=0);
            if(r->advance()) queue.push(r);
        }
        require(sam_idx_save(out.get())==0);
        require(hts_close(out.release())==0);
        return 0;
    } catch(const Unsorted&){return 1;}
      catch(...){return -1;}
}
