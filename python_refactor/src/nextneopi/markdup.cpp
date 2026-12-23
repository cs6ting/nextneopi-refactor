// Packed storage for queryname duplicate candidates. Sorting uses the same
// Python/Numba Sambamba permutation as the existing external merge path.
#include <htslib/sam.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {
using U = uint64_t;
using Big = unsigned __int128;
using Order = int (*)(const U *, const U *, int64_t *, size_t);
using Deliver = int (*)(const uint8_t *, size_t);
struct Unsupported {};
struct Row {
    Big key;
    uint32_t score, first, second;
};
struct Run {
    std::vector<Row> rows;
    size_t cursor = 0;
    const Row &head() const { return rows[cursor]; }
};

void require(bool ok) {
    if (!ok) throw std::runtime_error("markdup failed");
}

// The initial heap, right-child tie, removal, and subsequent re-insertion
// all affect which equal-scoring duplicate survives at a block boundary.
struct Blocks {
    const size_t limit;
    const Order order;
    std::vector<Run> runs;
    std::vector<Row> pending;

    void flush() {
        const size_t n = pending.size();
        if (!n) return;
        std::vector<U> high(n), low(n);
        std::vector<int64_t> perm(n);
        for (size_t i=0; i<n; ++i) {
            high[i] = pending[i].key >> 64;
            low[i] = pending[i].key;
        }
        require(order(high.data(), low.data(), perm.data(), n) == 0);
        runs.emplace_back();
        auto &sorted = runs.back().rows;
        sorted.resize(n);
        for (size_t i=0; i<n; ++i) {
            require(size_t(perm[i]) < n);
            sorted[i] = pending[perm[i]];
        }
        pending.clear();
    }
    void append(Row row) {
        if (pending.size() == limit) flush();
        pending.push_back(row);
    }
    void finish() {
        flush();
        std::vector<Row>().swap(pending);
    }
    template <class F> void merge(F take) {
        std::vector<Run *> heap;
        for (auto &run : runs) {
            run.cursor = 0;
            heap.push_back(&run);
        }
        auto key = [&](size_t i) { return heap[i]->head().key; };
        auto sink = [&](size_t i, bool initial) {
            while (2*i+1 < heap.size()) {
                size_t j = 2*i+1;
                if (j+1 < heap.size() && key(j+1) <= key(j)) ++j;
                if (initial && key(i) <= key(j)) break;
                std::swap(heap[i], heap[j]);
                i = j;
            }
            return i;
        };
        auto rise = [&](size_t i) {
            while (i && key((i-1)/2) > key(i)) {
                std::swap(heap[i], heap[(i-1)/2]);
                i = (i-1)/2;
            }
        };
        for (size_t i=heap.size()/2; i; --i) sink(i-1, true);
        while (!heap.empty()) {
            auto *run = heap.front();
            take(run->head());
            heap.front() = heap.back();
            heap.pop_back();
            if (!heap.empty()) rise(sink(0, false));
            if (++run->cursor != run->rows.size()) {
                heap.push_back(run);
                rise(heap.size()-1);
            }
        }
    }
};

U endpoint(const bam1_t *read, U library, unsigned bits) {
    const auto &core = read->core;
    bool reverse = core.flag & BAM_FREVERSE;
    int64_t pos = (reverse && core.n_cigar) ? bam_endpos(read) : core.pos;
    auto *cigar = bam_get_cigar(read);
    for (unsigned i=0; i<core.n_cigar; ++i) {
        const auto op = cigar[reverse ? core.n_cigar-i-1 : i];
        if (bam_cigar_op(op) != BAM_CSOFT_CLIP && bam_cigar_op(op) != BAM_CHARD_CLIP) break;
        auto length = int64_t(bam_cigar_oplen(op));
        pos += reverse ? length : -length;
    }
    if (pos < INT32_MIN || pos > INT32_MAX || core.pos < 0) throw Unsupported{};
    U coord = U(pos + (int64_t(1)<<31));
    return ((library << bits | U(core.tid)) << 33) | (coord << 1) | reverse;
}

uint32_t score(const bam1_t *read) {
    const auto n = read->core.l_qseq;
    if (n < 0 || n > 8000000) throw Unsupported{};
    const uint8_t *q = bam_get_qual(read);
    if (n && q[0] == 255) return 255U*n;
    uint32_t result=0;
    for (int i=0; i<n; ++i) result += q[i] >= 15 ? q[i] : 0;
    return result;
}

void build(const char *path, unsigned threads, const char *group, unsigned bits,
           size_t block_bytes, Order order, Deliver deliver) {
    using File = std::unique_ptr<htsFile, decltype(&hts_close)>;
    using Header = std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)>;
    using Record = std::unique_ptr<bam1_t, decltype(&bam_destroy1)>;
    File file(sam_open(path, "rb"), hts_close);
    require(file && file->format.format == bam && hts_check_EOF(file.get()) == 1);
    if (threads > 1) require(hts_set_threads(file.get(), threads-1) == 0);
    Header header(sam_hdr_read(file.get()), sam_hdr_destroy);
    Record read(bam_init1(), bam_destroy1);
    require(header && read && bits <= 29 && block_bytes >= 40);
    const auto address = bits + 32;
    const U mask = (U(1) << address)-1;
    Blocks pairs{block_bytes/40, order}, singles{block_bytes/32, order};
    std::vector<Row> late;
    std::string name;
    Row mate{};
    bool active=false;
    uint32_t count=0;
    size_t fragments=0;
    while (true) {
        const int ok=sam_read1(file.get(), header.get(), read.get());
        if (ok==-1) break;
        require(ok>=0);
        // Bound total resident storage. Other inputs retain the disk-backed path.
        if (count >= 250000000 || fragments+late.size() > 8000000) throw Unsupported{};
        uint32_t i=count++;
        const auto &c=read->core;
        if ((c.flag & (BAM_FUNMAP|BAM_FSECONDARY|BAM_FSUPPLEMENTARY)) || c.tid < 0) continue;
        if (c.tid >= sam_hdr_nref(header.get())) throw Unsupported{};
        auto *raw = bam_aux_get(read.get(), "RG");
        if (raw && *raw != 'Z') throw Unsupported{};
        const char *rg = raw ? bam_aux2Z(raw) : "";
        if (!rg || std::strcmp(rg, group)) throw Unsupported{};
        const char *query=bam_get_qname(read.get());
        if (name!=query) {
            if (active) late.push_back(mate);
            active=false;
            name=query;
        }
        U end=endpoint(read.get(), group[0] ? 1 : 0, bits);
        auto quality=score(read.get());
        if ((c.flag & (BAM_FPAIRED|BAM_FMUNMAP)) != BAM_FPAIRED) {
            singles.append({end, quality, i, 0});
            ++fragments;
        } else if (!active) {
            mate={end, quality, i, 1};
            active=true;
        } else {
            const U first = std::min(end, U(mate.key));
            const U second = std::max(end, U(mate.key));
            const Big key = ((Big(first)<<1 | (second&1)) << address) | ((second>>1)&mask);
            pairs.append({key, quality+mate.score, mate.first, i});
            active=false;
        }
    }
    if (active) late.push_back(mate);
    file.reset();
    for (auto &row : late) singles.append(row);
    std::vector<Row>().swap(late);
    pairs.finish();
    singles.finish();
    std::unordered_map<U,bool> occupied;
    for (auto &run : singles.runs)
        for (auto &s : run.rows) {
            auto &seen=occupied[U(s.key)];
            seen=seen || s.second;
        }
    std::vector<uint8_t> duplicate(count);
    const Row *best=nullptr;
    auto occupy=[&](U end) {
        auto i=occupied.find(end);
        if (i!=occupied.end()) i->second=true;
    };
    pairs.merge([&](const Row &row) {
        if (!best || best->key != row.key) {
            best=&row;
            if (!occupied.empty()) {
                U first=U(row.key>>(address+1));
                U library=first>>(address+1);
                U second=((library<<address | (U(row.key)&mask))<<1) | (U(row.key)>>address&1);
                occupy(first);
                occupy(second);
            }
        } else {
            auto *lost=&row;
            if (best->score<row.score) std::swap(best,lost);
            duplicate[lost->first]=duplicate[lost->second]=1;
        }
    });
    best=nullptr;
    singles.merge([&](const Row &row) {
        if (occupied.at(U(row.key))) {
            if (!row.second) duplicate[row.first]=1;
        } else if (!best || best->key != row.key) {
            best=&row;
        } else {
            auto *lost=&row;
            if (best->score<row.score) std::swap(best,lost);
            duplicate[lost->first]=1;
        }
    });
    require(deliver(duplicate.data(),duplicate.size())==0);
}
}

extern "C" int queryname_mask(const char *path, unsigned threads, const char *group,
                               unsigned bits, size_t block_bytes, Order order, Deliver deliver) {
    try {
        build(path, threads, group, bits, block_bytes, order, deliver);
        return 0;
    } catch (const Unsupported &) { return 1; }
      catch (const std::bad_alloc &) { return 1; }
      catch (...) { return -1; }
}
