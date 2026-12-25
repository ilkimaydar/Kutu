// bbcli.cpp - command line tool for boxbits.hpp: runs many index variants on one data set and one query set.
// usage: bbcli DATA TRAIN TEST METHODS [reps=5, 0 = counts only, all threads] [mode=ram|disk|cold] [qd=1] [dir=/tmp] [cache_mb=0] [out=perquery.bin] [brute=0] [threads_build=0] [dircode=eq8|same] [sm=0.02] [eps=0.2] [maxtrain=256]
// METHODS: comma list of T:rule:S (S = bits per box) and others; T = R (split by box centers, entries Lmin/Hmax) or C (split by corner values, entries with both corner ranges);
//   also H (Hilbert order of the box centers), S (sort-tile-recursive packing), B (split by box centers, chosen by the parts that logged queries cut) and P (split chosen by the cost at the price of a bit, one
//   order per budget; the price comes from our codes on the Hilbert order; in packed:FAN the exact tree takes the better of R and B for the log if the letter is R)
//   Every rule gives no bits to a side that holds one value in its block; the sides that vary share S. Point dimensions are stored once.
//   equal bits: eqv:S | eqs:S on the best subset of sides | iq:S one number per block | asym:S lower corner two bits finer than equal, upper two bits coarser | eq:B exactly B bits for every stored side
//   older unequal rules: atree:S edge length | var:S spread | rotem:S shares of Rotem, Stockinger, Wu 2006 | all:S full values for the most useful sides
//   their shares with the second corner from the first: rot2:S as published | col2:S one weight per column, the best of three rules, tuned | epr:S all sides equally likely (no workload)
//   ours: auto:S bits by cuts, second corner from the first or apart, one sorted side per block, tuned | autou:S the same, not sorted | asep:S corners apart, not sorted | pair:S fixed constants, not sorted
//   col2s:S, eprs:S the rivals with a sorted side | dims:S, sep:S, agn:S, price:P, pscan:S parts and older forms
//   exact:LEAF:FAN[:CACHE] tree with exact floats (LEAF 0 = one page per leaf) | scan | sketch
//   packed:FAN[:CACHE] the same tree with leaf pages packed without loss (CACHE = bytes per box of a page cache) | a rule with :p at its end, such as auto:96:p, reads its exact boxes from packed pages; with :b the pages are counted for both forms (prof=1); with :k:C a page cache of C bytes per box is added to the codes, counted only
//   with :c at its end (cold mode) a rule reads its exact values by column; prof=1 with :b counts them as well (col_pages, col_joined, col_near)
//   Z:zone:M[:cols|rows[:G[:order]]] block index without codes, groups of G boxes, M bytes per box for directory and page cache; what is not given is chosen by the log | K:name:M[:parameters] a published method with the code of the kit (compiled with -DWITH_KIT)
//   cols=0: no counts for exact values by column (prof=1)
//   alone=0: a limit is weighed by the boxes that pass all other tests, the other end of the same interval included (engine 10)
//   fill=F: page caches are filled up after the log: the places that the log has left free get other pages at random, which go first when room is needed; mean of F draws (R:packed, Z:zone, K with kitpack=1; cold mode: one draw)
//   kitpack=1: the published methods with pages packed without loss (kit/pagestore.hpp); one build serves all memory sizes of the list; perpage=B: boxes in a packed page of this data set
//   Tuning: at S < 12 d the constants are chosen for 8 d bits, otherwise for 16 d bits; in the order P for the budget itself. cert=1 prints open sides and lower bounds, prof=1 page counts with and without the boxes of the answers
// Binary files (little endian). DATA: int64 n, int64 d, float32[n][2d] (l then h). QUERIES: int64 q, int64 d, then per query: uint8 pred, uint8 has[d], float32 a[d], float32 b[d].
#include "boxbits.hpp"
#include <array>
#include <atomic>
#include <condition_variable>
#include <fcntl.h>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <thread>
#include <sys/uio.h>
#include <unistd.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef WITH_KIT                                   // published methods, written again after their papers in a separate session of the AI system (folder kit)
#include "kit/core.hpp"
#include "kit/pagestore.hpp"
#endif
using namespace bb;
typedef std::chrono::steady_clock Clk;
static double secs(Clk::time_point a, Clk::time_point b) { return std::chrono::duration<double>(b - a).count(); }
static u64 mix(u64 x) { x += 0x9e3779b97f4a7c15ull; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull; x = (x ^ (x >> 27)) * 0x94d049bb133111ebull; return x ^ (x >> 31); }

static Boxes read_boxes(const std::string& f) {
  std::ifstream in(f, std::ios::binary); int64_t n, d; if (!in.read((char*)&n, 8) || !in.read((char*)&d, 8)) throw std::runtime_error("cannot read " + f);
  Boxes X; X.n = n; X.d = (int)d; X.v.resize(n * 2 * d); in.read((char*)X.v.data(), X.v.size() * 4); if (!in) throw std::runtime_error("short file " + f); return X;
}
static std::vector<Query> read_queries(const std::string& f) {
  std::ifstream in(f, std::ios::binary); int64_t q, d; if (!in.read((char*)&q, 8) || !in.read((char*)&d, 8)) throw std::runtime_error("cannot read " + f);
  std::vector<Query> Q(q); for (auto& x : Q) { x.a.resize(d); x.b.resize(d); x.has.resize(d); in.read((char*)&x.pred, 1); in.read((char*)x.has.data(), d); in.read((char*)x.a.data(), 4 * d); in.read((char*)x.b.data(), 4 * d); } if (!in) throw std::runtime_error("short file " + f); return Q;
}

// pages of 4,096 bytes in an unnamed temporary file, read with O_DIRECT; qd > 1: that many reader threads
struct DiskSource : PageSource {
  int fd = -1; bool direct = true; int qd = 1; u64 reads = 0; double io = 0;
  std::vector<std::thread> pool; std::mutex mu; std::condition_variable cv, done; std::atomic<size_t> next{0}; std::atomic<int> active{0}; u64 gen = 0; bool stop = false;
  DiskSource(const std::string& dir, int qd_) : qd(qd_) {
    fd = ::open(dir.c_str(), O_TMPFILE | O_RDWR | O_DIRECT, 0600);
    if (fd < 0) { static int k = 0; std::string nm = dir + "/bb_pages_" + std::to_string(::getpid()) + "_" + std::to_string(k++) + ".bin"; fd = ::open(nm.c_str(), O_CREAT | O_EXCL | O_RDWR | O_DIRECT, 0600); if (fd < 0) { fd = ::open(nm.c_str(), O_CREAT | O_RDWR, 0600); direct = false; } ::unlink(nm.c_str()); }
    if (fd < 0) throw std::runtime_error("no page file in " + dir);
    if (qd > 1) for (int i = 0; i < qd; i++) pool.emplace_back([this] { worker(); });
  }
  ~DiskSource() { { std::lock_guard<std::mutex> g(mu); stop = true; } cv.notify_all(); for (auto& t : pool) t.join(); if (fd >= 0) ::close(fd); }
  void put(const char* aligned, size_t bytes) { size_t o = 0; while (o < bytes) { ssize_t w = ::pwrite(fd, aligned + o, std::min<size_t>(bytes - o, 1 << 22), off + o); if (w <= 0) throw std::runtime_error("write failed"); o += w; } off += bytes; }
  off_t off = 0;
  // join: neighbouring pages are read with one request (up to 1 MB); gap: so are pages up to `gap` pages apart, the pages between them are read along and dropped
  int join = 1; uint32_t gap = 0; u64 pages = 0, along = 0; struct Run { uint32_t page, n; size_t at, k; }; std::vector<Run> R; std::vector<iovec> V; AlignedVec<char> waste;
  void one(const Run& r) { size_t by = (size_t)r.n * 4096; ssize_t k = ::preadv(fd, V.data() + r.at, (int)r.k, (off_t)r.page * 4096); if (k == (ssize_t)by) return; off_t at = (off_t)r.page * 4096;                   // a short read is repeated piece by piece
    for (size_t i = r.at; i < r.at + r.k; i++) { size_t o = 0; while (o < V[i].iov_len) { ssize_t g = ::pread(fd, (char*)V[i].iov_base + o, V[i].iov_len - o, at + o); if (g <= 0) { std::perror("pread"); std::abort(); } o += g; } at += V[i].iov_len; } }
  void worker() { u64 seen = 0; while (true) { { std::unique_lock<std::mutex> g(mu); cv.wait(g, [&] { return stop || gen != seen; }); if (stop) return; seen = gen; } size_t i; while ((i = next.fetch_add(1)) < R.size()) one(R[i]); if (active.fetch_sub(1) == 1) { std::lock_guard<std::mutex> g(mu); done.notify_one(); } } }
  void read(const uint32_t* p, size_t n, char* buf) override {
    R.clear(); V.clear(); if (gap && !waste.n) waste.alloc((size_t)LONGEST * 4096); for (size_t i = 0; i < n; i++) { if (join && !R.empty() && p[i] - R.back().page - R.back().n <= gap && p[i] - R.back().page < LONGEST) { Run& r = R.back(); const uint32_t g = p[i] - r.page - r.n; if (g) { V.push_back(iovec{waste.p + (size_t)r.n * 4096, (size_t)g * 4096}); V.push_back(iovec{buf + i * 4096, 4096}); r.k += 2; along += g; } else V.back().iov_len += 4096; r.n += g + 1; }
      else { R.push_back(Run{p[i], 1, V.size(), 1}); V.push_back(iovec{buf + i * 4096, 4096}); } }
    pages += n; reads += R.size(); if (qd <= 1 || R.size() <= 1) { for (auto& r : R) one(r); return; }
    { std::lock_guard<std::mutex> g(mu); next = 0; active = qd; gen++; } cv.notify_all(); std::unique_lock<std::mutex> g(mu); done.wait(g, [&] { return active.load() == 0; });
  }
};
// Lists of the pages that a query asks for, one list per round of reading: requests cannot be joined over two rounds. The recorder serves the pages from memory and writes the lists down.
typedef std::vector<std::vector<uint32_t>> Rounds;
struct Recorder : PageSource { const char* base = nullptr; Rounds* out = nullptr; void read(const uint32_t* p, size_t n, char* buf) override { out->emplace_back(p, p + n); for (size_t i = 0; i < n; i++) std::memcpy(buf + i * 4096, base + (size_t)p[i] * 4096, 4096); } };
struct ColumnTape { Recorder rec; ColumnFile file; Stats st; explicit ColumnTape(const ColumnPages& C) { rec.base = C.data.p; file.C = &C; file.src = &rec; } template <class I> void run(const I& ix, const Query& q, Rounds& o) { o.clear(); rec.out = &o; ix.search_columns(q, file, own_answer(), st); } };
static BitIndex::Profile count_rounds(const Rounds& R) { BitIndex::Profile P; for (auto& r : R) { P.pages += (double)r.size(); P.joined += requests(r, 0); P.near += requests(r, GAP); } return P; }
struct CacheCount {                                // the same cache as CachedSource, page numbers only: misses, and requests when neighbouring misses are read together
  size_t cap; std::vector<int> slot; std::vector<uint32_t> owner; std::vector<uint8_t> ref; size_t hand = 0;
  CacheCount(size_t pages, size_t capacity) : cap(std::max<size_t>(1, capacity)), slot(pages, -1), owner(cap, 0xffffffffu), ref(cap, 0) {}
  struct Miss { double pages, joined, near; };
  size_t used() const { size_t k = 0; for (uint32_t x : owner) k += x != 0xffffffffu; return k; }
  void fill(u64 seed) { std::vector<uint32_t> room, out; for (size_t i = 0; i < cap; i++) if (owner[i] == 0xffffffffu) room.push_back((uint32_t)i); for (size_t p = 0; p < slot.size(); p++) if (slot[p] < 0) out.push_back((uint32_t)p); std::mt19937_64 g(seed);
    for (size_t i = 0; i < room.size() && i < out.size(); i++) { std::swap(out[i], out[i + g() % (out.size() - i)]); slot[out[i]] = (int)room[i]; owner[room[i]] = out[i]; ref[room[i]] = 0; } }      // free places get pages at random, first in the line to go
  Miss touch(const std::vector<uint32_t>& p) { std::vector<uint32_t> m; for (uint32_t x : p) if (slot[x] >= 0) ref[slot[x]] = 1; else m.push_back(x);
    for (uint32_t x : m) { while (ref[hand]) { ref[hand] = 0; hand = (hand + 1) % cap; } if (owner[hand] != 0xffffffffu) slot[owner[hand]] = -1; owner[hand] = x; slot[x] = (int)hand; ref[hand] = 1; hand = (hand + 1) % cap; } return Miss{(double)m.size(), requests(m, 0), requests(m, GAP)}; }
};
struct CachedSource : PageSource {               // CLOCK cache of whole pages in front of the disk
  DiskSource& s; size_t cap; std::vector<int> slot; std::vector<uint32_t> owner; std::vector<uint8_t> ref; AlignedVec<char> mem; size_t hand = 0; u64 miss = 0; std::vector<uint32_t> mp; std::vector<size_t> mi; std::vector<char> tmp;
  void fill(u64 seed) { std::vector<uint32_t> room, out; for (size_t i = 0; i < cap; i++) if (owner[i] == 0xffffffffu) room.push_back((uint32_t)i); for (size_t p = 0; p < slot.size(); p++) if (slot[p] < 0) out.push_back((uint32_t)p); std::mt19937_64 g(seed); const size_t k = std::min(room.size(), out.size());
    for (size_t i = 0; i < k; i++) std::swap(out[i], out[i + g() % (out.size() - i)]); out.resize(k); std::sort(out.begin(), out.end()); AlignedVec<char> b; b.alloc(256 * 4096); for (size_t i = 0; i < k; i += 256) { const size_t m = std::min<size_t>(256, k - i); s.read(out.data() + i, m, b.p); for (size_t j = 0; j < m; j++) { const uint32_t r = room[i + j]; slot[out[i + j]] = (int)r; owner[r] = out[i + j]; ref[r] = 0; std::memcpy(mem.p + (size_t)r * 4096, b.p + j * 4096, 4096); } } std::fprintf(stderr, "cache filled up with %zu pages of %zu places\n", k, cap); }
  CachedSource(DiskSource& d, size_t pages, size_t capacity) : s(d), cap(std::max<size_t>(1, capacity)), slot(pages, -1), owner(cap, 0xffffffffu), ref(cap, 0) { mem.alloc(cap * 4096); }
  void read(const uint32_t* p, size_t n, char* buf) override {
    mp.clear(); mi.clear(); for (size_t i = 0; i < n; i++) { int k = slot[p[i]]; if (k >= 0) { std::memcpy(buf + i * 4096, mem.p + (size_t)k * 4096, 4096); ref[k] = 1; } else { mp.push_back(p[i]); mi.push_back(i); } }
    if (mp.empty()) return; miss += mp.size(); tmp.resize((mp.size() + 1) * 4096); char* t = (char*)(((uintptr_t)tmp.data() + 4095) & ~(uintptr_t)4095); s.read(mp.data(), mp.size(), t);
    for (size_t j = 0; j < mp.size(); j++) { std::memcpy(buf + mi[j] * 4096, t + j * 4096, 4096); while (ref[hand]) { ref[hand] = 0; hand = (hand + 1) % cap; } if (owner[hand] != 0xffffffffu) slot[owner[hand]] = -1; owner[hand] = mp[j]; slot[mp[j]] = (int)hand; std::memcpy(mem.p + hand * 4096, t + j * 4096, 4096); ref[hand] = 1; hand = (hand + 1) % cap; }
  }
};

// Column-Sketch style prefilter (Hentschel et al. 2018): one byte per bound from 255 quantiles of the column; every box is looked at
struct SketchScan {
  int d; size_t n; const Boxes* X; AlignedVec<uint8_t> c; std::vector<std::vector<float>> cut; std::vector<uint32_t> order; 
  static int code(const std::vector<float>& q, float x) { return (int)(std::upper_bound(q.begin(), q.end(), x) - q.begin()); }           // monotone: number of cuts <= x
  void build(const Boxes& b) { X = &b; d = b.d; n = b.n; order.resize(n); std::iota(order.begin(), order.end(), 0u); size_t m = (n + 63) / 64 * 64; c.alloc(m * 2 * d); cut.resize(2 * d); std::vector<float> s; std::mt19937_64 g(1);
    for (int k = 0; k < 2 * d; k++) { s.clear(); size_t ns = std::min<size_t>(n, 200000); for (size_t i = 0; i < ns; i++) s.push_back(b.row(ns == n ? i : g() % n)[k]); std::sort(s.begin(), s.end()); for (int q = 1; q < 256; q++) cut[k].push_back(s[(size_t)((double)q / 256 * (ns - 1))]); cut[k].erase(std::unique(cut[k].begin(), cut[k].end()), cut[k].end()); for (size_t i = 0; i < n; i++) c[k * m + i] = (uint8_t)code(cut[k], b.row(i)[k]); } }
  size_t bytes() const { return c.n + 2 * d * 1024; }
  void search(const Query& q, Answer& out, Stats& s) const {
    Test T[MAXT]; int nt = make_tests(q, T), ct[MAXT]; std::vector<uint32_t>& pend = scratch().pg; out.room(n); out.clear(); pend.clear(); size_t m = (n + 63) / 64 * 64; for (int i = 0; i < nt; i++) ct[i] = code(cut[T[i].corner * d + T[i].dim], T[i].t);
    for (size_t b = 0; b < n; b += 64) { u64 may = ~(u64)0, sure = ~(u64)0; size_t e = n - b; if (e < 64) may = sure = ((u64)1 << e) - 1;
      for (int i = 0; i < nt && may; i++) { const uint8_t* x = c.p + (T[i].corner * d + T[i].dim) * m + b; u64 lt = 0, eq = 0;
#if defined(__AVX512BW__)
        __m512i X5 = _mm512_load_si512(x), t5 = _mm512_set1_epi8((char)ct[i]); lt = _mm512_cmplt_epu8_mask(X5, t5); eq = _mm512_cmpeq_epi8_mask(X5, t5);
#elif defined(__AVX2__)
        const __m256i t2 = _mm256_set1_epi8((char)ct[i]); for (int h = 0; h < 2; h++) { __m256i v2 = _mm256_load_si256((const __m256i*)(x + 32 * h)), q = _mm256_cmpeq_epi8(v2, t2), le = _mm256_cmpeq_epi8(_mm256_min_epu8(v2, t2), v2); u64 qm = (uint32_t)_mm256_movemask_epi8(q), lm = (uint32_t)_mm256_movemask_epi8(le); eq |= qm << (32 * h); lt |= (lm & ~qm) << (32 * h); }
#else
        for (int j = 0; j < 64; j++) { eq |= (u64)(x[j] == ct[i]) << j; lt |= (u64)(x[j] < ct[i]) << j; }
#endif
        if (T[i].ge) { may &= ~lt; sure &= ~(lt | eq); } else { may &= lt | eq; sure &= lt; } }
      if (!may) continue; u64 h = may & sure, o = may & ~sure; if (h) out.mask((uint32_t)b, h); while (o) { pend.push_back((uint32_t)(b + __builtin_ctzll(o))); o &= o - 1; } }
    s.open += pend.size(); s.sure += out.k; s.blocks += n / 64; uint32_t last = 0xffffffffu; int rpp = 4096 / (8 * d);
    for (size_t i = 0; i < pend.size(); i++) { if (i + 8 < pend.size()) __builtin_prefetch(X->row(pend[i + 8])); if (pend[i] / rpp != last) { last = pend[i] / rpp; s.pages++; } if (exact_pass(X->row(pend[i]), d, T, nt)) out.push(pend[i]); }
  }
};

// Hilbert order of the box centers in d dimensions (Skilling 2004); a coordinate is the rank of the center, so that skewed dimensions use the whole curve
static std::vector<uint32_t> hilbert_order(const Boxes& X) {
  const int d = X.d, b = std::max(1, std::min(16, 64 / d)), use = std::min(d, 64 / b); const size_t n = X.n; std::vector<std::vector<float>> cut(d); std::mt19937_64 g(1); std::vector<float> s; const int cells = 1 << b;
  for (int j = 0; j < d; j++) { s.clear(); const size_t m = std::min<size_t>(n, 200000); for (size_t i = 0; i < m; i++) { const float* r = X.row(m == n ? i : g() % n); s.push_back(0.5f * r[j] + 0.5f * r[d + j]); } std::sort(s.begin(), s.end()); for (int q = 1; q < cells; q++) cut[j].push_back(s[(size_t)((double)q / cells * (m - 1))]); }
  std::vector<std::pair<u64, uint32_t>> k(n);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < n; i++) { const float* r = X.row(i); uint32_t x[64]; for (int j = 0; j < use; j++) x[j] = (uint32_t)(std::upper_bound(cut[j].begin(), cut[j].end(), 0.5f * r[j] + 0.5f * r[d + j]) - cut[j].begin());
    for (uint32_t Q = 1u << (b - 1); Q > 1; Q >>= 1) { const uint32_t P = Q - 1; for (int j = 0; j < use; j++) if (x[j] & Q) x[0] ^= P; else { const uint32_t t = (x[0] ^ x[j]) & P; x[0] ^= t; x[j] ^= t; } }
    for (int j = 1; j < use; j++) x[j] ^= x[j - 1]; uint32_t t = 0; for (uint32_t Q = 1u << (b - 1); Q > 1; Q >>= 1) if (x[use - 1] & Q) t ^= Q - 1; for (int j = 0; j < use; j++) x[j] ^= t;
    u64 h = 0; for (int q = b - 1; q >= 0; q--) for (int j = 0; j < use; j++) h = h << 1 | (x[j] >> q & 1); k[i] = {h, (uint32_t)i}; }
  std::sort(k.begin(), k.end()); std::vector<uint32_t> o(n); for (size_t i = 0; i < n; i++) o[i] = k[i].second; return o;
}
// sort-tile-recursive packing (Leutenegger et al. 1997) of the box centers into full blocks
static std::vector<uint32_t> str_order(const Boxes& X, size_t leaf) {
  const int d = X.d; const size_t n = X.n; std::vector<uint32_t> o(n); std::iota(o.begin(), o.end(), 0u); struct Seg { size_t s, e; }; std::vector<Seg> cur{{0, n}}, nxt;
  for (int j = 0; j < d; j++) { nxt.clear(); std::vector<std::vector<Seg>> part(cur.size());
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t c = 0; c < cur.size(); c++) { const Seg g = cur[c]; const size_t P = (g.e - g.s + leaf - 1) / leaf, S = j == d - 1 ? P : (size_t)std::ceil(std::pow((double)P, 1.0 / (d - j)) - 1e-9), w = S ? (P + S - 1) / S * leaf : leaf; std::vector<std::pair<float, uint32_t>> kv(g.e - g.s); for (size_t i = g.s; i < g.e; i++) { const float* r = X.row(o[i]); kv[i - g.s] = {0.5f * r[j] + 0.5f * r[d + j], o[i]}; } std::sort(kv.begin(), kv.end()); for (size_t i = g.s; i < g.e; i++) o[i] = kv[i - g.s].second; for (size_t a = g.s; a < g.e; a += w) part[c].push_back({a, std::min(g.e, a + w)}); }
    for (auto& v : part) nxt.insert(nxt.end(), v.begin(), v.end()); cur.swap(nxt); }
  return o;
}

#ifdef WITH_KIT
static boxb::Query kit_query(const Query& q) { boxb::Query k; const int d = (int)q.a.size(); if (q.pred > EQUALS) throw std::runtime_error("the kit has one predicate per query"); k.pred = (boxb::Pred)q.pred; k.lo.assign(d, -boxb::FINF); k.hi.assign(d, boxb::FINF);
  for (int j = 0; j < d; j++) { const bool A = q.has[j] & 1, B = q.has[j] & 2; if (!A && !B) continue; if (q.pred >= CONTAINS && !(A && B)) throw std::runtime_error("the kit needs both ends for this predicate"); k.dims.push_back((uint16_t)j); if (A) k.lo[j] = q.a[j]; if (B) k.hi[j] = q.b[j]; } return k; }
static std::vector<boxb::Query> kit_queries(const std::vector<Query>& Q) { std::vector<boxb::Query> k; for (auto& q : Q) k.push_back(kit_query(q)); return k; }
static boxb::BoxSet kit_boxes(const Boxes& X, size_t step) { boxb::BoxSet b; const size_t m = (X.n + step - 1) / step; b.resize(X.d, m);
#pragma omp parallel for schedule(static)
  for (size_t i = 0; i < m; i++) { const float* r = X.row(i * step); std::copy(r, r + X.d, &b.lo[i * X.d]); std::copy(r + X.d, r + 2 * X.d, &b.hi[i * X.d]); } return b; }
static boxb::Params kit_params(const std::string& t) { boxb::Params p; std::stringstream ss(t); std::string x; while (std::getline(ss, x, ';')) { const size_t e = x.find('='); if (e != std::string::npos) p[x.substr(0, e)] = std::stod(x.substr(e + 1)); } return p; }
static std::unique_ptr<boxb::Index> kit_build(const std::string& name, const boxb::Params& p, const boxb::BoxSet& b, const std::vector<boxb::Query>& log, double mem, const std::string& dir) {
  static int k = 0; boxb::BuildConfig c; c.mode = boxb::DISK; c.path = dir + "/kit_" + std::to_string(::getpid()) + "_" + std::to_string(k++) + ".bin"; c.memory_bytes = (size_t)mem; c.params = p; auto ix = boxb::make_index(name); ix->build(b, log, c); return ix; }
#endif

static std::vector<double> side_sums(const BitIndex& I, int L, const Weights& W, bool square) {
  const Level& K = I.lv[L]; int P = K.P; std::vector<double> v(2 * P, 0); for (size_t b = 0; b < K.blocks; b++) for (int p = 0; p < P; p++) { double x = W.n1[b * P + p], y = W.n2[b * P + p]; v[p] += square ? x * x : x; v[P + p] += square ? y * y : y; }
  for (int p = 0; p < P; p++) if (K.same[p]) { if (!square) v[p] += v[P + p]; v[P + p] = -1; } return v;
}
// mean bits per side of a dimension (lower sides, then upper sides) and mean crossing weight of the training queries per side
static std::string side_table(const BitIndex& I, const Weights* W) {
  const Level& L = I.lv[0]; const int d = I.d; std::vector<double> v(2 * d, 0); for (size_t b = 0; b < L.blocks; b++) for (int p = 0; p < d; p++) {
    if (W) { v[p] += W->n1[b * d + p]; v[d + p] += W->n2[b * d + p]; } else if (L.sep) { v[p] += hb(L.h[b * 2 * d + p]); v[d + p] += hb(L.h[b * 2 * d + d + p]); } else { const Hdr& h = L.h[b * d + p]; v[hbase(h) * d + p] += hb(h); v[(1 - hbase(h)) * d + p] += hc(h); } }
  std::string s = "["; char t[32]; for (int k = 0; k < 2 * d; k++) { std::snprintf(t, 32, "%s%.4g", k ? "," : "", v[k] / L.blocks); s += t; } return s + "]";
}
// mean number of sides per block that have at least one bit
static double sides_with_bits(const BitIndex& I) { const Level& L = I.lv[0]; double t = 0; for (size_t v = 0; v < L.blocks; v++) for (int q = 0; q < L.H(); q++) { const Hdr& h = L.h[v * L.H() + q]; t += (hb(h) > 0) + (!L.sep && hc(h) > 0); } return t / L.blocks; }
static void put_rows(DiskSource& s, const BitIndex& I) { AlignedVec<char> pg; size_t np = (I.n + I.rpp - 1) / I.rpp, w = 8 * (size_t)I.d; pg.alloc(256 * 4096);
  for (size_t v = 0; v < np; v += 256) { size_t k = std::min<size_t>(256, np - v); std::memset(pg.p, 0, k * 4096); for (size_t i = 0; i < k; i++) { size_t r0 = (v + i) * I.rpp, r1 = std::min(I.n, r0 + I.rpp); std::memcpy(pg.p + i * 4096, I.rows.p + r0 * 2 * I.d, (r1 - r0) * w); } s.put(pg.p, k * 4096); } }
static void put_leaves(DiskSource& s, const ExactTree& E) { AlignedVec<char> pg; size_t np = E.lv[0]->blocks, w = (size_t)2 * E.d * E.leaf * 4; pg.alloc(256 * 4096);
  for (size_t v = 0; v < np; v += 256) { size_t k = std::min<size_t>(256, np - v); std::memset(pg.p, 0, k * 4096); for (size_t i = 0; i < k; i++) std::memcpy(pg.p + i * 4096, E.lv[0]->soa.p + (v + i) * 2 * E.d * E.leaf, w); s.put(pg.p, k * 4096); } }

int main(int argc, char** argv) {
  if (argc < 5) { std::puts("usage: bbcli DATA TRAIN TEST METHODS [key=value ...]"); return 2; }
  std::map<std::string, std::string> o{{"reps", "5"}, {"mode", "ram"}, {"qd", "1"}, {"dir", "/tmp"}, {"cache_mb", "0"}, {"out", ""}, {"brute", "0"}, {"dircode", "eq8"}, {"sm", "0.02"}, {"eps", "0.2"}, {"prior", "0.02"}, {"maxtrain", "256"}, {"bmax", std::to_string(MOST)}, {"qps_threads", "0"}, {"qps_reps", "1"}, {"cert", "0"}, {"premium", "0.05"}, {"tune_blocks", "2048"}, {"prof", "0"}, {"tunefile", ""}, {"join", "1"}, {"filler_gb", "0"}, {"coldq", "200"}, {"cold_s", "600"}, {"warm", "1"}, {"gap", "0"}, {"orderdir", ""}, {"reffile", ""}, {"alone", "1"}, {"cols", "1"}, {"fill", "0"}, {"kitpack", "0"}, {"perpage", "0"}};
  for (int i = 5; i < argc; i++) { std::string s = argv[i]; size_t p = s.find('='); if (p != std::string::npos) o[s.substr(0, p)] = s.substr(p + 1); }
  Boxes X = read_boxes(argv[1]); std::vector<Query> TR = read_queries(argv[2]), TE = read_queries(argv[3]); { const size_t mt = std::stoul(o["maxtrain"]), q = TR.size(); if (q > mt) { for (size_t i = 0; i < mt; i++) TR[i] = TR[i * q / mt]; TR.resize(mt); } }      // evenly over the log, which keeps its order
  alone_rule() = o["alone"] == "1";
  const int d = X.d, reps = std::stoi(o["reps"]); const size_t nq = TE.size(); bool disk = o["mode"] == "disk"; std::vector<std::string> M; { std::stringstream ss(argv[4]); std::string s; while (std::getline(ss, s, ',')) M.push_back(s); }
  std::vector<float> dom = domain(X); auto ext = training_extents(X, TR, dom); { std::vector<std::vector<float>> e; const size_t k = 64, q = ext.size(); if (q > k) { for (size_t i = 0; i < k; i++) e.push_back(ext[i * q / k]); ext = e; } } AllocOpt ao; ao.sm = std::stod(o["sm"]); ao.eps = std::stod(o["eps"]); ao.prior = std::stod(o["prior"]); int bmax = std::stoi(o["bmax"]);
  std::vector<u64> ref(nq, 0); std::vector<uint32_t> refn(nq, 0); bool have_ref = false;
  if (o["brute"] == "1") {
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t i = 0; i < nq; i++) { Test T[MAXT]; int nt = make_tests(TE[i], T); u64 h = 0; uint32_t c = 0; for (size_t r = 0; r < X.n; r++) if (exact_pass(X.row(r), d, T, nt)) { h += mix(r); c++; } ref[i] = h; refn[i] = c; } have_ref = true; }
  if (!o["reffile"].empty()) {                     // the reference answers of a brute-force run (hash and number per query) for later runs on the same files
    if (have_ref) { std::ofstream f(o["reffile"], std::ios::binary); f.write((const char*)ref.data(), 8 * nq); f.write((const char*)refn.data(), 4 * nq); }
    else { std::ifstream f(o["reffile"], std::ios::binary); if (f.read((char*)ref.data(), 8 * nq) && f.read((char*)refn.data(), 4 * nq)) have_ref = true; else throw std::runtime_error("no reference file"); } }
  std::FILE* out = o["out"].empty() ? nullptr : std::fopen(o["out"].c_str(), "wb"); std::map<std::string, std::vector<uint32_t>> orders; std::map<std::string, double> otime; double last_order = 0;
  // cuts per query of a side of width 1: logged queries that limit the side, each weighted by the share of boxes that pass its conditions in the other dimensions
  auto priced_order = [&](double price) { const size_t step = std::max<size_t>(1, X.n / 20000); std::vector<double> rate(2 * d, 0), size(d, 0), big(d, 0), unit(d, 1); size_t cnt = 0; auto wh = whole_dims(X);
    for (size_t i = 0; i < X.n; i += step, cnt++) { const float* r = X.row(i); for (int j = 0; j < d; j++) { size[j] += (double)r[d + j] - r[j]; big[j] = std::max(big[j], std::fabs((double)r[j])); } } for (int j = 0; j < d; j++) { size[j] = dom[j] > 0 ? size[j] / cnt / dom[j] : 0; if (!wh[j]) unit[j] = std::max(1e-30, big[j] * 1.19e-7); }
    for (auto& q : TR) { std::vector<double> pass(d, 1); for (int j = 0; j < d; j++) if (q.has[j] & 3) { const double w = (q.has[j] & 3) == 3 && dom[j] > 0 ? ((double)q.b[j] - q.a[j]) / dom[j] : 0.5; pass[j] = std::min(1.0, std::max(1e-6, w + size[j])); }
      Test T[MAXT]; int nt = make_tests(q, T); for (int i = 0; i < nt; i++) { double x = 1; for (int j = 0; j < d; j++) if (j != T[i].dim) x *= pass[j]; if (dom[T[i].dim] > 0) rate[T[i].corner * d + T[i].dim] += x / dom[T[i].dim] / TR.size(); } }
    PriceOrder po; po.most = bmax; return build_priced_order(X, rate, unit, price, po); };
  auto order_as = [&](const std::string& T, int leaf, int fan) -> const std::vector<uint32_t>& { std::string k = T + std::to_string(leaf) + "_" + std::to_string(fan); auto it = orders.find(k); if (it != orders.end()) { last_order = otime[k]; return it->second; } if (orders.size() > 2) orders.clear(); const std::string file = o["orderdir"].empty() ? "" : o["orderdir"] + "/order_" + k + ".bin"; if (!file.empty()) { std::ifstream in(file, std::ios::binary); double t = 0; std::vector<uint32_t> v(X.n); if (in.read((char*)&t, 8) && in.read((char*)v.data(), 4 * X.n)) { last_order = otime[k] = t; return orders[k] = std::move(v); } }
    auto t0 = Clk::now(); OrderOpt oo; oo.corner = T == "C"; oo.cut = T == "B"; oo.leaf = leaf; oo.fan = fan; auto r = T == "H" ? hilbert_order(X) : T == "S" ? str_order(X, leaf) : T[0] == 'P' ? priced_order(std::stod(T.substr(1))) : build_order(X, ext, dom, oo); last_order = otime[k] = secs(t0, Clk::now()); if (!file.empty()) { std::ofstream f(file, std::ios::binary); f.write((const char*)&last_order, 8); f.write((const char*)r.data(), 4 * X.n); } return orders[k] = std::move(r); };
  auto order_for = [&](bool corner, int leaf, int fan) -> const std::vector<uint32_t>& { return order_as(corner ? "C" : "R", leaf, fan); };
  // rows in the order of a block index without codes, and the borders of its parts. R, B, H as above; Q1, Q4: query-driven parts of at least 512 or 2,048 boxes, inside them the order R
  auto zone_rows = [&](const std::string& T, AlignedVec<float>& rows, std::vector<uint32_t>& parts) { parts = {0u, (uint32_t)X.n}; std::vector<uint32_t> own; const std::vector<uint32_t>* o; if (T[0] == 'Q') { own = order_as("R", BN, BN); auto t0 = Clk::now(); parts = query_driven_parts(X, TR, own, 512 * (size_t)(T[1] - '0')); last_order += secs(t0, Clk::now()); o = &own; } else o = &order_as(T, BN, BN); rows.alloc(X.n * 2 * d); const uint32_t* q = o->data();
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < X.n; i++) std::memcpy(rows.p + i * 2 * d, X.row(q[i]), 8 * d); return std::vector<uint32_t>(*o); };
  // codes for all levels of an index by one rule; inner levels always have 8 bits per value
  std::map<std::string, BitIndex::Tuned> tuned; const double premium = std::stod(o["premium"]); const size_t tune_blocks = std::stoul(o["tune_blocks"]);
  if (!o["tunefile"].empty()) { std::ifstream in(o["tunefile"]); std::string key; BitIndex::Tuned t; while (in >> key >> t.rule >> t.sm >> t.eps >> t.prior >> t.held >> t.held_default >> t.tried) tuned[key] = t; }      // constants of an earlier run on the same data
  std::string packing = "R";                       // the letter of the order in use: constants are chosen for each order
  auto code_all = [&](BitIndex& I, const std::string& k, double S, const std::string& m, double& used, double& price, double& extra) {
    for (int L = (int)I.lv.size() - 1; L > 0; L--) I.code_equal(L, 8);
    const size_t B = I.lv[0].blocks; price = 0; extra = 0;
    auto tune_for = [&](const std::string& what, BitIndex::Kind kd, Ways w, bool columns) { double at = packing[0] == 'P' ? S : S < 12 * d ? 8.0 * d : 16.0 * d; std::string key = packing + what + std::to_string((int)at); auto it = tuned.find(key); if (it == tuned.end()) { it = tuned.emplace(key, I.tune(TR, dom, kd, w, columns, at, premium, bmax, tune_blocks)).first; auto& u = it->second; std::fprintf(stderr, "tuned %s: rule %d sm %g eps %g prior %g, held-out pages %.3f (start %.3f), %d choices tried\n", key.c_str(), u.rule, u.sm, u.eps, u.prior, u.held, u.held_default, u.tried); if (!o["tunefile"].empty()) { std::ofstream f(o["tunefile"], std::ios::app); f << key << ' ' << u.rule << ' ' << u.sm << ' ' << u.eps << ' ' << u.prior << ' ' << u.held << ' ' << u.held_default << ' ' << u.tried << '\n'; } } return it->second; };
    auto weights = [&](bool agnostic) { AllocOpt a = ao; a.agnostic = agnostic; return I.weights(0, TR, dom, a); };
    if (k == "eq") I.code_equal(0, (int)S);
    else if (k == "eqv") I.code_deal(S, bmax, [&](size_t, int) { return 1.0; });
    else if (k == "asym") I.code_deal(S, bmax, [&](size_t, int q) { return q >= d ? 0.25 : I.same[q] ? 1.0 : 4.0; });
    else if (k == "atree") I.code_deal(S, bmax, [&](size_t v, int q) { float f[4]; I.frames(0, v, q % d, f); double w = dom[q % d]; return w > 0 ? ((double)f[3] - f[0]) / w : 0.0; });
    else if (k == "var") { Weights W = weights(true); auto v = side_sums(I, 0, W, true); I.code_deal(S, bmax, [&](size_t, int q) { return std::sqrt(std::max(0.0, v[q]) / B); }); }
    else if (k == "rotem") { auto e = I.column_shares(TR, dom, 0); I.code_deal(S, bmax, [&](size_t, int q) { return e[q]; }); }
    else if (k == "dims") { auto e = I.column_shares(TR, dom, 1); I.code_deal(S, bmax, [&](size_t, int q) { return e[q]; }); }
    else if (k == "eqs" || k == "all") {           // the sides ranked by their mean weight; all: 32-bit values for the best ones (16-bit cells, counted as 32); eqs: the best number of sides under the first-order cost
      Weights W = weights(false); auto v = side_sums(I, 0, W, false); std::vector<int> id(2 * d), rank(2 * d); std::iota(id.begin(), id.end(), 0); std::sort(id.begin(), id.end(), [&](int x, int y) { return v[x] > v[y]; }); for (int q = 0; q < 2 * d; q++) rank[id[q]] = q; const int K = I.lv[0].stored();
      if (k == "eqs") { double bc = 1e300; int Mx = K; for (int q = 1; q <= K; q++) { double b = std::min<double>(bmax, S / q), c = 0; for (int i = 0; i < K; i++) c += v[id[i]] * (i < q ? std::exp2(-b) : 1.0); if (c < bc) { bc = c; Mx = q; } } price = Mx; I.code_deal(S, bmax, [&](size_t, int q) { return rank[q] < Mx ? 1.0 : 0.0; }); }
      else { Level& L = I.lv[0]; L.sep = true; std::vector<uint8_t> x(B * 2 * d, 0); double tot = 0; for (size_t b = 0; b < B; b++) { int left = (int)(S / 32); for (int i = 0; i < K && left > 0; i++) { float f[4]; I.frames(0, b, id[i] % d, f); int c = id[i] >= d; if (!(f[2 * c + 1] > f[2 * c])) continue; int cap = BitIndex::side_cap(f[2 * c], f[2 * c + 1], I.whole[id[i] % d], GRID); x[b * 2 * d + id[i]] = (uint8_t)cap; tot += 32 - cap; left--; } } I.encode(0, nullptr, &x); extra = tot / B / 8; } }
    else if (k == "rot2") I.code_priced(0, I.column_weights(I.column_shares(TR, dom, 0), dom, 0), BitIndex::PAIRS, 0, S, bmax, Ways{true, false});
    else if (k == "col2" || k == "col2s") { Ways w{true, k == "col2s"}; auto t = tune_for(k, BitIndex::PAIRS, w, true); I.code_priced(0, I.column_weights(I.column_shares(TR, dom, t.rule), dom, t.prior), BitIndex::PAIRS, 0, S, bmax, w); }
    else if (k == "auto" || k == "autou" || k == "asep") { Ways w{k != "asep", k == "auto"}; auto kd = k == "asep" ? BitIndex::SEPARATE : BitIndex::PAIRS; auto t = tune_for(k, kd, w, false); AllocOpt a = ao; a.sm = t.sm; a.eps = t.eps; a.prior = t.prior; a.back = t.rule; I.code_priced(0, I.weights(0, TR, dom, a), kd, 0, S, bmax, w); price = I.last_price; }
    else { Weights W = weights(k == "agn" || k == "epr" || k == "eprs"); if (k == "epr" || k == "eprs") for (auto* w : {&W.n1, &W.n2}) for (float& x : *w) x = x > 0 ? 1.0f : 0.0f;
      I.code_priced(0, W, k == "iq" ? BitIndex::EQUAL_PER_BLOCK : k == "sep" ? BitIndex::SEPARATE : BitIndex::PAIRS, k == "price" ? S : 0, k == "price" ? 0 : S, bmax, Ways{k == "epr" || k == "eprs", k == "eprs"}); price = I.last_price; }
    used = I.code_bits() + 8 * extra; (void)m;
  };
  // letter of an order -> its key; P gets the price that our codes have at this budget on the Hilbert order
  std::map<double, double> prices; auto order_key = [&](const std::string& T, double S) -> std::string { if (T != "P") return T; if (!prices.count(S)) { BitIndex H; H.set_rows(X, order_as("H", BN, BN)); H.shape(false); H.code_priced(0, H.weights(0, TR, dom, ao), BitIndex::PAIRS, 0, S, bmax, Ways{true, true}); prices[S] = H.last_price; std::fprintf(stderr, "price at %g bits in the Hilbert order: %.4g\n", S, H.last_price); }
    char t[40]; std::snprintf(t, 40, "P%.6g", prices[S]); return t; };
  // exact tree with packed leaves: groups of 64 boxes, and groups of the size that a page holds; the order that reads fewer leaf pages for the log is kept
  auto packed_tree = [&](const std::string& T, int fan, std::unique_ptr<PackedPages>& P, std::unique_ptr<ExactTree>& E) {
    const bool corner = T == "C"; const std::string key = T + "packed" + std::to_string(fan); auto known = tuned.find(key); std::vector<std::pair<std::string, int>> tries; if (known != tuned.end()) tries.push_back({known->second.sm > 0 ? "B" : T, known->second.rule}); else { tries.push_back({T, 64}); tries.push_back({T, 0}); if (T == "R") { tries.push_back({"B", 64}); tries.push_back({"B", 0}); } }
    double best = 1e300; std::string kept = T; int kl = 64, next = 64; for (auto& t : tries) { const int leaf = t.second ? t.second : next; std::unique_ptr<PackedPages> p(new PackedPages); std::unique_ptr<ExactTree> e(new ExactTree); e->build_packed(X, order_as(t.first, leaf, fan), fan, corner, *p); double g = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : g)
      for (size_t i = 0; i < (tries.size() == 1 ? 0 : TR.size()); i++) { Stats st; e->search(TR[i], own_answer(), st); g += (double)st.pages; }
      std::fprintf(stderr, "packed leaves: order %s, groups of %d boxes, %zu pages, %.1f bits per box, %.3f leaf pages per logged query\n", t.first.c_str(), leaf, p->pages(), 8.0 * p->data.n / X.n, g / std::max<size_t>(1, TR.size())); next = std::max<int>(2, (int)(X.n / p->pages())); if (g < best) { best = g; kept = t.first; kl = leaf; P = std::move(p); E = std::move(e); E->pk = P.get(); } }
    if (tries.size() > 1) { BitIndex::Tuned t; t.rule = kl; t.sm = kept == "B" && T == "R" ? 1 : 0; t.eps = t.prior = 0; t.held = best; t.held_default = 0; t.tried = (int)tries.size(); tuned[key] = t; if (!o["tunefile"].empty()) { std::ofstream f(o["tunefile"], std::ios::app); f << key << ' ' << kl << ' ' << t.sm << " 0 0 " << best << " 0 " << t.tried << "\n"; } } };
  std::shared_ptr<PackedPages> shared; std::vector<uint32_t> shared_order;
  auto pages_for = [&](const BitIndex& I) { if (shared && shared->data.n && shared_order == I.order) return shared; std::shared_ptr<PackedPages> p(new PackedPages); p->build(I.rows.p, I.n, d, I.whole); if (I.lv[0].srt.empty()) { shared = p; shared_order = I.order; } return p; };
  std::shared_ptr<ColumnPages> cshared; std::vector<uint32_t> cshared_order;
  auto columns_for = [&](const BitIndex& I) { if (cshared && cshared_order == I.order) return cshared; std::shared_ptr<ColumnPages> p(new ColumnPages); p->build(I.rows.p, I.n, d, I.whole, I.same, true); if (I.lv[0].srt.empty()) { cshared = p; cshared_order = I.order; } return p; };
  // page cache of a given size, counted and not timed: the logged requests, then the test requests, each in its order. touch(query, pages with undecided boxes, pages with answers)
  struct Lists { std::vector<std::vector<uint32_t>> open_tr, open_te, both_tr, both_te; };
  auto page_lists = [&](auto touch) { Lists L; auto fill = [&](const std::vector<Query>& Q, std::vector<std::vector<uint32_t>>& op, std::vector<std::vector<uint32_t>>& bo) { op.assign(Q.size(), {}); bo.assign(Q.size(), {});
#pragma omp parallel for schedule(dynamic, 1)
      for (size_t i = 0; i < Q.size(); i++) { std::vector<uint32_t> a; touch(Q[i], op[i], a); std::set_union(op[i].begin(), op[i].end(), a.begin(), a.end(), std::back_inserter(bo[i])); } }; fill(TR, L.open_tr, L.both_tr); fill(TE, L.open_te, L.both_te); return L; };
  const int FILL = std::stoi(o["fill"]); std::string cache_note;
  auto count_cache = [&](const Lists& L, size_t np, size_t cap, std::vector<BitIndex::Profile>& pf, std::vector<BitIndex::Profile>* plain = nullptr) { for (auto& x : pf) x = BitIndex::Profile(); if (plain) for (auto& x : *plain) x = BitIndex::Profile(); for (int w = 0; w < 2; w++) { CacheCount c0(np, cap); for (auto& p : w ? L.both_tr : L.open_tr) c0.touch(p); const size_t u0 = c0.used();
      auto go = [&](CacheCount c, double part, std::vector<BitIndex::Profile>& r) { for (size_t i = 0; i < nq; i++) { auto z = c.touch((w ? L.both_te : L.open_te)[i]); if (w) { r[i].either += part * z.pages; r[i].either_joined += part * z.joined; r[i].either_near += part * z.near; } else { r[i].pages += part * z.pages; r[i].joined += part * z.joined; r[i].near += part * z.near; } } return c.used(); };
      size_t u1 = 0; if (plain) u1 = go(c0, 1, *plain); if (!FILL) go(c0, 1, pf); for (int s = 1; s <= FILL; s++) { CacheCount c = c0; c.fill(s); go(c, 1.0 / FILL, pf); } if (!w) { char t[120]; std::snprintf(t, 120, "cache places %zu; used after the log %zu; after the test %zu; pages of the file %zu", cap, u0, u1, np); cache_note = t; } } };
  if (o["mode"] == "cold") {                       // every index and its own page file first, then a filler file larger than the memory, then every query once
    struct Prep { std::string m; std::unique_ptr<BitIndex> b; std::unique_ptr<ExactTree> e; std::unique_ptr<PackedPages> pk; std::shared_ptr<PackedPages> pp; double rows = 0; std::unique_ptr<DiskSource> s; std::unique_ptr<CachedSource> c; double mem = 0; std::unique_ptr<ColumnPages> cp; std::unique_ptr<ColumnFile> cf; std::unique_ptr<ZoneIndex> z; std::vector<uint32_t> zorder; double kp = 0, kr = 0;
#ifdef WITH_KIT
      std::unique_ptr<boxb::Index> kit;
#endif
    }; std::vector<Prep> P;
#ifdef WITH_KIT
    std::vector<boxb::Query> kt, ke; { bool any = false; for (auto& m : M) any |= m[0] == 'K'; if (any) { kt = kit_queries(TR); ke = kit_queries(TE); boxb::store_rule().cache = true; boxb::store_rule().gap = (uint32_t)std::stoi(o["gap"]); std::unique_ptr<boxb::BoxSet> all(new boxb::BoxSet(kit_boxes(X, 1)));      // built before everything else: the kit needs the boxes a second time
        for (auto& m : M) if (m[0] == 'K') { std::vector<std::string> f; { std::stringstream ss(m); std::string s; while (std::getline(ss, s, ':')) f.push_back(s); } auto t0 = Clk::now(); Prep p; p.m = m; p.kit = kit_build(f[1], f.size() > 3 ? kit_params(f[3]) : boxb::make_index(f[1])->grid(d, X.n).front(), *all, kt, std::stod(f[2]) * X.n, o["dir"]); p.mem = (double)p.kit->pinned_bytes(); p.rows = (double)p.kit->bytes(); std::fprintf(stderr, "prepared %s in %.0f s, %.2f bytes per box in memory, %.2f on disk\n", m.c_str(), secs(t0, Clk::now()), p.mem / X.n, p.rows / X.n); P.push_back(std::move(p)); } } }
#endif
 const std::string dir = o["dir"]; const size_t CT = 65536;
    DiskSource ctl(dir, 1); { AlignedVec<char> z; z.alloc(256 * 4096); for (size_t i = 0; i < CT; i += 256) { for (size_t q = 0; q < 256; q++) *(u64*)(z.p + q * 4096) = mix(i + q); ctl.put(z.p, 256 * 4096); } }
    for (auto& m : M) { if (m[0] == 'K') continue; std::vector<std::string> f; { std::stringstream ss(m); std::string s; while (std::getline(ss, s, ':')) f.push_back(s); } Prep p; p.m = m; p.s.reset(new DiskSource(dir, 1)); p.s->join = std::stoi(o["join"]); p.s->gap = (uint32_t)std::stoi(o["gap"]); bool corner = f[0] == "C"; packing = f[0];
      if (f[0] == "Z") { if (f.size() < 6 || f[3] != "cols") throw std::runtime_error("cold: Z:zone:M:cols:G:order"); AlignedVec<float> rows; std::vector<uint32_t> parts; p.zorder = zone_rows(f[5], rows, parts); p.cp.reset(new ColumnPages); p.cp->build(rows.p, X.n, d, whole_dims(X), point_dims(X), true); p.z.reset(new ZoneIndex); p.z->build(rows.p, X.n, d, std::stoi(f[4]), parts); p.z->rows = nullptr;
        p.s->put(p.cp->data.p, p.cp->data.n); p.cp->data.alloc(0); p.rows = (double)p.cp->bytes(); p.mem = (double)p.z->bytes() + (double)p.cp->map_bytes(); const double left = std::stod(f[2]) * X.n - p.mem; const size_t np = p.cp->pages, cap = left > 0 ? std::min(np, (size_t)(left / 4096)) : 0; p.cf.reset(new ColumnFile); p.cf->C = p.cp.get(); p.cf->src = p.s.get(); if (cap) { p.c.reset(new CachedSource(*p.s, np, cap)); p.cf->src = p.c.get(); p.mem += cap * 4096.0; } }
      else if (f[1] == "exact") { int rpp = 4096 / (8 * d), fan = std::stoi(f[3]); p.e.reset(new ExactTree); p.e->build(X, order_for(corner, rpp, fan), rpp, fan, corner); put_leaves(*p.s, *p.e); p.e->lv[0]->soa.alloc(0); p.e->leaf_on_disk = true; p.e->src = p.s.get(); p.mem = (double)p.e->bytes(false); p.rows = 4096.0 / rpp * X.n; size_t cap = f.size() > 4 ? (size_t)(std::stod(f[4]) * X.n / 4096) : 0; if (cap) { p.c.reset(new CachedSource(*p.s, p.e->lv[0]->blocks, cap)); p.e->src = p.c.get(); p.mem += cap * 4096.0; } }
      else if (f[1] == "packed") { packed_tree(f[0], std::stoi(f[2]), p.pk, p.e); p.rows = (double)p.pk->data.n; size_t np = p.pk->pages(); p.s->put(p.pk->data.p, p.pk->data.n); p.pk->data.alloc(0); p.e->leaf_on_disk = true; p.e->src = p.s.get(); p.mem = (double)p.e->bytes(false); size_t cap = f.size() > 3 ? (size_t)(std::stod(f[3]) * X.n / 4096) : 0; if (cap) { p.c.reset(new CachedSource(*p.s, np, std::min(cap, np))); p.e->src = p.c.get(); p.mem += std::min(cap, np) * 4096.0; } }
      else { p.b.reset(new BitIndex); BitIndex& I = *p.b; I.dual = corner; packing = order_key(f[0], std::stod(f[2])); I.set_rows(X, order_as(packing, BN, BN)); I.shape(false); double u1 = 0, u2 = 0, u3 = 0; code_all(I, f[1], std::stod(f[2]), m, u1, u2, u3);
        if (f.back() == "c") { p.cp.reset(new ColumnPages); p.cp->build(I.rows.p, I.n, d, I.whole, I.same, true); p.rows = (double)p.cp->bytes(); p.s->put(p.cp->data.p, p.cp->data.n); p.cp->data.alloc(0); p.cf.reset(new ColumnFile); p.cf->C = p.cp.get(); p.cf->src = p.s.get(); }
        else if (f.back() == "p") { p.pp = pages_for(I); p.rows = 4096.0 * p.pp->pages(); p.s->put(p.pp->data.p, p.pp->data.n); if (p.pp != shared) p.pp->data.alloc(0); I.packed = p.pp.get(); } else { put_rows(*p.s, I); p.rows = 4096.0 / I.rpp * X.n; } I.rows.alloc(0); I.src = p.s.get(); p.mem = (double)I.bytes() + (p.pp ? 4.0 * p.pp->start.size() : 0) + (p.cp ? (double)p.cp->map_bytes() : 0); }
      if (p.c && o["warm"] == "1") for (auto& q : TR) { Stats s; if (p.z) p.z->search_columns(q, *p.cf, own_answer(), s); else p.e->search(q, own_answer(), s); }                                    // the cache holds what the logged requests left there
      if (p.c && FILL) p.c->fill(1);
      std::fprintf(stderr, "prepared %s, %.2f bytes per box in memory, %.2f on disk\n", m.c_str(), p.mem / X.n, p.rows / X.n); P.push_back(std::move(p)); }
#ifdef WITH_KIT
    if (o["warm"] == "1") for (auto& p : P) if (p.kit) { auto t0 = Clk::now(); boxb::ResultSink O; for (auto& q : kt) { boxb::Counters c; O.clear(); p.kit->query(q, O, c); } std::fprintf(stderr, "cache of %s filled by the log in %.0f s\n", p.m.c_str(), secs(t0, Clk::now())); }
#endif
    if (shared) { shared->data.alloc(0); shared.reset(); } X.v.clear(); X.v.shrink_to_fit();
    auto probe = [&](int k, u64 seed) { AlignedVec<char> z; z.alloc(4096); std::vector<double> t; std::mt19937_64 g(seed); for (int i = 0; i < k; i++) { uint32_t pg = (uint32_t)(g() % CT); auto a = Clk::now(); ctl.read(&pg, 1, z.p); t.push_back(secs(a, Clk::now()) * 1e6); if (*(u64*)z.p != mix(pg)) throw std::runtime_error("control page"); } std::sort(t.begin(), t.end()); return t[t.size() / 2]; };
    double warm = probe(500, 1), gb = std::stod(o["filler_gb"]); { auto t0 = Clk::now(); DiskSource fil(dir, 1); AlignedVec<char> z; z.alloc((size_t)1 << 22); std::mt19937_64 g(9); for (size_t i = 0; i < ((size_t)1 << 19); i++) ((u64*)z.p)[i] = g(); size_t k = (size_t)(gb * 256); for (size_t i = 0; i < k; i++) { ((u64*)z.p)[i & 1023] = i; fil.put(z.p, (size_t)1 << 22); } std::fprintf(stderr, "filler %.1f GB in %.0f s\n", gb, secs(t0, Clk::now())); }
    double cold = probe(1000, 2); std::printf("{\"control_us_before_filler\":%.1f,\"control_us_after_filler\":%.1f,\"filler_gb\":%.1f,\"o_direct\":%d}\n", warm, cold, gb, (int)ctl.direct); size_t nc = std::min<size_t>(nq, std::stoul(o["coldq"]));
    std::FILE* outc = o["out"].empty() ? nullptr : std::fopen(o["out"].c_str(), "wb");
    // query after query, every index once per query, the starting index moves on: a slower minute of the disk hits all of them
    struct Row { double us, pages, answers, reads, open; }; const size_t np = P.size(); std::vector<std::vector<Row>> W(np); std::vector<u64> bad(np, 0), g0(np), a0(np); for (size_t k = 0; k < np; k++) if (P[k].s) g0[k] = P[k].s->pages, a0[k] = P[k].s->along; Answer ans; const double limit = std::stod(o["cold_s"]) * np; auto begin = Clk::now(); size_t done = 0;
    for (size_t i = 0; i < nc && secs(begin, Clk::now()) < limit; i++, done++) for (size_t q = 0; q < np; q++) { const size_t k = (q + i * 5) % np; Prep& p = P[k]; Stats s;
#ifdef WITH_KIT
        if (p.kit) { static boxb::ResultSink O; O.clear(); boxb::Counters c; auto a = Clk::now(); p.kit->query(ke[i], O, c); const double us = secs(a, Clk::now()) * 1e6; u64 h = 0; for (uint32_t x : O.ids) h += mix(x); if (q == 0) { ref[i] = h; refn[i] = (uint32_t)O.ids.size(); } else if (h != ref[i] || refn[i] != O.ids.size()) bad[k]++; W[k].push_back({us, (double)c.total_pages(), (double)O.ids.size(), (double)c.io_requests, (double)c.candidates}); p.kp += (double)c.io_pages; continue; }
#endif
        const u64 r0 = p.s->reads; auto a = Clk::now(); if (p.z) p.z->search_columns(TE[i], *p.cf, ans, s); else if (p.cf) p.b->search_columns(TE[i], *p.cf, ans, s); else if (p.b) p.b->search(TE[i], ans, s); else p.e->search(TE[i], ans, s); double us = secs(a, Clk::now()) * 1e6;
        const std::vector<uint32_t>& ord = p.z ? p.zorder : p.b ? p.b->order : p.e->order; u64 h = 0; for (uint32_t x : ans) h += mix(ord[x]); if (q == 0) { ref[i] = h; refn[i] = (uint32_t)ans.size(); } else if (h != ref[i] || refn[i] != ans.size()) bad[k]++; W[k].push_back({us, (double)s.pages, (double)ans.size(), (double)(p.s->reads - r0), (double)s.open}); }
    std::printf("{\"control_us_end\":%.1f,\"queries_done\":%zu,\"queries_wanted\":%zu}\n", probe(500, 3), done, nc);
    for (size_t k = 0; k < np && done; k++) { Row m{0, 0, 0, 0, 0}; std::vector<double> t; for (auto& r : W[k]) { m.us += r.us; m.pages += r.pages; m.answers += r.answers; m.reads += r.reads; m.open += r.open; t.push_back(r.us); if (outc) std::fwrite(&r, 8, 5, outc); } std::sort(t.begin(), t.end());
      std::printf("{\"method\":\"%s\",\"mode\":\"cold\",\"queries\":%zu,\"mem_bytes_per_box\":%.3f,\"row_bytes_per_box\":%.3f,\"answers\":%.2f,\"pages\":%.3f,\"disk_reads\":%.3f,\"disk_pages\":%.3f,\"read_along\":%.3f,\"open\":%.3f,\"us_mean\":%.1f,\"us_median\":%.1f,\"us_p95\":%.1f,\"wrong\":%llu}\n", P[k].m.c_str(), done, P[k].mem / X.n, P[k].rows / X.n, m.answers / done, m.pages / done, m.reads / done, P[k].s ? (double)(P[k].s->pages - g0[k]) / done : P[k].kp / done, P[k].s ? (double)(P[k].s->along - a0[k]) / done : 0.0, m.open / done, m.us / done, t[done / 2], t[(size_t)(done * 0.95)], (unsigned long long)bad[k]); std::fflush(stdout); }
    if (outc) std::fclose(outc);
    return 0;
  }
  std::unique_ptr<BitIndex> bi; std::string bikey, wkey; std::unique_ptr<DiskSource> bdisk, edisk; bool bpacked = false;
  for (auto& m : M) {
    std::vector<std::string> f; { std::stringstream ss(m); std::string s; while (std::getline(ss, s, ':')) f.push_back(s); }
    bool corner = f[0] == "C"; double bits = 0, tb = 0, used = 0; size_t mem = 0, dirmem = 0; Answer ans; std::vector<double> best(nq), low(nq); std::vector<BitIndex::Profile> pf(nq), pg(nq), pc(nq); double colbytes = 0; std::string kept_note; const bool prof = o["prof"] == "1"; double pred = -1, qps1 = 0, qpsT = 0, extra = 0; std::vector<Stats> st(nq); u64 bad = 0, tot = 0; double price = 0, sides = -1, first = -1, flo = -1, flp = -1, fls = -1, loss = -1, losss = -1, sorted = 0; u64 cachemiss = 0; double rowbytes = 4096.0 / (4096 / (8 * d)); std::string sb = "[]", sw = "[]"; double usedsides = -1;
    auto measure = [&](auto& ix, const std::vector<uint32_t>& ord) {
      if (reps == 0 && !disk) {                    // counts and answers only, every query once, all threads
#pragma omp parallel
        { Answer an; u64 b = 0, t = 0;
#pragma omp for schedule(dynamic, 1)
          for (size_t i = 0; i < nq; i++) { Stats s; ix.search(TE[i], an, s); st[i] = s; u64 h = 0; for (uint32_t p : an) h += mix(ord[p]); if (have_ref) b += h != ref[i] || an.size() != refn[i]; else { ref[i] = h; refn[i] = (uint32_t)an.size(); } t += an.size(); }
#pragma omp critical
          { bad += b; tot += t; } }
        have_ref = true; std::fill(best.begin(), best.end(), 0.0); low = best; return; }
      std::vector<std::vector<float>> tm(nq, std::vector<float>(reps));
      for (int r = -1; r < reps; r++) { if (r == -1 && disk) continue; for (size_t qi = 0; qi < nq; qi++) { size_t i = (qi * 7919 + 13) % nq; Stats s; auto a = Clk::now(); ix.search(TE[i], ans, s); auto b = Clk::now(); if (r >= 0) tm[i][r] = (float)(secs(a, b) * 1e9);
          if (r <= 0) { st[i] = s; u64 h = 0; for (uint32_t p : ans) h += mix(ord[p]); if (have_ref) { if (h != ref[i] || ans.size() != refn[i]) bad++; } else { ref[i] = h; refn[i] = (uint32_t)ans.size(); } if (r == 0 || disk) tot += ans.size(); } } if (r == (disk ? 0 : -1)) have_ref = true; }
      int TT = std::stoi(o["qps_threads"]); if (!disk && TT > 0) for (int th : {1, TT}) { double el = 1e30; int R = std::max(1, std::stoi(o["qps_reps"]));
#ifdef _OPENMP
        for (int w = 0; w < 2; w++) { auto a = Clk::now();
#pragma omp parallel num_threads(th)
          { Answer an; Stats s;
#pragma omp for schedule(dynamic, 1) nowait
            for (long i = 0; i < (long)(nq * R); i++) ix.search(TE[(i * 7919 + 13) % nq], an, s); }
          el = std::min(el, secs(a, Clk::now())); }
#endif
        (th == 1 ? qps1 : qpsT) = nq * R / el; if (TT == 1) qpsT = qps1; }
      for (size_t i = 0; i < nq; i++) { auto v = tm[i]; std::sort(v.begin(), v.end()); best[i] = v[v.size() / 2]; low[i] = v[0]; }
    };
    size_t leafbytes = 0;
    if (f[0] == "sketch") { auto t0 = Clk::now(); SketchScan K; K.build(X); tb = secs(t0, Clk::now()); bits = 16.0 * d; mem = K.bytes(); leafbytes = mem; measure(K, K.order); }
    else if (f[0] == "scan" || f[1] == "exact") {
      int rpp = 4096 / (8 * d), leaf = f[0] == "scan" ? 512 : (disk || std::stoi(f[2]) == 0 ? rpp : std::stoi(f[2])), fan = f[0] == "scan" ? 512 : std::stoi(f[3]); std::vector<uint32_t> ord; if (f[0] == "scan") { ord.resize(X.n); std::iota(ord.begin(), ord.end(), 0u); } else ord = order_for(corner, leaf, fan);
      auto t0 = Clk::now(); ExactTree E; E.build(X, ord, leaf, fan, corner); E.no_dir = f[0] == "scan"; tb = secs(t0, Clk::now()); bits = 64.0 * d; mem = E.bytes(true); dirmem = E.bytes(false); leafbytes = mem - dirmem; std::unique_ptr<CachedSource> cs;
      if (disk && f[0] != "scan") { edisk.reset(new DiskSource(o["dir"], std::stoi(o["qd"]))); edisk->join = std::stoi(o["join"]); edisk->gap = (uint32_t)std::stoi(o["gap"]); size_t np = E.lv[0]->blocks; put_leaves(*edisk, E);
        E.leaf_on_disk = true; E.src = edisk.get(); size_t cap = (size_t)(std::stod(o["cache_mb"]) * 1048576 / 4096); if (cap) { cs.reset(new CachedSource(*edisk, np, cap)); E.src = cs.get(); } mem = dirmem + cap * 4096; }
      measure(E, E.order); if (cs) cachemiss = cs->miss;
      if (prof && f[0] != "scan" && leaf == rpp && !disk) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < nq; i++) pf[i] = E.profile(TE[i], rpp); }
#ifdef WITH_KIT
    } else if (f[0] == "K" && o["kitpack"] == "1") {      // the same methods with pages packed without loss and a cache of such pages; settings by the second half of the log on every step-th box, one build for all memory sizes
      const double M_ = std::stod(f[2]); auto t0 = Clk::now(); auto& SR = boxb::store_rule(); SR.cache = true; SR.gap = GAP; SR.pack = true; SR.per_page = std::stod(o["perpage"]); static std::vector<uint8_t> wh; if (wh.empty()) { wh = whole_dims(X); SR.whole = wh;
        SR.tight = [&](const std::vector<float>& rows, size_t n, int dd, const std::vector<uint32_t>& parts, size_t most) { PackedPages P; P.d = dd; P.whole = wh; std::vector<std::pair<size_t, size_t>> seg; for (size_t i = 0; i + 1 < parts.size(); i++) for (size_t a = parts[i]; a < parts[i + 1]; a += 32768) seg.push_back({a, std::min<size_t>(parts[i + 1], a + 32768)}); std::vector<std::vector<uint32_t>> st(seg.size());
#pragma omp parallel for schedule(dynamic, 1)
          for (size_t q = 0; q < seg.size(); q++) { size_t a = seg[q].first, end = seg[q].second, guess = (size_t)std::max(1.0, SR.per_page); std::vector<PackedPages::Col> C; std::vector<std::vector<int64_t>> K;
            while (a < end) { const size_t e = std::min(end, a + most); size_t lo = 0, hi = e - a + 1, r = std::max<size_t>(1, std::min(guess, e - a)), up = 0; while (hi - lo > 1) { if (P.plan(rows.data(), a, r, C, K) <= PackedPages::PB) { lo = r; if (hi == e - a + 1 && r < e - a) { up++; r = std::min(e - a, r + std::max<size_t>(1, r >> 3) * (up > 2 ? 4 : 1)); if (r >= hi) r = (lo + hi) / 2; } else r = (lo + hi) / 2; } else { hi = r; r = (lo + hi) / 2; } if (r <= lo) r = lo + 1; if (hi - lo <= std::max<size_t>(1, lo >> 7)) break; }
              if (!lo) throw std::runtime_error("one box does not fit into a page"); st[q].push_back((uint32_t)a); a += lo; guess = lo; } }
          std::vector<uint32_t> out_; for (auto& v : st) out_.insert(out_.end(), v.begin(), v.end()); out_.push_back((uint32_t)n); return out_; }; }
      static std::vector<boxb::Query> kt, ke; if (ke.empty()) { kt = kit_queries(TR); ke = kit_queries(TE); } static std::unique_ptr<boxb::BoxSet> all; if (!all) all.reset(new boxb::BoxSet(kit_boxes(X, 1)));
      auto lists = [&](boxb::Index& ix, const std::vector<boxb::Query>& Q, std::vector<Rounds>& R, bool check) { boxb::ResultSink O; R.assign(Q.size(), {}); for (size_t i = 0; i < Q.size(); i++) { boxb::Counters c; O.clear(); SR.tape.clear(); ix.query(Q[i], O, c); std::vector<uint32_t> seen, n, u;          // a page that an earlier round of the query has brought is there
            for (auto& r : SR.tape) { n.clear(); std::set_difference(r.begin(), r.end(), seen.begin(), seen.end(), std::back_inserter(n)); if (n.empty()) continue; u.clear(); std::set_union(seen.begin(), seen.end(), n.begin(), n.end(), std::back_inserter(u)); seen.swap(u); R[i].push_back(n); }
            if (check) { u64 h = 0; for (uint32_t x : O.ids) h += mix(x); if (have_ref) { if (h != ref[i] || O.ids.size() != refn[i]) bad++; } else { ref[i] = h; refn[i] = (uint32_t)O.ids.size(); } tot += O.ids.size(); st[i].open = c.candidates; st[i].pages = seen.size(); } } if (check) have_ref = true; };
      auto touch = [&](CacheCount& c, const Rounds& R) { CacheCount::Miss t{0, 0, 0}; for (auto& r : R) { const auto w = c.touch(r); t.pages += w.pages; t.joined += w.joined; t.near += w.near; } return t; };
      auto room = [&](double bytes, double map, size_t np) { return std::min<size_t>(np, (size_t)std::max(1.0, (bytes - map) / 4096)); };
      static std::map<std::string, boxb::Params> chosen; if (f.size() > 3) chosen[m] = kit_params(f[3]);
      if (!chosen.count(m)) { std::vector<std::pair<std::string, double>> Ms; for (auto& x : M) { std::vector<std::string> g; { std::stringstream ss(x); std::string s_; while (std::getline(ss, s_, ':')) g.push_back(s_); } if (g[0] == "K" && g[1] == f[1] && g.size() == 3) Ms.push_back({x, std::stod(g[2])}); }
        auto g = boxb::make_index(f[1])->grid(d, X.n); if (g.size() > 12) g.resize(12); const size_t step = X.n > 2000000 ? X.n / 1000000 : 1; const std::vector<boxb::Query> half(kt.begin(), kt.begin() + kt.size() / 2); std::unique_ptr<boxb::BoxSet> part; if (step > 1) part.reset(new boxb::BoxSet(kit_boxes(X, step))); const boxb::BoxSet& b = part ? *part : *all; std::vector<double> best_(Ms.size(), 1e300), lb(Ms.size(), 0);
        auto attempt = [&](const boxb::Params& p) { auto ix = kit_build(f[1], p, b, half, M_ * b.n, o["dir"]); const size_t np = SR.last->file_pages(); const double map = (double)SR.last->map_bytes(), leafb = SR.leaf_bytes; std::vector<Rounds> R; lists(*ix, kt, R, false);
          for (size_t z = 0; z < Ms.size(); z++) { CacheCount c(np, room(Ms[z].second * b.n, map, np)); double h = 0; for (size_t i = 0; i < R.size(); i++) { if (i == R.size() / 2 && FILL) c.fill(1); const auto w = touch(c, R[i]); if (i >= R.size() / 2) h += w.pages; } h /= std::max<size_t>(1, R.size() - R.size() / 2); std::fprintf(stderr, "kit packed %s, %zu boxes, %s, %.2f bytes: held-out pages %.3f, %.1f bytes per box on disk\n", f[1].c_str(), b.n, p.str().c_str(), Ms[z].second, h, 4096.0 * np / b.n); if (h < best_[z]) { best_[z] = h; chosen[Ms[z].first] = p; lb[z] = leafb; } } };
        for (auto& p : g) attempt(p); if (f[1] == "crtree") { std::vector<boxb::Params> more; for (size_t z = 0; z < Ms.size(); z++) { boxb::Params p = chosen[Ms[z].first]; if (lb[z] > 0) p["C"] = std::floor(0.92 * 4096 / lb[z]); bool in = false; for (auto& q : more) in |= q.str() == p.str(); if (!in) more.push_back(p); } for (auto& p : more) attempt(p); } }
      struct Kit { std::string key; size_t np = 0; double map = 0, secs_ = 0; std::vector<Rounds> log, test; u64 bad = 0, tot = 0; std::vector<Stats> st; }; static Kit K; const boxb::Params use = chosen[m]; const std::string key = f[1] + use.str();
      if (K.key != key) { K = Kit(); K.key = key; auto ix = kit_build(f[1], use, *all, kt, M_ * X.n, o["dir"]); K.np = SR.last->file_pages(); K.map = (double)SR.last->map_bytes(); lists(*ix, kt, K.log, false); lists(*ix, ke, K.test, true); K.bad = bad; K.tot = tot; K.st = st; } bad = K.bad; tot = K.tot; st = K.st;
      const size_t cap = room(M_ * X.n, K.map, K.np); CacheCount c0(K.np, cap); for (auto& R : K.log) touch(c0, R); const size_t u0 = c0.used(); auto go = [&](CacheCount c, double part, std::vector<BitIndex::Profile>& r) { for (size_t i = 0; i < nq; i++) { const auto w = touch(c, K.test[i]); r[i].pages += part * w.pages; r[i].joined += part * w.joined; r[i].near += part * w.near; } return c.used(); };
      const size_t u1 = go(c0, 1, pg); if (!FILL) pf = pg; else for (int s_ = 1; s_ <= FILL; s_++) { CacheCount c = c0; c.fill(s_); go(c, 1.0 / FILL, pf); }
      tb = secs(t0, Clk::now()); kept_note = use.str(); for (auto& c : kept_note) if (c == ',' || c == '"') c = ' '; char t[160]; std::snprintf(t, 160, "; cache places %zu; used after the log %zu; after the test %zu; pages of the file %zu", cap, u0, u1, K.np); kept_note += t; rowbytes = 4096.0 * K.np / X.n; mem = (size_t)(K.map + 4096.0 * cap); dirmem = mem; bits = 8.0 * mem / X.n; std::vector<double> z0(nq, 0); best = low = z0;
    } else if (f[0] == "K") {                      // K:name:M[:parameters]  published method with its own code, M bytes per box for a page cache (directory, inner nodes, codes and data go through it), filled by the log
      const double M = std::stod(f[2]); auto t0 = Clk::now(); boxb::store_rule().cache = true; boxb::store_rule().gap = GAP; static std::vector<boxb::Query> kt, ke; if (ke.empty()) { kt = kit_queries(TR); ke = kit_queries(TE); } static std::unique_ptr<boxb::BoxSet> all; if (!all) all.reset(new boxb::BoxSet(kit_boxes(X, 1))); boxb::ResultSink O; boxb::Params use;
      auto held = [&](boxb::Index& ix) { double z = 0; for (size_t i = 0; i < kt.size(); i++) { boxb::Counters c; O.clear(); ix.query(kt[i], O, c); if (2 * i >= kt.size()) z += (double)c.io_pages; } return z / std::max<size_t>(1, kt.size() - kt.size() / 2); };
      if (f.size() > 3) use = kit_params(f[3]); else { auto g = boxb::make_index(f[1])->grid(d, X.n); if (g.size() > 12) g.resize(12); std::vector<std::pair<double, size_t>> r; const size_t step = X.n > 2000000 ? X.n / 1000000 : 1; const std::vector<boxb::Query> half(kt.begin(), kt.begin() + kt.size() / 2);       // settings of the kit: all on every step-th box, the best two on all boxes
        if (g.size() > 1) { std::unique_ptr<boxb::BoxSet> part; if (step > 1) part.reset(new boxb::BoxSet(kit_boxes(X, step))); const boxb::BoxSet& b = part ? *part : *all; for (size_t i = 0; i < g.size(); i++) { auto ix = kit_build(f[1], g[i], b, half, M * b.n, o["dir"]); r.push_back({held(*ix), i}); std::fprintf(stderr, "kit %s, %zu boxes, %s: held-out pages %.3f\n", f[1].c_str(), b.n, g[i].str().c_str(), r.back().first); } std::sort(r.begin(), r.end()); }
        if (step > 1 && r.size() > 1) { double best = 1e300; size_t bi_ = 0; for (int z = 0; z < 2; z++) { auto ix = kit_build(f[1], g[r[z].second], *all, half, M * X.n, o["dir"]); const double h = held(*ix); std::fprintf(stderr, "kit %s, all boxes, %s: held-out pages %.3f\n", f[1].c_str(), g[r[z].second].str().c_str(), h); if (h < best) best = h, bi_ = r[z].second; } use = g[bi_]; } else use = g[r.empty() ? 0 : r[0].second]; }
      auto ix = kit_build(f[1], use, *all, kt, M * X.n, o["dir"]); tb = secs(t0, Clk::now()); held(*ix); kept_note = use.str(); for (auto& c : kept_note) if (c == ',' || c == '"') c = ' '; rowbytes = (double)ix->bytes() / X.n; mem = ix->pinned_bytes(); dirmem = mem; bits = 8.0 * mem / X.n;
      for (size_t i = 0; i < nq; i++) { boxb::Counters c; O.clear(); ix->query(ke[i], O, c); u64 h = 0; for (uint32_t x : O.ids) h += mix(x); if (have_ref) { if (h != ref[i] || O.ids.size() != refn[i]) bad++; } else { ref[i] = h; refn[i] = (uint32_t)O.ids.size(); } tot += O.ids.size(); pf[i].pages = (double)c.io_pages; pf[i].joined = (double)c.io_joined; pf[i].near = (double)c.io_requests; st[i].pages = c.total_pages(); st[i].open = c.candidates; } have_ref = true; pg = pf; std::vector<double> z0(nq, 0); best = low = z0;
#endif
    } else if (f[0] == "Z") {                      // Z:zone:M[:rows|cols[:G[:order]]]  block index without codes, M bytes per box for directory and page cache; order, group size and layout by the pages that the second half of the log misses; all budgets of the list in one pass
      struct Best { double held = 1e300; std::vector<BitIndex::Profile> p, p0; double mem = 0, disk = 0; std::string note; }; static std::map<std::string, Best> zres; auto t0 = Clk::now();
      if (!zres.count(m)) { std::string rest; for (size_t i = 3; i < f.size(); i++) rest += ":" + f[i]; std::vector<std::pair<std::string, double>> Ms; for (auto& x : M) { std::vector<std::string> g; { std::stringstream ss(x); std::string s; while (std::getline(ss, s, ':')) g.push_back(s); } if (g[0] != "Z") continue; std::string r2; for (size_t i = 3; i < g.size(); i++) r2 += ":" + g[i]; if (r2 == rest) Ms.push_back({x, std::stod(g[2])}), zres[x]; }
        const std::string onlyL = f.size() > 3 ? f[3] : "", onlyT = f.size() > 5 ? f[5] : ""; const int onlyG = f.size() > 4 ? std::stoi(f[4]) : 0; std::vector<uint8_t> wh = whole_dims(X), sa = point_dims(X); double most = 0; for (auto& x : Ms) most = std::max(most, x.second);
        for (std::string T : {"R", "B", "H", "Q1", "Q4"}) { if (!onlyT.empty() && T != onlyT) continue; AlignedVec<float> rows; std::vector<uint32_t> parts; zone_rows(T, rows, parts); PackedPages P; ColumnPages C; if (onlyL != "cols") P.build(rows.p, X.n, d, wh); if (onlyL != "rows") C.build(rows.p, X.n, d, wh, sa, true);
          for (int G : {16, 32, 64, 128, 256, 512}) { if ((onlyG && G != onlyG) || (G == 16 && !FILL)) continue; ZoneIndex Zi; Zi.build(rows.p, X.n, d, G, parts); for (int col = 0; col < 2; col++) { if ((col && onlyL == "rows") || (!col && onlyL == "cols")) continue; const double dir = (double)Zi.bytes() + (col ? (double)C.map_bytes() : 4.0 * P.start.size()); if (dir > most * X.n) continue; const size_t np = col ? C.pages : P.pages();
              std::vector<Rounds> la(TR.size()), lb(nq);
#pragma omp parallel
              { std::unique_ptr<ColumnTape> t; if (col) t.reset(new ColumnTape(C)); auto one = [&](const Query& q, Rounds& o) { if (col) t->run(Zi, q, o); else { o.assign(1, {}); Zi.touched_rows(q, P, o[0]); } };
#pragma omp for schedule(dynamic, 1) nowait
                for (size_t i = 0; i < TR.size(); i++) one(TR[i], la[i]);
#pragma omp for schedule(dynamic, 1)
                for (size_t i = 0; i < nq; i++) one(TE[i], lb[i]); }
              for (auto& x : Ms) { const double left = x.second * X.n - dir; if (left < 0) continue; const size_t cap = std::min(np, (size_t)(left / 4096)); CacheCount c1(np, cap), c2(np, cap); double held = 0, tp = 0, tj = 0, tn = 0; std::vector<BitIndex::Profile> r(nq); auto touch = [&](CacheCount& c, const Rounds& R) { CacheCount::Miss t{0, 0, 0}; for (auto& o : R) { const auto w = cap ? c.touch(o) : CacheCount::Miss{(double)o.size(), requests(o, 0), requests(o, GAP)}; t.pages += w.pages; t.joined += w.joined; t.near += w.near; } return t; };
                for (size_t i = 0; i < TR.size(); i++) { if (FILL && cap && 2 * i >= TR.size() && 2 * (i - 1) < TR.size() && i) c1.fill(1); auto w = touch(c1, la[i]); if (2 * i >= TR.size()) held += w.pages; } held /= std::max<size_t>(1, TR.size() - TR.size() / 2); for (auto& o_ : la) touch(c2, o_); const size_t u0 = c2.used(); std::vector<BitIndex::Profile> r0(nq); size_t u1 = 0;
                auto go = [&](CacheCount c, double part, std::vector<BitIndex::Profile>& r) { for (size_t i = 0; i < nq; i++) { auto w = touch(c, lb[i]); r[i].pages += part * w.pages; r[i].joined += part * w.joined; r[i].near += part * w.near; } return c.used(); }; u1 = go(c2, 1, r0); if (!FILL || !cap) r = r0; else for (int s = 1; s <= FILL; s++) { CacheCount c = c2; c.fill(s); go(c, 1.0 / FILL, r); } for (auto& x_ : r) tp += x_.pages, tj += x_.joined, tn += x_.near;
                char t[200]; std::snprintf(t, 200, "%s:%d:%s; cache places %zu; used after the log %zu; after the test %zu; pages of the file %zu", col ? "cols" : "rows", G, T.c_str(), cap, u0, u1, np); std::fprintf(stderr, "zone %.2f bytes per box: %s: directory %.2f, disk %.1f bytes per box, held-out pages %.3f, test pages %.3f requests %.3f with gaps %.3f\n", x.second, t, dir / X.n, (double)np * 4096 / X.n, held, tp / nq, tj / nq, tn / nq);
                Best& B = zres[x.first]; if (held < B.held) { B.held = held; B.p = r; B.p0 = r0; B.mem = dir + (double)cap * 4096; B.disk = (double)np * 4096 / X.n; B.note = t; } } } } } }
      Best& B = zres[m];
      tb = secs(t0, Clk::now()); pf = B.p.empty() ? pf : B.p; pg = B.p0.empty() ? pf : B.p0; kept_note = B.note; mem = (size_t)B.mem; dirmem = mem; rowbytes = B.disk; bits = 8 * B.mem / X.n; std::vector<double> z0(nq, 0); best = low = z0;
    } else if (f[1] == "packed") {
      static std::unique_ptr<PackedPages> pk; static std::unique_ptr<ExactTree> E; static std::string ek; static std::unique_ptr<Lists> pl; std::string nk = f[0] + f[2]; const bool sim = f.size() > 3 && !disk; auto t0 = Clk::now();
      if (disk || ek != nk) { ek = disk ? "" : nk; E.reset(); pk.reset(); pl.reset(); packed_tree(f[0], std::stoi(f[2]), pk, E); } tb = secs(t0, Clk::now()); rowbytes = (double)pk->data.n / X.n; bits = 8 * rowbytes; dirmem = E->bytes(false); mem = dirmem + (disk ? 0 : pk->data.n); leafbytes = pk->data.n;
      if (prof && !disk) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < nq; i++) pf[i] = E->profile(TE[i], 1); }
      if (sim) {
        if (!pl) pl.reset(new Lists(page_lists([&](const Query& q, std::vector<uint32_t>& a, std::vector<uint32_t>& b) { E->touched(q, 1, a, b); })));
        const size_t np = pk->pages(), cap = std::min(np, std::max<size_t>(1, (size_t)(std::stod(f[3]) * X.n / 4096))); count_cache(*pl, np, cap, pf, &pg); kept_note = cache_note;
        mem = dirmem + cap * 4096; bits = 8.0 * cap * 4096 / X.n; leafbytes = cap * 4096; }
      std::unique_ptr<CachedSource> cs; if (disk) { size_t np = pk->pages(); edisk.reset(new DiskSource(o["dir"], std::stoi(o["qd"]))); edisk->join = std::stoi(o["join"]); edisk->gap = (uint32_t)std::stoi(o["gap"]); edisk->put(pk->data.p, pk->data.n); pk->data.alloc(0); E->leaf_on_disk = true; E->src = edisk.get(); size_t cap = f.size() > 3 ? (size_t)(std::stod(f[3]) * X.n / 4096) : 0; if (cap) { cap = std::min(cap, np); cs.reset(new CachedSource(*edisk, np, cap)); E->src = cs.get(); mem += cap * 4096; } }
      if (sim) { std::vector<double> z(nq, 0); best = low = z; } else measure(*E, E->order); if (cs) cachemiss = cs->miss;
    } else {
      const std::string key = order_key(f[0], std::stod(f[2]));
      if (bikey != key) { bi.reset(new BitIndex); bi->dual = corner; bi->set_rows(X, order_as(key, BN, BN)); bi->shape(false); bikey = key; bdisk.reset(); } packing = key;
      BitIndex& I = *bi; auto t0 = Clk::now(); double S = std::stod(f[2]); std::string k = f[1]; extra = 0;
      code_all(I, k, S, m, used, price, extra);
      tb = secs(t0, Clk::now()); { AllocOpt a3 = ao; a3.agnostic = false; Weights W3 = I.weights(0, TR, dom, a3); pred = I.predict_open(0, W3); usedsides = sides_with_bits(I); sb = side_table(I, nullptr); if (wkey != key) { wkey = key; sw = side_table(I, &W3); } else sw = "[]"; } bits = used; mem = I.bytes() + (size_t)(extra * X.n); dirmem = mem - I.lv[0].pl.n * sizeof(Plane); leafbytes = I.lv[0].pl.n * sizeof(Plane);
      const bool pck = f.back() == "p"; std::shared_ptr<PackedPages> pp; if (pck) { pp = pages_for(I); I.packed = pp.get(); rowbytes = (double)pp->data.n / X.n; mem += 4 * pp->start.size(); dirmem += 4 * pp->start.size(); }
      if (disk) { static u64 bver = 0; if (!bdisk || bver != I.version || pck != bpacked) { bver = I.version; bpacked = pck; bdisk.reset(new DiskSource(o["dir"], std::stoi(o["qd"]))); bdisk->join = std::stoi(o["join"]); bdisk->gap = (uint32_t)std::stoi(o["gap"]); if (pck) bdisk->put(pp->data.p, pp->data.n); else put_rows(*bdisk, I); } I.src = bdisk.get(); }
      I.scan_all = k == "pscan"; measure(I, I.order); I.src = nullptr; I.scan_all = false;
      if (prof) { static std::string lk; static double l0 = 0, l1 = 0; if (lk != key) { lk = key; l0 = I.lossless_bits(false); l1 = I.lossless_bits(true); } loss = l0; losss = l1;
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t i = 0; i < nq; i++) pf[i] = I.profile(TE[i]);
        if (f.size() > 4 && f[3] == "k") { auto pp = pages_for(I); I.packed = pp.get(); rowbytes = (double)pp->data.n / X.n; const size_t np = pp->pages(), cap = std::min(np, (size_t)(std::stod(f[4]) * X.n / 4096)); mem += 4 * pp->start.size() + cap * 4096;
          const Lists L = page_lists([&](const Query& q, std::vector<uint32_t>& a, std::vector<uint32_t>& b) { I.touched(q, a, b); }); count_cache(L, np, cap, pf); I.packed = nullptr; }
        if (f.back() == "b") { auto pp = pages_for(I); I.packed = pp.get(); rowbytes = (double)pp->data.n / X.n;
#pragma omp parallel for schedule(dynamic, 1)
          for (size_t i = 0; i < nq; i++) pg[i] = I.profile(TE[i]); I.packed = nullptr; if (o["cols"] == "1") { const auto cp_ = columns_for(I); const ColumnPages& C = *cp_; colbytes = (double)C.bytes() / X.n;
#pragma omp parallel
          { ColumnTape t(C); Rounds o;
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < nq; i++) { t.run(I, TE[i], o); pc[i] = count_rounds(o); } }
          double lr = 0, lc = 0; I.packed = pp.get();
#pragma omp parallel reduction(+ : lr, lc)
          { ColumnTape t(C); Rounds r; std::vector<uint32_t> o, a;
#pragma omp for schedule(dynamic, 1)
            for (size_t i = 0; i < TR.size(); i++) { I.touched(TR[i], o, a); lr += (double)o.size(); t.run(I, TR[i], r); lc += count_rounds(r).pages; } } I.packed = nullptr; char t[120]; std::snprintf(t, 120, "%s; pages per logged query: rows %.3f, columns %.3f", lr <= lc ? "rows" : "cols", lr / TR.size(), lc / TR.size()); kept_note = t; mem += 4 * pp->start.size() > C.map_bytes() ? 4 * pp->start.size() : C.map_bytes(); } }
        size_t so = 0; for (uint8_t x : I.lv[0].srt) so += x != NOSORT; sorted = (double)so / I.lv[0].blocks; }
      I.packed = nullptr;
      if (o["cert"] == "1") { static std::string ck; static BitIndex::Curves cu; static std::map<double, std::array<double, 3>> fl; if (ck != key) { cu = I.curves(TE); ck = key; fl.clear(); } sides = (double)I.open_sides(TE) / nq; first = (double)I.first_order_sides(cu) / nq; double bt = std::max(S * 1.005, I.code_bits() + 0.005); if (I.code_bits() <= S * 1.005) bt = S * 1.005; if (!fl.count(bt)) fl[bt] = {I.floor_open(cu, bt, false) / nq, I.floor_open(cu, bt, true) / nq, I.floor_open(cu, bt, true, true) / nq}; flo = fl[bt][0]; flp = fl[bt][1]; fls = fl[bt][2]; }
    }
    Stats sum; for (auto& s : st) sum.add(s); auto total = [](const std::vector<BitIndex::Profile>& v) { BitIndex::Profile P; for (auto& x : v) { P.pages += x.pages; P.joined += x.joined; P.answer_pages += x.answer_pages; P.either += x.either; P.either_joined += x.either_joined; P.near += x.near; P.either_near += x.either_near; } return P; }; const BitIndex::Profile P0 = total(pf), P1 = total(pg); std::vector<double> t = best; std::sort(t.begin(), t.end()); double mean = std::accumulate(t.begin(), t.end(), 0.0) / nq;
    std::printf("{\"method\":\"%s\",\"n\":%zu,\"d\":%d,\"queries\":%zu,\"mode\":\"%s\",\"direct\":%d,\"bits_per_box\":%.2f,\"mem_bytes_per_box\":%.3f,\"dir_bytes_per_box\":%.3f,\"code_bytes_per_box\":%.3f,\"row_bytes_per_box\":%.3f,\"price\":%.4g,\"code_build_s\":%.3f,\"answers\":%.2f,\"nodes\":%.2f,\"blocks\":%.2f,\"planes\":%.1f,\"lines\":%.1f,\"open\":%.3f,\"wrong_open\":%.3f,\"pred_open\":%.3f,\"open_sides\":%.3f,\"first_sides\":%.3f,\"floor_sides\":%.3f,\"floor_all_codes\":%.3f,\"floor_with_sorted\":%.3f,\"joined\":%.3f,\"prof_pages\":%.3f,\"prof_joined\":%.3f,\"answer_pages\":%.3f,\"either_pages\":%.3f,\"either_joined\":%.3f,\"near\":%.3f,\"either_near\":%.3f,\"packed_pages\":%.3f,\"packed_joined\":%.3f,\"packed_near\":%.3f,\"packed_answer_pages\":%.3f,\"packed_either\":%.3f,\"packed_either_joined\":%.3f,\"packed_either_near\":%.3f,\"lossless_bits\":%.2f,\"lossless_bits_sorted\":%.2f,\"blocks_sorted\":%.3f,\"sure\":%.2f,\"full_blocks\":%.2f,\"pages\":%.3f,\"cache_miss\":%.3f,\"us_mean\":%.3f,\"us_median\":%.3f,\"us_p95\":%.3f,\"us_low_mean\":%.3f,\"qps_1\":%.1f,\"qps_T\":%.1f,\"order_s\":%.2f,\"wrong\":%llu,\"sides_with_bits\":%.3f,\"side_bits\":%s,\"side_weight\":%s,\"col_pages\":%.3f,\"col_joined\":%.3f,\"col_near\":%.3f,\"col_bytes_per_box\":%.3f,\"kept\":\"%s\"}\n", m.c_str(), X.n, d, nq, o["mode"].c_str(), disk ? (int)(f.size() < 2 ? 0 : (f[1] == "exact" || f[1] == "packed" ? edisk->direct : bdisk->direct)) : 0, bits, (double)mem / X.n, (double)dirmem / X.n, (double)leafbytes / X.n, rowbytes, price, tb, (double)tot / nq, (double)sum.nodes / nq, (double)sum.blocks / nq, (double)sum.planes / nq, (double)sum.lines / nq, (double)sum.open / nq, (double)sum.wrong_open / nq, pred, sides, first, flo, flp, fls, (double)sum.joined / nq, P0.pages / nq, P0.joined / nq, P0.answer_pages / nq, P0.either / nq, P0.either_joined / nq, P0.near / nq, P0.either_near / nq, P1.pages / nq, P1.joined / nq, P1.near / nq, P1.answer_pages / nq, P1.either / nq, P1.either_joined / nq, P1.either_near / nq, loss, losss, sorted, (double)sum.sure / nq, (double)sum.full / nq, (double)sum.pages / nq, (double)cachemiss / nq / std::max(1, reps), mean / 1e3, t[nq / 2] / 1e3, t[(size_t)(nq * 0.95)] / 1e3, std::accumulate(low.begin(), low.end(), 0.0) / nq / 1e3, qps1, qpsT, last_order, (unsigned long long)bad, usedsides, sb.c_str(), sw.c_str(), total(pc).pages / nq, total(pc).joined / nq, total(pc).near / nq, colbytes, kept_note.c_str());
    std::fflush(stdout);
    if (out) for (size_t i = 0; i < nq; i++) { double r[24] = {best[i], low[i], (double)st[i].open, (double)st[i].pages, (double)st[i].blocks, (double)st[i].planes, (double)refn[i], pf[i].pages, pf[i].joined, pf[i].answer_pages, pf[i].either, pf[i].either_joined, pf[i].near, pf[i].either_near, pg[i].pages, pg[i].joined, pg[i].answer_pages, pg[i].either, pg[i].either_joined, pg[i].near, pg[i].either_near, pc[i].pages, pc[i].joined, pc[i].near}; std::fwrite(r, 8, 24, out); }
  }
  if (out) std::fclose(out);
  return 0;
}
