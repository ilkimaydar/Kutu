// box_bench core: data model, query semantics, counters, abstract index interface.
//
// OBJECTS   closed boxes [lo,hi] in R^d, float32, finite, lo_j <= hi_j; id = row number.
// QUERIES   predicate p, box [lo,hi], and the list `dims` of the k constrained dimensions
//           (sorted, 1 <= k <= d).  An unconstrained dimension is ignored by EVERY predicate.
//           Constrained sides may be infinite (-inf / +inf); lo_j <= hi_j is required.
//   INTERSECTS   for all constrained j: l_j <= qh_j and h_j >= ql_j
//   CONTAINED_BY for all constrained j: l_j >= ql_j and h_j <= qh_j   (object inside query)
//   CONTAINS     for all constrained j: l_j <= ql_j and h_j >= qh_j   (object covers query)
//   EQUALS       for all constrained j: l_j == ql_j and h_j == qh_j
// RESULT    set of ids; canonical form = ascending ids; hash = result_hash().
#pragma once
#include <algorithm>
#include <cfloat>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

namespace boxb {

constexpr float FINF = std::numeric_limits<float>::infinity();

enum Pred : uint8_t { INTERSECTS = 0, CONTAINED_BY = 1, CONTAINS = 2, EQUALS = 3 };
inline const char* pred_name(int p) {
  static const char* n[] = {"intersects", "contained_by", "contains", "equals"};
  return n[p];
}

struct BoxSet {                       // row-major: lo[i*d+j], hi[i*d+j]
  int d = 0;
  size_t n = 0;
  std::vector<float> lo, hi;
  void resize(int d_, size_t n_) { d = d_; n = n_; lo.resize(n * d); hi.resize(n * d); }
  const float* l(size_t i) const { return lo.data() + i * d; }
  const float* h(size_t i) const { return hi.data() + i * d; }
};

struct Query {
  Pred pred = INTERSECTS;
  std::vector<uint16_t> dims;         // constrained dimensions, ascending
  std::vector<float> lo, hi;          // size d; -inf/+inf where unconstrained
};

inline bool matches(const Query& q, const float* l, const float* h) {
  for (uint16_t j : q.dims) {
    bool ok = false;
    switch (q.pred) {
      case INTERSECTS:   ok = l[j] <= q.hi[j] && h[j] >= q.lo[j]; break;
      case CONTAINED_BY: ok = l[j] >= q.lo[j] && h[j] <= q.hi[j]; break;
      case CONTAINS:     ok = l[j] <= q.lo[j] && h[j] >= q.hi[j]; break;
      case EQUALS:       ok = l[j] == q.lo[j] && h[j] == q.hi[j]; break;
    }
    if (!ok) return false;
  }
  return true;
}

// Smallest and largest object extent per dimension, rounded outward ("catalog").
struct Extents {
  std::vector<double> m, M;
  void compute(const BoxSet& b) {
    m.assign(b.d, std::numeric_limits<double>::infinity()); M.assign(b.d, 0.0);
    for (size_t i = 0; i < b.n; i++) for (int j = 0; j < b.d; j++) {
      double e = (double)b.h(i)[j] - (double)b.l(i)[j];
      if (e < m[j]) m[j] = e;
      if (e > M[j]) M[j] = e;
    }
    for (int j = 0; j < b.d; j++) {
      if (b.n == 0) { m[j] = 0; M[j] = std::numeric_limits<double>::infinity(); }
      m[j] = std::max(0.0, std::nextafter(m[j], -1.0));
      M[j] = std::nextafter(M[j], std::numeric_limits<double>::infinity());
    }
  }
};
inline float round_dn(double x) { return std::isinf(x) ? (float)x : std::nextafterf((float)x, -FINF); }
inline float round_up(double x) { return std::isinf(x) ? (float)x : std::nextafterf((float)x, FINF); }

// Corner window of a query: object qualifies => for every constrained dimension j
//   Llo <= l_j <= Lhi and Hlo <= h_j <= Hhi.
// `base` bounds are also sufficient; `tight` ones use the extent catalog and are only necessary.
// An MBR [a,b] of a group can hold a qualifying object only if a_j <= t.Lhi and b_j >= t.Hlo.
struct Win1 { float Llo, Lhi, Hlo, Hhi; };
struct Window {
  std::vector<uint16_t> dims;
  std::vector<Win1> base, tight;      // parallel to dims
  bool empty = false;                 // provably no answer
};
inline void make_window(const Query& q, const Extents& e, Window& w) {
  w.dims = q.dims; w.base.resize(q.dims.size()); w.tight.resize(q.dims.size()); w.empty = false;
  for (size_t i = 0; i < q.dims.size(); i++) {
    int j = q.dims[i]; float a = q.lo[j], b = q.hi[j]; double m = e.m[j], M = e.M[j];
    Win1 s{-FINF, FINF, -FINF, FINF}, t;
    switch (q.pred) {
      case INTERSECTS:   s.Lhi = b; s.Hlo = a; t = s;
        t.Llo = round_dn((double)a - M); t.Hhi = round_up((double)b + M); break;
      case CONTAINED_BY: s.Llo = a; s.Hhi = b; t = s;
        t.Lhi = round_up((double)b - m); t.Hlo = round_dn((double)a + m); break;
      case CONTAINS:     s.Lhi = a; s.Hlo = b; t = s;
        t.Llo = round_dn((double)b - M); t.Hhi = round_up((double)a + M); break;
      default:           s = {a, a, b, b}; t = s;
    }
    if (std::isnan(t.Llo)) t.Llo = -FINF;
    if (std::isnan(t.Hhi)) t.Hhi = FINF;
    if (!(t.Llo <= t.Lhi) || !(t.Hlo <= t.Hhi)) w.empty = true;
    w.base[i] = s; w.tight[i] = t;
  }
}

// Page levels: 0 = data/leaf pages, 1..12 = inner levels (1 = parents of leaves),
// LV_DIR = flat directory / zone pages, LV_EXACT = exact pages read to refine approximations.
constexpr int LV_DIR = 14, LV_EXACT = 15, NLEVELS = 16;
struct Counters {
  uint64_t pages[NLEVELS] = {0};      // logical page reads by level (no buffer), our cost
  uint64_t io_pages = 0, io_requests = 0, io_joined = 0;   // physical reads after pinning, and read calls; io_joined (BOX paper): read calls if only neighbouring pages were joined
  uint64_t tested = 0;                // object entries looked at
  uint64_t candidates = 0;            // objects whose approximation could not decide them
  uint64_t results = 0;
  uint64_t total_pages() const { uint64_t s = 0; for (auto p : pages) s += p; return s; }
  void add(const Counters& o) {
    for (int i = 0; i < NLEVELS; i++) pages[i] += o.pages[i];
    io_pages += o.io_pages; io_requests += o.io_requests; io_joined += o.io_joined; tested += o.tested;
    candidates += o.candidates; results += o.results;
  }
};

struct ResultSink {
  std::vector<uint32_t> ids;
  inline void add(uint32_t id) { ids.push_back(id); }
  void clear() { ids.clear(); }
};
inline uint64_t mix64(uint64_t x) {
  x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
  return x;
}
inline uint64_t result_hash(const std::vector<uint32_t>& sorted) {
  uint64_t h = 0x9e3779b97f4a7c15ULL ^ sorted.size();
  for (uint32_t v : sorted) h = mix64(h ^ v) + 0x9e3779b97f4a7c15ULL;
  return h;
}

struct Params : std::map<std::string, double> {
  using std::map<std::string, double>::map;
  double get(const std::string& k, double def) const { auto it = find(k); return it == end() ? def : it->second; }
  std::string str() const {
    std::string s;
    for (auto& kv : *this) { char b[96]; snprintf(b, sizeof b, "%s%s=%g", s.empty() ? "" : ";", kv.first.c_str(), kv.second); s += b; }
    return s.empty() ? "default" : s;
  }
};

enum StoreMode { MEM = 0, DISK = 1 };
struct BuildConfig {
  size_t page_size = 4096;
  size_t memory_bytes = 0;            // DISK mode: pages pinned in RAM, upper levels first
  StoreMode mode = MEM;
  std::string path;                   // DISK mode: page file (removed by the destructor)
  Params params;
  uint64_t seed = 1;
};

class Index {
 public:
  virtual ~Index() {}
  virtual std::string name() const = 0;
  // Dimensions/sizes the method is meant for; the bench skips the rest (and says so).
  virtual bool supports(int d, size_t n) const { (void)d; (void)n; return true; }
  // Candidate parameter settings for the auto-tuner (at most 12, first = sensible default).
  virtual std::vector<Params> grid(int d, size_t n) const { (void)d; (void)n; return {Params{}}; }
  virtual void build(const BoxSet& boxes, const std::vector<Query>& sample, const BuildConfig& cfg) = 0;
  // Appends every qualifying id exactly once, any order.
  virtual void query(const Query& q, ResultSink& out, Counters& c) = 0;
  virtual size_t bytes() const = 0;   // all pages, directories included
  virtual size_t pinned_bytes() const { return 0; }
  template <class V> void visit(const Query& q, Counters& c, V&& v) {
    ResultSink s; query(q, s, c); for (uint32_t id : s.ids) v(id);
  }
};

std::unique_ptr<Index> make_index(const std::string& name);   // registry.cpp
std::vector<std::string> index_names();

inline uint64_t now_ns() {
  return std::chrono::duration_cast<std::chrono::nanoseconds>(
      std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---- common file format (little endian) ----
// boxes:   "BOXB0001" | u32 d | u32 0 | u64 n | n*d float32 lows (row-major) | n*d float32 highs
// queries: "BOXQ0001" | u32 d | u32 0 | u64 m | m x { u32 pred, u32 k, k x u16 dims, d f32 lo, d f32 hi }
void write_boxes(const std::string& path, const BoxSet& b);
BoxSet read_boxes(const std::string& path);
void write_queries(const std::string& path, int d, const std::vector<Query>& q);
std::vector<Query> read_queries(const std::string& path, int& d);

}  // namespace boxb
