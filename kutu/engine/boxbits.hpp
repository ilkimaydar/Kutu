// boxbits.hpp - index for boxes in many dimensions with a chosen number of bits for every bound.
// Header only, C++17, no dependencies. Exact answers for four predicates with partially specified queries.
//
// Idea. Boxes are packed into blocks of 512. Inside a block every bound is kept with a few bits, in vertical bit planes
// (one plane of a block = 64 bytes = one cache line). A test "bound <= t" or "bound >= t" on a code has three outcomes:
// true, false, open (query value and stored value fall into the same cell). Only open boxes need their exact floats.
// How many bits a bound gets is decided per block by one price per bit for the whole index (class Allocator).
// The second corner of a box is coded from the first one: k_h = k_l + D, and D needs few bits when extents are similar.
// The boxes of a block may be stored in the order of one side; the codes of that side then rise and cost about 7 bits less per box.
//
// Exactness. All cells come from one monotone map Q(x) = floor((x - a) * s) that is applied to data and to query values
// alike. Monotone: Q(x) < Q(t) implies x < t, Q(x) > Q(t) implies x > t. Rounding errors can only create more open cases.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#if defined(__AVX512F__) || defined(__AVX2__)
#include <immintrin.h>
#endif

namespace bb {
typedef uint64_t u64;
#ifndef BB_BN
#define BB_BN 512
#endif
#ifndef BB_GRID
#define BB_GRID 22
#endif
constexpr int BN = BB_BN, WD = BN / 64, GRID = BB_GRID;   // boxes per block (128, 256, 512, 1024 or 2048), 64-bit words per plane, finest grid (bits; at most 24, the precision of a float)
constexpr int MOST = GRID >= 20 ? 20 : GRID - 2;           // most bits of a side; a side of whole numbers may take as many as make it exact, up to GRID
constexpr int MAXT = 512;                        // most tests of one query (4 per dimension for "equals")

typedef u64 V __attribute__((vector_size(BB_BN / 8), aligned(BB_BN >= 512 ? 64 : BB_BN / 8), may_alias));   // one plane as a vector; the compiler maps it to registers of the machine
struct alignas(BB_BN >= 512 ? 64 : BB_BN / 8) Plane { u64 w[WD]; V& v() { return *(V*)w; } const V& v() const { return *(const V*)w; } };
template <class T> struct AlignedVec {           // page-aligned zeroed array without per-element construction
  T* p = nullptr; size_t n = 0;
  AlignedVec() {} AlignedVec(const AlignedVec&) = delete; AlignedVec& operator=(const AlignedVec&) = delete;
  AlignedVec(AlignedVec&& o) noexcept : p(o.p), n(o.n) { o.p = nullptr; o.n = 0; }
  ~AlignedVec() { std::free(p); }
  void alloc(size_t m) { std::free(p); n = m; size_t by = (m * sizeof(T) / 4096 + 1) * 4096; p = (T*)std::aligned_alloc(4096, by); if (!p) throw std::bad_alloc(); std::memset(p, 0, by); }
  T& operator[](size_t i) { return p[i]; } const T& operator[](size_t i) const { return p[i]; }
};

struct Answer {                                  // positions of the qualifying boxes; room for n + 64 entries, no checks per element
  std::vector<uint32_t> v; size_t k = 0; void room(size_t n) { if (v.size() < n + 64) v.resize(n + 64); } void clear() { k = 0; } size_t size() const { return k; }
  void push(uint32_t x) { v[k++] = x; } void range(size_t a, size_t b) { uint32_t* p = v.data() + k; for (size_t i = a; i < b; i++) *p++ = (uint32_t)i; k += b - a; }
  void mask(uint32_t base, u64 m) {              // base + i for every set bit i
    uint32_t* p = v.data() + k;
#if defined(__AVX512F__)
    if (__builtin_popcountll(m) > 8) { __m512i x = _mm512_add_epi32(_mm512_set1_epi32((int)base), _mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)); const __m512i st = _mm512_set1_epi32(16);
      for (int i = 0; i < 4; i++) { __mmask16 h = (__mmask16)(m >> (16 * i)); _mm512_storeu_si512(p, _mm512_maskz_compress_epi32(h, x)); p += __builtin_popcount(h); x = _mm512_add_epi32(x, st); } k = p - v.data(); return; }
#endif
    while (m) { *p++ = base + __builtin_ctzll(m); m &= m - 1; } k = p - v.data();
  }
  const uint32_t* begin() const { return v.data(); } const uint32_t* end() const { return v.data() + k; }
  template <class F> void pages(F page, std::vector<uint32_t>& a) const {          // the pages of the entries, ascending, each once; page(position, page of the entry before)
    a.clear(); uint32_t h = 0, last = 0xffffffffu; for (uint32_t x : *this) if ((h = page(x, h)) != last) a.push_back(last = h); std::sort(a.begin(), a.end()); a.erase(std::unique(a.begin(), a.end()), a.end()); }
};
inline Answer& own_answer() { static thread_local Answer a; return a; }            // one buffer per thread for work that only looks at the result

struct Boxes { int d = 0; size_t n = 0; std::vector<float> v; const float* row(size_t i) const { return v.data() + i * 2 * d; } };
inline std::vector<uint8_t> whole_dims(const Boxes& X) {           // 1 if every bound of the dimension is a whole number below 2^24 (exact in float)
  std::vector<uint8_t> w(X.d, 1); for (size_t i = 0; i < X.n; i++) { const float* r = X.row(i); for (int j = 0; j < X.d; j++) if (w[j] && !(r[j] == std::floor(r[j]) && r[X.d + j] == std::floor(r[X.d + j]) && std::fabs(r[j]) < 16777216.0f && std::fabs(r[X.d + j]) < 16777216.0f)) w[j] = 0; } return w;
}  // l_1..l_d, h_1..h_d
inline std::vector<uint8_t> point_dims(const Boxes& X) {           // 1 if l = h for every box: the dimension is stored once, whatever the rule for the bits
  std::vector<uint8_t> w(X.d, 1); for (size_t i = 0; i < X.n; i++) { const float* r = X.row(i); for (int j = 0; j < X.d; j++) if (r[j] != r[X.d + j]) w[j] = 0; } return w;
}

enum Pred : uint8_t { INTERSECTS = 0, CONTAINED_BY = 1, CONTAINS = 2, EQUALS = 3, MIXED = 4 };   // MIXED: the predicate of dimension j is has[j] >> 2
// a query gives for every dimension an interval [a, b]; has bit 0: a is given, bit 1: b is given; a missing end is no condition
struct Query { uint8_t pred = 0; std::vector<float> a, b; std::vector<uint8_t> has; };
struct Test { uint16_t dim; uint8_t corner, ge; float t; };       // corner 0: l, 1: h; ge: bound >= t, else bound <= t

inline int make_tests(const Query& q, Test* T) {
  int k = 0, d = (int)q.a.size();
  auto add = [&](int j, int c, int ge, float t) { T[k++] = Test{(uint16_t)j, (uint8_t)c, (uint8_t)ge, t}; };
  for (int j = 0; j < d; j++) {
    bool A = q.has[j] & 1, B = q.has[j] & 2; int P = q.pred == MIXED ? q.has[j] >> 2 : q.pred;
    if (P == INTERSECTS) { if (B) add(j, 0, 0, q.b[j]); if (A) add(j, 1, 1, q.a[j]); }
    else if (P == CONTAINED_BY) { if (A) add(j, 0, 1, q.a[j]); if (B) add(j, 1, 0, q.b[j]); }
    else if (P == CONTAINS) { if (A) add(j, 0, 0, q.a[j]); if (B) add(j, 1, 1, q.b[j]); }
    else { if (A) { add(j, 0, 1, q.a[j]); add(j, 0, 0, q.a[j]); } if (B) { add(j, 1, 1, q.b[j]); add(j, 1, 0, q.b[j]); } }
  }
  return k;
}
inline bool exact_pass(const float* row, int d, const Test* T, int nt) {
  for (int i = 0; i < nt; i++) { float x = row[T[i].corner * d + T[i].dim]; if (T[i].ge ? !(x >= T[i].t) : !(x <= T[i].t)) return false; }
  return true;
}

// ------------------------------------------------------------------ order: top-down partition into full blocks
struct OrderOpt { int leaf = BN, fan = BN, inner = 32; bool corner = false; int sample = 2048; int max_ext = 64; u64 seed = 1; bool cut = false; };       // cut: a split is chosen by the number of parts that a logged query cuts (neither outside nor inside), not by the parts that it meets
// extents of the training queries per dimension, relative to the domain (1 = not constrained); see training_extents
inline std::vector<uint32_t> build_order(const Boxes& X, const std::vector<std::vector<float>>& ext, const std::vector<float>& dom, OrderOpt o) {
  const int d = X.d; size_t n = X.n; std::vector<uint32_t> ord(n); std::iota(ord.begin(), ord.end(), 0u); std::vector<std::pair<float, uint32_t>> kv(n);
  struct Seg { size_t s, e; }; std::vector<Seg> cur{{0, n}}, nxt; const int keys = o.corner ? 2 * d : d; const size_t ne = std::min<size_t>(ext.size(), o.max_ext), stop = (size_t)std::min(o.leaf, o.inner);
  while (!cur.empty()) {
    nxt.assign(cur.size() * 2, Seg{0, 0});
#pragma omp parallel
    { std::vector<uint32_t> smp; std::vector<std::pair<float, int>> sk;
#pragma omp for schedule(dynamic, 1)
    for (long gi = 0; gi < (long)cur.size(); gi++) {
      Seg g = cur[gi]; size_t sz = g.e - g.s; if (sz <= stop) continue; u64 rs = o.seed * 0x9e3779b97f4a7c15ull + g.s * 2654435761ull + sz; auto rnd = [&] { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; };
      size_t m = (sz + o.leaf - 1) / o.leaf, k;                     // blocks; cut at multiples of full subtrees (as in TGS packing)
      if (m <= (size_t)o.fan) k = m / 2; else { size_t p = o.fan; while (p * o.fan < m) p *= o.fan; size_t c = (m + p - 1) / p; k = (c / 2) * p; }
      size_t cut = m > 1 ? g.s + k * o.leaf : g.s + sz / 2; size_t ns = std::min<size_t>(sz, o.sample); smp.resize(ns); sk.resize(ns);
      if (ns == sz) for (size_t i = 0; i < ns; i++) smp[i] = ord[g.s + i]; else for (size_t i = 0; i < ns; i++) smp[i] = ord[g.s + rnd() % sz];
      size_t cs = std::min(ns - 1, std::max<size_t>(1, (size_t)((double)(cut - g.s) / sz * ns))); double best = 1e300; int bk = 0; std::vector<double> meet, inside, wide(d, 0);
      if (o.cut) { meet.assign(ne * d, 1); inside.assign(ne * d, 1); for (int i = 0; i < d; i++) { float a = 1e38f, b = -1e38f; for (size_t x = 0; x < ns; x++) { const float* r = X.row(smp[x]); a = std::min(a, r[i]); b = std::max(b, r[d + i]); } wide[i] = (b - a) / std::max(1e-30f, dom[i]); }
        for (size_t t = 0; t < ne; t++) { std::vector<double> m(d), c(d); for (int i = 0; i < d; i++) { const double x = ext[t][i]; m[i] = x >= 1 ? 1 : std::min(1.0, x + wide[i]); c[i] = x >= 1 ? 1 : std::max(0.0, x - wide[i]); } for (int j = 0; j < d; j++) for (int i = 0; i < d; i++) if (i != j) { meet[t * d + j] *= m[i]; inside[t * d + j] *= c[i]; } } }
      for (int q = 0; q < keys; q++) {
        int j = q % d;
        for (size_t i = 0; i < ns; i++) { const float* r = X.row(smp[i]); sk[i] = {o.corner ? r[q] : 0.5f * r[j] + 0.5f * r[d + j], (int)i}; }
        std::nth_element(sk.begin(), sk.begin() + cs, sk.end());
        float al = 1e38f, ah = -1e38f, bl = 1e38f, bh = -1e38f;
        for (size_t i = 0; i < ns; i++) { const float* r = X.row(smp[sk[i].second]); if (i < cs) { al = std::min(al, r[j]); ah = std::max(ah, r[d + j]); } else { bl = std::min(bl, r[j]); bh = std::max(bh, r[d + j]); } }
        double D = std::max(1e-30f, dom[j]), eL = (ah - al) / D, eR = (bh - bl) / D, E = (std::max(ah, bh) - std::min(al, bl)) / D, t = 0;
        if (o.cut) for (size_t i = 0; i < ne; i++) { const double x = ext[i][j]; if (x >= 1) t += 2 * (meet[i * d + j] - inside[i * d + j]); else t += meet[i * d + j] * (std::min(1.0, x + eL) + std::min(1.0, x + eR)) - inside[i * d + j] * (std::max(0.0, x - eL) + std::max(0.0, x - eR)); }
        else for (size_t i = 0; i < ne; i++) { double x = ext[i][j]; t += (eL + eR + 2 * x) / (E + x + 1e-12); }
        if (!ne) t = (eL + eR) / (E + 1e-12);
        if (t < best * (1 - 1e-12)) { best = t; bk = q; }
      }
      int j = bk % d;
      for (size_t i = g.s; i < g.e; i++) { const float* r = X.row(ord[i]); kv[i] = {o.corner ? r[bk] : 0.5f * r[j] + 0.5f * r[d + j], ord[i]}; }
      std::nth_element(kv.begin() + g.s, kv.begin() + cut, kv.begin() + g.e);
      for (size_t i = g.s; i < g.e; i++) ord[i] = kv[i].second;
      nxt[2 * gi] = {g.s, cut}; nxt[2 * gi + 1] = {cut, g.e};
    } }
    cur.clear(); for (auto& g : nxt) if (g.e - g.s > stop) cur.push_back(g);
  }
  return ord;
}
inline std::vector<float> domain(const Boxes& X) {
  std::vector<float> lo(X.d, 1e38f), hi(X.d, -1e38f), w(X.d);
  for (size_t i = 0; i < X.n; i++) { const float* r = X.row(i); for (int j = 0; j < X.d; j++) { lo[j] = std::min(lo[j], r[j]); hi[j] = std::max(hi[j], r[X.d + j]); } }
  for (int j = 0; j < X.d; j++) w[j] = hi[j] - lo[j];
  return w;
}
inline std::vector<std::vector<float>> training_extents(const Boxes& X, const std::vector<Query>& Q, const std::vector<float>& dom) {
  std::vector<float> lo(X.d, 1e38f), hi(X.d, -1e38f);
  for (size_t i = 0; i < X.n; i++) { const float* r = X.row(i); for (int j = 0; j < X.d; j++) { lo[j] = std::min(lo[j], r[j]); hi[j] = std::max(hi[j], r[X.d + j]); } }
  std::vector<std::vector<float>> E;
  for (auto& q : Q) { std::vector<float> e(X.d); for (int j = 0; j < X.d; j++) { float a = (q.has[j] & 1) ? q.a[j] : lo[j], b = (q.has[j] & 2) ? q.b[j] : hi[j]; e[j] = dom[j] > 0 ? std::min(1.0f, std::max(0.0f, (b - a) / dom[j])) : 1.0f; } E.push_back(e); }
  return E;
}

// Order for codes: the price of a bit also decides which boxes share a block. In a block, side k is cut by a query with probability rate[k] * range of the side (rate: logged queries that limit the
// side, each weighted by the share of boxes that pass its other conditions). By Theorem 2 a side with N cuts costs N at price p if N is below p / ln 2, and p (log2(N ln 2 / p) + 1 / ln 2) with the best number of
// bits; with log2(range / unit + 1) bits the side is exact and never open (unit: 1 for whole numbers, the step of the float otherwise); a second corner that is coded from the first needs bits for the spread of the
// box sizes only. Every part of the boxes is halved by the centers in the dimension for which the sum of these costs over both halves is least.
struct PriceOrder { int leaf = BN, fan = BN, inner = 32, sample = 1024; double most = MOST; u64 seed = 1; };          // most: largest number of bits of a side
inline double priced(double x, double most) {                                    // cost of N = x p with the best number of bits, at most `most`; in units of p
  if (x <= 1.4426950408889634) return x; const double b = std::log2(x * 0.6931471805599453); return b <= most ? 1.4426950408889634 + b : most + x * std::exp2(-most); }
inline std::vector<uint32_t> build_priced_order(const Boxes& X, const std::vector<double>& rate, const std::vector<double>& unit, double price, PriceOrder o) {
  const int d = X.d; const size_t n = X.n; std::vector<uint32_t> ord(n); std::iota(ord.begin(), ord.end(), 0u); std::vector<std::pair<float, uint32_t>> kv(n); struct Seg { size_t s, e; }; std::vector<Seg> cur{{0, n}}, nxt; const size_t stop = (size_t)std::min(o.leaf, o.inner);
  std::vector<int> dims; for (int j = 0; j < d; j++) if (rate[j] > 0 || rate[d + j] > 0) dims.push_back(j); if (dims.empty()) for (int j = 0; j < d; j++) dims.push_back(j); const int A = (int)dims.size();
  auto one = [&](double rt, double w, double u) { const double c = priced(rt * w / price, o.most), e = std::log2(w / u + 1); return e <= o.most ? std::min(c, e) : c; };
  auto side_cost = [&](const float* c, int j) { const double wl = c[1] - c[0], wh = c[3] - c[2], wd = c[5] - c[4], u = unit[j], cl = one(rate[j], wl, u), ch = one(rate[d + j], wh, u); return std::min(cl + ch, std::min(cl + 1 + one(rate[d + j], wd, u), ch + 1 + one(rate[j], wd, u))); };
  while (!cur.empty()) {
    nxt.assign(cur.size() * 2, Seg{0, 0});
#pragma omp parallel
    { std::vector<uint32_t> smp; std::vector<std::pair<float, int>> sk; std::vector<float> v; float c1[6], c2[6];
#pragma omp for schedule(dynamic, 1)
    for (long gi = 0; gi < (long)cur.size(); gi++) {
      Seg g = cur[gi]; size_t sz = g.e - g.s; if (sz <= stop) continue; u64 rs = o.seed * 0x9e3779b97f4a7c15ull + g.s * 2654435761ull + sz; auto rnd = [&] { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; };
      size_t m = (sz + o.leaf - 1) / o.leaf, k; if (m <= (size_t)o.fan) k = m / 2; else { size_t p = o.fan; while (p * o.fan < m) p *= o.fan; size_t c = (m + p - 1) / p; k = (c / 2) * p; }       // cut at multiples of full subtrees, as in build_order
      size_t cut = m > 1 ? g.s + k * o.leaf : g.s + sz / 2; size_t ns = std::min<size_t>(sz, o.sample); smp.resize(ns); sk.resize(ns); if (ns == sz) for (size_t i = 0; i < ns; i++) smp[i] = ord[g.s + i]; else for (size_t i = 0; i < ns; i++) smp[i] = ord[g.s + rnd() % sz];
      v.resize(ns * 3 * A); for (int a = 0; a < A; a++) for (size_t i = 0; i < ns; i++) { const float* r = X.row(smp[i]); float* y = &v[(a * ns + i) * 3]; y[0] = r[dims[a]]; y[1] = r[d + dims[a]]; y[2] = y[1] - y[0]; }
      size_t cs = std::min(ns - 1, std::max<size_t>(1, (size_t)((double)(cut - g.s) / sz * ns))); double best = 1e300; int bj = dims[0]; const double fl = (double)cs / ns;
      for (int q = 0; q < A; q++) { for (size_t i = 0; i < ns; i++) { const float* y = &v[(q * ns + i) * 3]; sk[i] = {0.5f * y[0] + 0.5f * y[1], (int)i}; } std::nth_element(sk.begin(), sk.begin() + cs, sk.end()); double t = 0;
        for (int a = 0; a < A; a++) { const float* y = &v[a * ns * 3]; for (int h = 0; h < 3; h++) c1[2 * h] = c2[2 * h] = 1e38f, c1[2 * h + 1] = c2[2 * h + 1] = -1e38f;
          for (size_t i = 0; i < ns; i++) { const float* z = y + 3 * sk[i].second; float* c = i < cs ? c1 : c2; for (int h = 0; h < 3; h++) { c[2 * h] = std::min(c[2 * h], z[h]); c[2 * h + 1] = std::max(c[2 * h + 1], z[h]); } } t += fl * side_cost(c1, dims[a]) + (1 - fl) * side_cost(c2, dims[a]); }
        if (t < best - 1e-12) { best = t; bj = dims[q]; } }
      for (size_t i = g.s; i < g.e; i++) { const float* r = X.row(ord[i]); kv[i] = {0.5f * r[bj] + 0.5f * r[d + bj], ord[i]}; }
      std::nth_element(kv.begin() + g.s, kv.begin() + cut, kv.begin() + g.e); for (size_t i = g.s; i < g.e; i++) ord[i] = kv[i].second; nxt[2 * gi] = {g.s, cut}; nxt[2 * gi + 1] = {cut, g.e};
    } }
    cur.clear(); for (auto& g : nxt) if (g.e - g.s > stop) cur.push_back(g);
  }
  return ord;
}

// ------------------------------------------------------------------ counters and page access
struct Stats { u64 nodes = 0, blocks = 0, planes = 0, open = 0, wrong_open = 0, sure = 0, full = 0, pages = 0, joined = 0, lines = 0; void add(const Stats& o) { joined += o.joined; nodes += o.nodes; blocks += o.blocks; planes += o.planes; open += o.open; wrong_open += o.wrong_open; sure += o.sure; full += o.full; pages += o.pages; lines += o.lines; } };
// Number of read requests for ascending page numbers: pages up to `gap` pages apart are read with one request, the pages between them included; at most 256 pages (1 MB) per request.
constexpr uint32_t GAP = 32, LONGEST = 256;       // 32 pages = 128 KB
inline double requests(const std::vector<uint32_t>& x, uint32_t gap) { size_t c = 0; uint32_t a = 0, z = 0; for (uint32_t p : x) { if (!c || p > z + 1 + gap || p - a >= LONGEST) { c++; a = p; } z = p; } return (double)c; }
struct PageSource {                              // exact boxes in pages of 4,096 bytes; the disk version is in the command line tool
  virtual ~PageSource() {}
  virtual void read(const uint32_t* pages, size_t n, char* buf) = 0;
};

// corner box of a block: 4d floats Lmin, Lmax, Hmin, Hmax (range of the lower corners, range of the upper corners)
struct CornerBox { static void init(float* b, int d) { for (int j = 0; j < d; j++) { b[j] = 1e38f; b[d + j] = -1e38f; b[2 * d + j] = 1e38f; b[3 * d + j] = -1e38f; } }
  static void add_row(float* b, const float* r, int d) { for (int j = 0; j < d; j++) { b[j] = std::min(b[j], r[j]); b[d + j] = std::max(b[d + j], r[j]); b[2 * d + j] = std::min(b[2 * d + j], r[d + j]); b[3 * d + j] = std::max(b[3 * d + j], r[d + j]); } }
  static void add_box(float* b, const float* c, int d) { for (int j = 0; j < d; j++) { b[j] = std::min(b[j], c[j]); b[d + j] = std::max(b[d + j], c[d + j]); b[2 * d + j] = std::min(b[2 * d + j], c[2 * d + j]); b[3 * d + j] = std::max(b[3 * d + j], c[3 * d + j]); } } };
// Tests against a corner box: returns -1 if no box below can qualify, else the number of tests that remain undecided (copied to
// out, most selective first). mbr = true uses only Lmin and Hmax, the information of an R-tree entry.
inline int classify(const float* b, int d, const Test* T, int nt, Test* out, bool mbr) {
  float key[MAXT]; int k = 0;
  for (int i = 0; i < nt; i++) {
    const Test& t = T[i]; int j = t.dim; float lo, hi;
    if (mbr) { lo = b[j]; hi = b[3 * d + j]; } else if (t.corner == 0) { lo = b[j]; hi = b[d + j]; } else { lo = b[2 * d + j]; hi = b[3 * d + j]; }
    if (t.ge) { if (hi < t.t) return -1; if (lo >= t.t) continue; } else { if (lo > t.t) return -1; if (hi <= t.t) continue; }
    float w = hi - lo, f = w > 0 ? (t.ge ? (hi - t.t) / w : (t.t - lo) / w) : 0.5f; int p = k++;
    while (p > 0 && key[p - 1] > f) { key[p] = key[p - 1]; out[p] = out[p - 1]; p--; }
    key[p] = f; out[p] = t;
  }
  return k;
}

// ------------------------------------------------------------------ coded blocks
struct Hdr { float a, s; int32_t off0; uint16_t code, at; };      // frame origin and scale (GRID bits), offset of the second corner,
constexpr int ATM = 0x3fff, X1 = 0x8000, X2 = 0x4000;   // at: plane number; X1: codes of the base corner are exact; X2: codes of the second corner are exact
inline uint16_t pack(int b, int c, int sh, int base) { return (uint16_t)(b | (c << 5) | (sh << 10) | (base << 15)); }   // bits b, c, shift, base corner; first plane
inline int hb(const Hdr& h) { return h.code & 31; } inline int hc(const Hdr& h) { return (h.code >> 5) & 31; }
inline int hs(const Hdr& h) { return (h.code >> 10) & 31; } inline int hbase(const Hdr& h) { return h.code >> 15; }
inline int64_t Qmap(float x, float a, float s) { double y = std::floor(((double)x - (double)a) * (double)s); return y > 1e12 ? (int64_t)1e12 : y < -1e12 ? -(int64_t)1e12 : (int64_t)y; }
// Whole-number dimensions: the grid is aligned to the numbers. star = bits that give every number of the frame its own cell; with that
// many bits the code is exact and no test stays open. star = 0: not a whole-number dimension, or the frame is too wide.
inline int star_bits(float lo, float hi, bool whole) { if (!whole || !(hi > lo)) return 0; double w = (double)hi - lo; if (w >= (1 << GRID)) return 0; return 64 - __builtin_clzll((u64)w); }
inline float scale_for(float lo, float hi, bool whole = false) {
  int st = star_bits(lo, hi, whole); if (st) return (float)((u64)1 << (GRID - st));
  if (!(hi > lo)) return 0.0f; double w = (double)hi - (double)lo; float s = (float)(((1 << GRID) - 0.01) / w); if (!std::isfinite(s)) s = std::numeric_limits<float>::max() / 4;
  while (Qmap(hi, lo, s) >= (1 << GRID)) s = std::nextafter(s, 0.0f);
  return s;
}
// lt: value < C1, gt: value > C2 for nb-bit values in planes, least significant plane first
inline void compare(const Plane* p, int nb, int64_t C1, int64_t C2, Plane& lt, Plane& gt) {
  const int64_t M = (int64_t)1 << nb; const V none{}, all = ~none; bool l1 = C1 <= 0, l2 = C1 >= M, g1 = C2 < 0, g2 = C2 >= M - 1; V L{}, G{};
  if (!(l1 | l2)) for (int j = 0; j < nb; j++) L = C1 >> j & 1 ? L | ~p[j].v() : L & ~p[j].v();
  if (!(g1 | g2)) for (int j = 0; j < nb; j++) G = C2 >> j & 1 ? G & p[j].v() : G | p[j].v();
  lt.v() = l1 ? none : l2 ? all : L; gt.v() = g1 ? all : g2 ? none : G;
}
// sum = base + (delta << sh); returns the number of planes
inline int add_planes(const Plane* base, int b, const Plane* dl, int c, int sh, Plane* out) {
  int nb = std::max(b, c ? sh + c : 0) + 1; V cy{}; const V none{}; int j = 0;
  if (c) { for (; j < sh && j < b; j++) out[j].v() = base[j].v(); for (; j < sh; j++) out[j].v() = none; }                      // below the shift nothing is added
  for (; j < nb; j++) { V x = j < b ? base[j].v() : none, y = c && j < sh + c ? dl[j - sh].v() : none, t = x ^ y; out[j].v() = t ^ cy; cy = (x & y) | (cy & t); }
  return nb;
}

struct Choice { uint8_t base, b, c, sh, srt = 0; };       // base corner with b bits, second corner with c bits: difference without its last sh bits, or on its own if sh = APART; srt: the block is sorted by the base corner
constexpr int APART = 31, NOSORT = 255;
// A side that rises inside the block: up to 2^(LB-4) cells need one plane of 16-bit cell starts; more cells are kept as in Elias-Fano coding, the
// leading LB bits as a bitmap of 2 x BN bits (item i sets bit i + leading part), the others in planes.
constexpr int log2i(int x) { return x <= 1 ? 0 : 1 + log2i(x / 2); }
constexpr int LB = log2i(BN);
inline int sorted_planes(int b) { return b == 0 ? 0 : b <= LB - 4 ? 1 : b <= LB ? 2 : 2 + b - LB; }
struct SortedSide {                                // read access to such a side
  const Plane* P; int b, h, l, m;                  // h leading bits, l bits in planes, m items
  SortedSide(const Plane* p, int b_, int m_) : P(p), b(b_), h(b_ <= LB - 4 ? b_ : std::min(b_, LB)), l(b_ - h), m(m_) {}
  int before(int c) const {                        // number of items whose leading part is below c (0 <= c <= 2^h)
    if (c <= 0) return 0; if (c >= 1 << h) return m; if (b <= LB - 4) return ((const uint16_t*)P)[c];
    const u64* w = P[0].w; int k = c - 1, i = 0; while (true) { int z = 64 - __builtin_popcountll(w[i]); if (k < z) break; k -= z; i++; }
    u64 x = ~w[i]; while (k--) x &= x - 1; return i * 64 + __builtin_ctzll(x) - (c - 1);
  }
  static void ones(Plane& p, int a, int e) { for (int w = a >> 6; w < WD && w * 64 < e; w++) { int lo = std::max(a - w * 64, 0), hi = std::min(e - w * 64, 64); u64 x = hi == 64 ? ~(u64)0 : ((u64)1 << hi) - 1; p.w[w] |= x & (~(u64)0 << lo); } }
  void compare_with(int64_t k, Plane& lt, Plane& gt) const {      // code < k, code > k
    lt = Plane{}; gt = Plane{}; if (k < 0) { ones(gt, 0, m); return; } if (k >= (int64_t)1 << b) { ones(lt, 0, m); return; }
    int c = (int)(k >> l), s = before(c), e = before(c + 1); if (l && e > s) { Plane a, z, in{}; ones(in, s, e); int64_t r = k & (((int64_t)1 << l) - 1); compare(P + 2, l, r, r, a, z); lt.v() = a.v() & in.v(); gt.v() = z.v() & in.v(); }
    ones(lt, 0, s); ones(gt, e, m);
  }
  void decode(Plane* out) const {                  // the b planes of the codes
    Plane tog[LB + 1]; for (int j = 0; j <= h; j++) tog[j] = Plane{}; for (int j = 0; j < l; j++) out[j] = P[2 + j]; const int N = 1 << h;
    auto put = [&](int c, int s) { if (s < BN) tog[__builtin_ctz(c)].w[s >> 6] ^= (u64)1 << (s & 63); };
    if (b <= LB - 4) for (int c = 1; c < N; c++) put(c, ((const uint16_t*)P)[c]);
    else { const u64* w = P[0].w; int c = 1; for (int i = 0; i < 2 * WD && c < N; i++) { u64 x = ~w[i]; while (x && c < N) { put(c, i * 64 + __builtin_ctzll(x) - (c - 1)); x &= x - 1; c++; } } }
    Plane acc{}; for (int j = h - 1; j >= 0; j--) { acc.v() ^= tog[j].v(); u64 carry = 0; Plane& o = out[l + j]; for (int i = 0; i < WD; i++) { u64 x = acc.w[i]; x ^= x << 1; x ^= x << 2; x ^= x << 4; x ^= x << 8; x ^= x << 16; x ^= x << 32; x ^= carry; o.w[i] = x; carry = (u64)((int64_t)x >> 63); } }
  }
  static void write(Plane* P, int b, const int64_t* k, int m) {
    if (!b) return; if (b <= LB - 4) { uint16_t* c = (uint16_t*)P; int N = 1 << b, i = 0; for (int q = 0; q < N; q++) { while (i < m && k[i] < q) i++; c[q] = (uint16_t)i; } return; }
    int h = std::min(b, LB), l = b - h; for (int i = 0; i < m; i++) { int p = i + (int)(k[i] >> l); P[0].w[p >> 6] |= (u64)1 << (p & 63); for (int j = 0; j < l; j++) P[2 + j].w[i >> 6] |= (u64)(k[i] >> j & 1) << (i & 63); }
  }
};



struct Level {
  size_t items = 0, blocks = 0; int P = 0; bool sep = false;       // P pairs (first, second) per item; sep: both corners coded separately
  std::vector<uint8_t> same;                                       // per pair: 1 if the second value always equals the first (stored once)
  std::vector<uint8_t> srt; const uint8_t* whole = nullptr;        // srt: dimension by which the block is sorted, or NOSORT
  size_t count(size_t v) const { return std::min(items, (v + 1) * BN) - v * BN; }
  int stored() const { int k = 2 * P; for (uint8_t x : same) k -= x; return k; }
  int H() const { return sep ? 2 * P : P; }
  std::vector<Hdr> h; std::vector<uint32_t> off; AlignedVec<Plane> pl; std::vector<float> box;
  size_t bytes() const { return (sep ? blocks * stored() * 9 : h.size() * sizeof(Hdr)) + off.size() * 4 + pl.n * sizeof(Plane) + box.size() * 4 + (srt.empty() ? 0 : blocks); }
};
// one test on one coded block: masks of "true" and "false"
inline void eval_test(const Level& L, size_t blk, int pair, int which, bool ge, float t, Plane& T, Plane& F, Stats& s) {
  if (L.sep && which && L.same[pair]) which = 0;
  const Plane* P0 = L.pl.p + L.off[blk]; Plane lt, gt; const Hdr& h = L.h[blk * L.H() + pair + (L.sep ? which * L.P : 0)]; int b = hb(h), c = hc(h), sh = hs(h); const Plane* P = P0 + (h.at & ATM);
  const bool der = !L.sep && which != hbase(h), exact = h.at & (der ? X2 : X1), srt = !L.srt.empty() && L.srt[blk] == pair; const int pb = srt ? sorted_planes(b) : b; float fa = h.a, fs = h.s; s.planes += der ? (sh == APART ? c : pb + c) : pb;
  if (der && sh == APART) { const float* f = L.box.data() + blk * 4 * L.P + (which ? 2 * L.P : 0) + pair; fa = f[0]; fs = scale_for(f[0], f[L.P], L.whole[pair]); }      // second corner on its own, in the frame that the directory keeps anyway
  const int bt = der && sh == APART ? c : b; int64_t q = Qmap(t, fa, fs), k = q >> (GRID - bt), lo = 0, hi = 0; Plane dec[GRID];
  if (der && sh == APART) compare(P + pb, c, k, k, lt, gt);
  else if (!der) { if (srt) SortedSide(P, b, (int)L.count(blk)).compare_with(k, lt, gt); else compare(P, b, k, k, lt, gt); }
  else { const Plane* B0 = P; if (srt) { SortedSide(P, b, (int)L.count(blk)).decode(dec); B0 = dec; } lo = h.off0; hi = lo + ((int64_t)1 << sh) - 1; if (c) { Plane sum[2 * GRID + 4]; int nb = add_planes(B0, b, P + pb, c, sh, sum); compare(sum, nb, k - hi, k - lo, lt, gt); } else compare(B0, b, k - hi, k - lo, lt, gt); }
  if (exact) {                                   // equal codes are equal numbers: x <= t iff code <= k; x >= t iff code >= k, or code > k if t lies between two numbers
    bool on = ((k << (GRID - bt)) == q) && ((double)q == ((double)t - (double)fa) * (double)fs);
    if (!ge) { T.v() = ~gt.v(); F = gt; } else if (on) { T.v() = ~lt.v(); F = lt; } else { T = gt; F.v() = ~gt.v(); }
    return;
  }
  T = ge ? gt : lt; F = ge ? lt : gt;
}

// ------------------------------------------------------------------ how many bits: weights and prices
// Weight of a bound = expected number of queries (per training query) whose end point falls into the frame of the bound in this
// block, times the share of the boxes of the block that pass the other tests of the query (uniform inside the frames). Training end points are smeared by +-sm of the domain; eps mixes in the mean
// density of the dimension, so that blocks without training queries keep some bits.
struct Weights { std::vector<float> n1, n2; std::vector<float> w1, w2; std::vector<double> g1, g2, m1, m2; };   // blocks x P: crossings of the first and of the second value of each pair
inline bool& alone_rule() { static bool x = true; return x; }
struct AllocOpt { double sm = 0.02, eps = 0.2, prior = 0.02; bool agnostic = false; int back = 0; bool alone = alone_rule(); };   // prior: share of queries that cut a bound of the block at random, for bounds that the training queries never ask
// alone: a limit is weighed by the boxes that pass the tests on the OTHER dimensions; a box near one end of an interval nearly always passes the other end of the same interval (find of the proof checker, 2026-12-24)
// integral over u from -inf to t of the share of a uniform value in [lo, hi] that lies below u
inline double below(double t, double lo, double hi) { double w = hi - lo; return t <= lo ? 0 : t >= hi ? t - hi + w / 2 : (t - lo) * (t - lo) / (2 * w); }
struct PairMap { bool child = false, dual = false; };   // items are objects (l, h) | child blocks with (Lmin, Hmax) | with (Lmin, Hmin), (Lmax, Hmax)
inline void pair_of(const Test& t, int d, PairMap m, int& pair, int& which) {
  if (!m.child) { pair = t.dim; which = t.corner; return; }
  if (!m.dual) { pair = t.dim; which = t.ge ? 1 : 0; return; }                     // >= t: some value reaches t only if Hmax does; <= t: Lmin
  pair = t.dim + (t.ge ? d : 0); which = t.corner;                                 // <= uses the minima (Lmin, Hmin), >= the maxima
}

// ------------------------------------------------------------------ exact boxes in pages, packed without loss
// A page of 4,096 bytes holds as many boxes as fit. Every column (lower corners, then upper corners) is kept in the page as one value, or as offsets to the smallest value,
// or as numbers of a dictionary; an upper corner may instead be kept as its difference to the lower one. Floats are taken by their bit pattern in number order.
struct PackedPages {
  int d = 0; std::vector<uint8_t> whole; std::vector<uint32_t> start; AlignedVec<char> data;      // start: first box of every page, then n
  static constexpr int PB = 4096; size_t pages() const { return start.empty() ? 0 : start.size() - 1; }
  static int len(u64 x) { return x ? 64 - __builtin_clzll(x) : 0; }
  static int64_t image(float x, bool w) { if (w) return (int64_t)x; int32_t q; std::memcpy(&q, &x, 4); return q < 0 ? (int64_t)INT32_MIN - q : q; }
  static float back(int64_t k, bool w) { if (w) return (float)k; int32_t q = k < 0 ? (int32_t)((int64_t)INT32_MIN - k) : (int32_t)k; float x; std::memcpy(&x, &q, 4); return x; }
  struct Col { uint8_t mode = 0, w = 0; int32_t base = 0; std::vector<int32_t> dict; size_t bytes = 0; };                    // mode 0 one value, 1 offsets, 2 dictionary; + 4: difference to the lower corner
  static Col choose(std::vector<int64_t> z, size_t r) {      // z is sorted here; bytes = SIZE_MAX if a value does not fit into 32 bits
    Col c; std::sort(z.begin(), z.end()); if (z.front() < INT32_MIN || z.back() > INT32_MAX) { c.bytes = SIZE_MAX / 4; return c; } c.base = (int32_t)z.front(); if (z.front() == z.back()) { c.bytes = 6; return c; }
    int f = len((u64)(z.back() - z.front())); size_t bf = 6 + (r * f + 7) / 8, u = 1; for (size_t i = 1; i < z.size(); i++) u += z[i] != z[i - 1]; int g = len(u - 1); size_t bg = 4 + 4 * u + (r * g + 7) / 8;
    if (bf <= bg || u > 65535) { c.mode = 1; c.w = (uint8_t)f; c.bytes = bf; } else { c.mode = 2; c.w = (uint8_t)g; c.bytes = bg; for (size_t i = 0; i < z.size(); i++) if (!i || z[i] != z[i - 1]) c.dict.push_back((int32_t)z[i]); } return c;
  }
  // columns of boxes a .. a + r - 1; returns the bytes of the page
  size_t plan(const float* rows, size_t a, size_t r, std::vector<Col>& C, std::vector<std::vector<int64_t>>& K) const {
    size_t b = 2; C.resize(2 * d); K.resize(2 * d); std::vector<int64_t> l(r), h(r), D(r); for (int p = 0; p < d; p++) { for (size_t i = 0; i < r; i++) { const float* x = rows + (a + i) * 2 * d; l[i] = image(x[p], whole[p]); h[i] = image(x[d + p], whole[p]); D[i] = h[i] - l[i]; }
      C[p] = choose(l, r); K[p] = l; Col u = choose(h, r), v = choose(D, r); if (v.bytes < u.bytes) { v.mode |= 4; C[d + p] = v; K[d + p] = D; } else { C[d + p] = u; K[d + p] = h; } b += C[p].bytes + C[d + p].bytes; if (b > (size_t)PB * 4) return b; }
    return b;
  }
  static void put(char* to, size_t bit, u64 x, int w) { for (int k = 0; k < w; k++) if (x >> k & 1) to[(bit + k) >> 3] |= (char)(1 << ((bit + k) & 7)); }
  void write(char* page, size_t r, const std::vector<Col>& C, const std::vector<std::vector<int64_t>>& K) const {
    std::memset(page, 0, PB); uint16_t n16 = (uint16_t)r; std::memcpy(page, &n16, 2); size_t o = 2; for (int q = 0; q < 2 * d; q++) { const Col& c = C[q]; page[o] = (char)c.mode; page[o + 1] = (char)c.w; int m = c.mode & 3;
      if (m < 2) { std::memcpy(page + o + 2, &c.base, 4); o += 6; if (m) { for (size_t i = 0; i < r; i++) put(page + o, i * c.w, (u64)(K[q][i] - c.base), c.w); o += (r * c.w + 7) / 8; } }
      else { uint16_t u = (uint16_t)c.dict.size(); std::memcpy(page + o + 2, &u, 2); std::memcpy(page + o + 4, c.dict.data(), 4 * u); o += 4 + 4 * u; for (size_t i = 0; i < r; i++) put(page + o, i * c.w, (u64)(std::lower_bound(c.dict.begin(), c.dict.end(), (int32_t)K[q][i]) - c.dict.begin()), c.w); o += (r * c.w + 7) / 8; } }
  }
  // limit of a test in the order of image(): x >= t iff image(x) >= limit, x <= t iff image(x) <= limit
  static int64_t limit(const Test& T, bool w) { if (!w) return image(T.t, false); const double t = std::min(1e12, std::max(-1e12, (double)T.t)); return (int64_t)(T.ge ? std::ceil(t) : std::floor(t)); }
  // values a .. a + r - 1 of w bits each; may read 7 bytes behind the last one
  static void unpack(const char* bits, int w, int a, int r, uint32_t* u) { const u64 m = ((u64)1 << w) - 1; for (int i = 0; i < r; i++) { const size_t b = (size_t)(a + i) * w; u64 v; std::memcpy(&v, bits + (b >> 3), 8); u[i] = (uint32_t)(v >> (b & 7) & m); } }
  // the codes that pass a test are from .. to - 1
  struct Cut { uint32_t from = 0, to = 0xffffffffu; bool none() const { return from >= to; } };
  static Cut cut_offsets(int64_t base, int w, int64_t lim, bool ge) { const int64_t n = (int64_t)1 << w, x = lim - base; Cut c; c.to = (uint32_t)std::min<int64_t>(n, 0xffffffffll); if (ge) c.from = (uint32_t)std::min<int64_t>(std::max<int64_t>(x, 0), c.to); else c.to = (uint32_t)std::max<int64_t>(0, std::min<int64_t>(x + 1, c.to)); return c; }
  static void keep_codes(const uint32_t* u, int r, Cut c, uint8_t* keep) { const uint32_t f = c.from, n = c.to - c.from; for (int i = 0; i < r; i++) keep[i] &= (uint8_t)(u[i] - f < n); }
  static bool any(const uint8_t* k, int r) { u64 x = 0; int i = 0; for (; i + 8 <= r; i += 8) { u64 v; std::memcpy(&v, k + i, 8); x |= v; } for (; i < r; i++) x |= k[i]; return x != 0; }
  struct Reader { const char* pg = nullptr; int d = 0, r = 0; const uint8_t* whole = nullptr; struct C { uint8_t mode, w; int32_t base; const char* dict, *bits; }; std::vector<C> c;
    void open(const char* page, int d_, const uint8_t* wh) { pg = page; d = d_; whole = wh; uint16_t n16; std::memcpy(&n16, page, 2); r = n16; c.resize(2 * d); size_t o = 2; for (auto& x : c) { x.mode = (uint8_t)page[o]; x.w = (uint8_t)page[o + 1]; int m = x.mode & 3; if (m < 2) { std::memcpy(&x.base, page + o + 2, 4); o += 6; x.bits = page + o; if (m) o += ((size_t)r * x.w + 7) / 8; } else { uint16_t u; std::memcpy(&u, page + o + 2, 2); x.dict = page + o + 4; o += 4 + 4 * (size_t)u; x.bits = page + o; o += ((size_t)r * x.w + 7) / 8; } } }
    int64_t raw(const C& x, int i) const { int m = x.mode & 3; if (!m) return x.base; size_t b = (size_t)i * x.w; u64 v; const char* at = x.bits + (b >> 3); size_t room = (size_t)(pg + PB - at); if (room >= 8) std::memcpy(&v, at, 8); else { v = 0; std::memcpy(&v, at, room); } v = v >> (b & 7) & (((u64)1 << x.w) - 1); if (m == 1) return x.base + (int64_t)v; int32_t q; std::memcpy(&q, x.dict + 4 * v, 4); return q; }
    float value(int i, int corner, int dim) const { const C& x = c[corner * d + dim]; int64_t k = raw(x, i); if (x.mode & 4) k += raw(c[dim], i); return back(k, whole[dim]); }
    int dict_size(const C& x) const { uint16_t u; std::memcpy(&u, x.dict - 2, 2); return u; }
    void raw_all(const C& x, uint32_t* u, int64_t* z) const { const int m = x.mode & 3; if (!m) { for (int i = 0; i < r; i++) z[i] = x.base; return; } unpack(x.bits, x.w, 0, r, u); if (m == 1) for (int i = 0; i < r; i++) z[i] = (int64_t)x.base + u[i]; else for (int i = 0; i < r; i++) { int32_t q; std::memcpy(&q, x.dict + 4 * (size_t)u[i], 4); z[i] = q; } }
    // keep[i] stays 1 only if box i passes the test; all boxes of the page at once
    void filter(const Test& T, uint8_t* keep, std::vector<uint32_t>& u, std::vector<int64_t>& z) const { const C& x = c[T.corner * d + T.dim]; const int64_t lim = limit(T, whole[T.dim]); const int m = x.mode & 3; u.resize(r); 
      if (x.mode & 4) { z.resize(2 * r); raw_all(x, u.data(), z.data()); raw_all(c[T.dim], u.data(), z.data() + r); const int64_t *a = z.data(), *b = a + r; if (T.ge) for (int i = 0; i < r; i++) keep[i] &= (uint8_t)(a[i] + b[i] >= lim); else for (int i = 0; i < r; i++) keep[i] &= (uint8_t)(a[i] + b[i] <= lim); return; }
      if (!m) { if (T.ge ? (int64_t)x.base < lim : (int64_t)x.base > lim) std::memset(keep, 0, r); return; } Cut k; if (m == 1) k = cut_offsets(x.base, x.w, lim, T.ge); else { int lo = 0, hi = dict_size(x); while (lo < hi) { const int q = (lo + hi) / 2; int32_t v; std::memcpy(&v, x.dict + 4 * (size_t)q, 4); if (T.ge ? (int64_t)v < lim : (int64_t)v <= lim) lo = q + 1; else hi = q; } if (T.ge) k.from = (uint32_t)lo; else k.to = (uint32_t)lo; }
      if (k.none()) { std::memset(keep, 0, r); return; } unpack(x.bits, x.w, 0, r, u.data()); keep_codes(u.data(), r, k, keep); }
    bool pass(int i, const Test* T, int nt) const { for (int t = 0; t < nt; t++) { float x = value(i, T[t].corner, T[t].dim); if (T[t].ge ? !(x >= T[t].t) : !(x <= T[t].t)) return false; } return true; } };
  // rows in their order; fixed > 0: every group of `fixed` boxes starts a page (leaves of a tree), otherwise pages are filled one after the other
  void build(const float* rows, size_t n, int d_, const std::vector<uint8_t>& wh, size_t fixed = 0) {
    d = d_; whole = wh; const size_t part = fixed ? fixed : 32768, P = (n + part - 1) / part; std::vector<std::vector<uint32_t>> st(P); std::vector<std::vector<char>> pg(P);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t q = 0; q < P; q++) { size_t a = q * part, e = std::min(n, a + part), guess = fixed ? fixed : 4096 / (8 * d) * 2; std::vector<Col> C; std::vector<std::vector<int64_t>> K;
      while (a < e) { size_t lo = 0, hi = e - a + 1, r = std::max<size_t>(1, std::min(guess, e - a)), up = 0; while (hi - lo > 1) { if (plan(rows, a, r, C, K) <= PB) { lo = r; if (hi == e - a + 1 && r < e - a) { up++; r = std::min(e - a, r + std::max<size_t>(1, r >> 3) * (up > 2 ? 4 : 1)); if (r >= hi) r = (lo + hi) / 2; } else r = (lo + hi) / 2; } else { hi = r; r = (lo + hi) / 2; } if (r <= lo) r = lo + 1; if (hi - lo <= std::max<size_t>(1, lo >> 7)) break; }
        if (!lo) throw std::runtime_error("one box does not fit into a page"); plan(rows, a, lo, C, K); size_t at = pg[q].size(); pg[q].resize(at + PB); write(&pg[q][at], lo, C, K); st[q].push_back((uint32_t)a); a += lo; guess = lo; } }
    size_t k = 0; for (auto& x : st) k += x.size(); start.clear(); data.alloc(k * PB); size_t o = 0; for (size_t q = 0; q < P; q++) { start.insert(start.end(), st[q].begin(), st[q].end()); std::memcpy(data.p + o, pg[q].data(), pg[q].size()); o += pg[q].size(); } start.push_back((uint32_t)n);
  }
  uint32_t page_of(uint32_t pos, uint32_t hint) const { if (hint < pages() && start[hint] <= pos) { if (pos < start[hint + 1]) return hint; uint32_t k = hint + 1; for (int i = 0; i < 4 && k < pages(); i++, k++) if (pos < start[k + 1]) return k; } return (uint32_t)(std::upper_bound(start.begin(), start.end() - 1, pos) - start.begin() - 1); }
};

// ------------------------------------------------------------------ exact values by column
// Every side of the boxes has its own pages (idea of column stores; Yang et al. 2020 for blocks that follow a query log). Runs of 512 values are packed like a column above (one value, offsets, dictionary) and lie
// one after the other; a run may cross the end of a page. In memory, 8 bytes per run and side: where the run begins, its form and width, the size of its dictionary; the smallest value is known from the directory
// of the blocks. A point dimension is stored once.
struct ColumnPages {
  static constexpr int W = 512; int d = 0; size_t n = 0, runs = 0, pages = 0; std::vector<u64> at; std::vector<uint8_t> mode, width, same, whole; std::vector<uint16_t> used; std::vector<int32_t> base; AlignedVec<char> data;
  bool twin(int c) const { return c >= d && same[c - d]; }                            // the upper side of a point dimension
  PackedPages::Col column(const float* rows, size_t k, std::vector<int64_t>& z) const { const int c = (int)(k / runs); const size_t a = k % runs * W, m = std::min(n - a, (size_t)W); z.resize(m); for (size_t i = 0; i < m; i++) z[i] = PackedPages::image(rows[(a + i) * 2 * d + c], whole[c % d]); PackedPages::Col C = PackedPages::choose(z, m); if (C.bytes > 65536) throw std::runtime_error("a value does not fit into 32 bits"); return C; }
  void build(const float* rows, size_t n_, int d_, const std::vector<uint8_t>& whole_, const std::vector<uint8_t>& same_, bool store = false) {
    d = d_; n = n_; same = same_; whole = whole_; runs = (n + W - 1) / W; const size_t K = 2 * d * runs; at.assign(K, 0); mode.assign(K, 0); width.assign(K, 0); used.assign(K, 0); base.assign(K, 0); std::vector<uint32_t> len(K, 0);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t k = 0; k < K; k++) if (!twin((int)(k / runs))) { static thread_local std::vector<int64_t> z; const PackedPages::Col C = column(rows, k, z); mode[k] = C.mode; width[k] = C.w; used[k] = (uint16_t)C.dict.size(); base[k] = C.base; len[k] = C.mode ? (uint32_t)(4 * C.dict.size() + (z.size() * C.w + 7) / 8) : 0; }
    u64 o = 0; for (int c = 0; c < 2 * d; c++) if (!twin(c)) { o = (o + 4095) / 4096 * 4096; for (size_t r = 0; r < runs; r++) { at[c * runs + r] = o; o += len[c * runs + r]; } } pages = (size_t)((o + 4095) / 4096); if (!store) return;
    data.alloc(std::max<size_t>(1, pages) * 4096);
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t k = 0; k < K; k++) if (!twin((int)(k / runs)) && mode[k]) { static thread_local std::vector<int64_t> z; const PackedPages::Col C = column(rows, k, z); char* p = data.p + at[k]; if (C.mode == 2) { std::memcpy(p, C.dict.data(), 4 * C.dict.size()); p += 4 * C.dict.size(); }
        std::vector<char> t((z.size() * C.w + 7) / 8 + 8, 0); for (size_t i = 0; i < z.size(); i++) PackedPages::put(t.data(), i * C.w, C.mode == 1 ? (u64)(z[i] - C.base) : (u64)(std::lower_bound(C.dict.begin(), C.dict.end(), (int32_t)z[i]) - C.dict.begin()), C.w); std::memcpy(p, t.data(), (z.size() * C.w + 7) / 8); }
  }
  size_t bytes() const { return pages * 4096; }                                       // on disk
  size_t map_bytes() const { size_t k = 0; for (int c = 0; c < 2 * d; c++) k += !twin(c); return k * runs * 8; }                       // in memory
  size_t run_of(int c, size_t pos) const { return (size_t)(twin(c) ? c - d : c) * runs + pos / W; }
  // the pages that hold value i of a run, and its dictionary if there is one
  void touch(int c, size_t pos, std::vector<uint32_t>& out) const {
    const size_t k = run_of(c, pos); if (!mode[k]) return; auto add = [&](u64 x) { const uint32_t p = (uint32_t)(x >> 12); if (out.empty() || out.back() != p) out.push_back(p); }; const u64 a = at[k], bits = a + 4 * (u64)used[k], b = (u64)(pos % W) * width[k];
    if (mode[k] == 2) for (u64 x = a >> 12; x <= (bits - 1) >> 12; x++) add(x << 12); add(bits + b / 8); add(bits + (b + width[k] - 1) / 8);
  }
  static u64 bytes_at(const char* const* pg, u64 a, int k) { u64 v = 0; const size_t o = a & 4095; if (o + k <= 4096) { std::memcpy(&v, pg[a >> 12] + o, k); return v; } const int l = (int)(4096 - o); std::memcpy(&v, pg[a >> 12] + o, l); std::memcpy((char*)&v + l, pg[(a >> 12) + 1], k - l); return v; }
  // the codes of run k that pass a test, and one code
  PackedPages::Cut cut(size_t k, const Test& T, const char* const* pg) const { const int64_t lim = PackedPages::limit(T, whole[k / runs % d]); PackedPages::Cut c; if (!mode[k]) { if (T.ge ? (int64_t)base[k] < lim : (int64_t)base[k] > lim) c.to = 0; return c; } if (mode[k] == 1) return PackedPages::cut_offsets(base[k], width[k], lim, T.ge);
    int lo = 0, hi = used[k]; while (lo < hi) { const int q = (lo + hi) / 2; const int32_t v = (int32_t)(uint32_t)bytes_at(pg, at[k] + 4 * (u64)q, 4); if (T.ge ? (int64_t)v < lim : (int64_t)v <= lim) lo = q + 1; else hi = q; } if (T.ge) c.from = (uint32_t)lo; else c.to = (uint32_t)lo; return c; }
  uint32_t code(size_t k, int i, const char* const* pg) const { if (!mode[k]) return 0; const u64 b = (u64)i * width[k]; const int f = (int)(b & 7); return (uint32_t)(bytes_at(pg, at[k] + 4 * (u64)used[k] + b / 8, (f + width[k] + 7) / 8) >> f & (((u64)1 << width[k]) - 1)); }
  // keep[i] stays 1 only if value a + i of run k passes; the pages that hold values a .. a + r - 1 must be there, each with 8 readable bytes behind it
  void filter(size_t k, int a, int r, const Test& T, const char* const* pg, uint8_t* keep, std::vector<uint32_t>& u) const { const PackedPages::Cut c = cut(k, T, pg); if (c.none()) { std::memset(keep, 0, r); return; } if (!mode[k]) return; u.resize(r); const int w = width[k]; const u64 bits = at[k] + 4 * (u64)used[k];
    for (int i = 0; i < r;) { const u64 b = bits * 8 + (u64)(a + i) * w, page = b >> 15; const int64_t room = (int64_t)(((page + 1) << 15) - b); const int m = (int)std::min<int64_t>(r - i, room / w); if (!m) { u[i] = code(k, a + i, pg); i++; continue; } const char* p = pg[page]; const u64 o = b - (page << 15), mk = ((u64)1 << w) - 1; for (int j = 0; j < m; j++) { const u64 x = o + (u64)j * w; u64 v; std::memcpy(&v, p + (x >> 3), 8); u[i + j] = (uint32_t)(v >> (x & 7) & mk); } i += m; }
    PackedPages::keep_codes(u.data(), r, c, keep); }
  float value(size_t k, int i, const char* const* pg) const { const bool w = whole[k / runs % d]; if (!mode[k]) return PackedPages::back(base[k], w); const u64 a = at[k], b = (u64)i * width[k]; const int f = (int)(b & 7); u64 v = bytes_at(pg, a + 4 * (u64)used[k] + b / 8, (f + width[k] + 7) / 8) >> f & (((u64)1 << width[k]) - 1);
    return PackedPages::back(mode[k] == 1 ? (int64_t)base[k] + (int64_t)v : (int64_t)(int32_t)(uint32_t)bytes_at(pg, a + 4 * v, 4), w); }
};

struct Job { uint32_t block, at, nt; }; struct Open { uint32_t pos, job, page; };
struct Scratch { std::vector<uint8_t> keep; std::vector<uint32_t> codes; std::vector<int64_t> raws; std::vector<char> iobuf; std::vector<uint32_t> pg; std::vector<Open> pend; std::vector<Job> jobs; std::vector<Test> jobT, pgT; std::vector<int> pgt; PackedPages::Reader rd; };
inline Scratch& scratch() { static thread_local Scratch s; return s; }
// Columns in a page file. Undecided boxes are read in rounds: in round i every box that is left asks for its i-th open test (the tests of a block are ordered, the most selective one first), all pages of a round are read
// together, and a page is read at most once per query.
struct ColumnFile {
  const ColumnPages* C = nullptr; PageSource* src = nullptr; mutable std::vector<const char*> pg; mutable std::vector<uint32_t> used, want; mutable std::vector<AlignedVec<char>> buf;
  size_t bring(size_t round) const { std::sort(want.begin(), want.end()); want.erase(std::unique(want.begin(), want.end()), want.end()); want.erase(std::remove_if(want.begin(), want.end(), [&](uint32_t p) { return pg[p] != nullptr; }), want.end()); if (want.empty()) return 0;
    while (buf.size() <= round) buf.emplace_back(); AlignedVec<char>& B = buf[round]; if (B.n < want.size() * 4096 + 64) B.alloc(std::max(want.size() * 4096 + 64, 2 * B.n)); if (src) src->read(want.data(), want.size(), B.p); else for (size_t i = 0; i < want.size(); i++) std::memcpy(B.p + i * 4096, C->data.p + (size_t)want[i] * 4096, 4096);
    for (size_t i = 0; i < want.size(); i++) { pg[want[i]] = B.p + i * 4096; used.push_back(want[i]); } return want.size(); }
  // items: boxes that no code decides; open(item, i): test i of its job is not decided for this box
  template <class O> void refine(const std::vector<Job>& jobs, const std::vector<Test>& jobT, std::vector<Open>& items, O open, Answer& out, Stats& s) const {
    if (pg.size() < C->pages + 1) pg.assign(C->pages + 1, nullptr); uint32_t most = 0; for (const Open& x : items) most = std::max(most, jobs[x.job].nt); const int d = C->d;
    for (uint32_t i = 0; i < most && !items.empty(); i++) { want.clear(); const size_t n = items.size();
      for (size_t a = 0, e; a < n; a = e) { const Job& J = jobs[items[a].job]; for (e = a + 1; e < n && items[e].job == items[a].job; e++) {} if (i >= J.nt) continue; const Test& T = jobT[J.at + i]; for (size_t x = a; x < e; x++) if (open(items[x], i)) C->touch(T.corner * d + T.dim, items[x].pos, want); }
      s.pages += bring(i); size_t m = 0;
      for (size_t a = 0, e; a < n; a = e) { const Job& J = jobs[items[a].job]; for (e = a + 1; e < n && items[e].job == items[a].job; e++) {} if (i >= J.nt) { for (size_t x = a; x < e; x++) items[m++] = items[x]; continue; } const Test& T = jobT[J.at + i]; const int c = T.corner * d + T.dim; size_t k = SIZE_MAX; PackedPages::Cut cut;
        for (size_t x = a; x < e; x++) { const Open o = items[x]; if (open(o, i)) { const size_t r = C->run_of(c, o.pos); if (r != k) cut = C->cut(k = r, T, pg.data()); const uint32_t v = C->code(k, (int)(o.pos % ColumnPages::W), pg.data()); if (v < cut.from || v >= cut.to) continue; } items[m++] = o; } }
      items.resize(m); }
    for (const Open& x : items) out.push(x.pos); for (uint32_t p : used) pg[p] = nullptr; used.clear();
  }
};

struct Ways { bool more = false, sorted = false; };        // for coded pairs of level 0. more: corners apart is one of the ways; sorted: each block may be sorted by one side
struct BitIndex {
  int d = 0; size_t n = 0; std::vector<uint32_t> order; AlignedVec<float> rows; bool have_rows = false; std::vector<Level> lv; bool dual = false; std::vector<uint8_t> whole, same;
  int rpp = 0;                                    // exact boxes per page
  bool scan_all = false;                          // no directory: look at the codes of every block (bit-plane scan)
  PageSource* src = nullptr; const PackedPages* packed = nullptr;     // packed: the exact boxes lie in packed pages (then src, if any, holds those)
  uint32_t page_of(uint32_t pos, uint32_t hint) const { return packed ? packed->page_of(pos, hint) : pos / rpp; }

  void set_rows(const Boxes& X, std::vector<uint32_t> ord) {
    d = X.d; n = X.n; order = std::move(ord); dr0.clear(); fr0.clear(); rows.alloc(n * 2 * d); rpp = 4096 / (8 * d); have_rows = true; if (whole.empty()) whole = whole_dims(X); if (same.empty()) same = point_dims(X);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < n; i++) std::memcpy(rows.p + i * 2 * d, X.row(order[i]), 8 * d);
  }
  // rows of every block in the order of one side (dimension srt[v], corner base[v]); unsort() restores the order of the packing
  std::vector<uint16_t> perm; u64 version = 0;
  template <class F> void permute(F src) {         // new row i of block v = old row src(v, i)
#pragma omp parallel
    { std::vector<float> t((size_t)BN * 2 * d); std::vector<uint32_t> o(BN); std::vector<uint16_t> q(BN);
#pragma omp for schedule(static)
      for (size_t v = 0; v < lv[0].blocks; v++) { size_t s = v * BN, m = std::min(n - s, (size_t)BN); const std::vector<uint16_t>* id = src(v, m); if (!id) continue;
        for (size_t i = 0; i < m; i++) { size_t k = (*id)[i]; std::memcpy(&t[i * 2 * d], rows.p + (s + k) * 2 * d, 8 * d); o[i] = order[s + k]; q[i] = perm[s + k]; }
        std::memcpy(rows.p + s * 2 * d, t.data(), m * 8 * d); std::memcpy(&order[s], o.data(), 4 * m); std::memcpy(&perm[s], q.data(), 2 * m); } }
  }
  void unsort() { if (perm.empty()) return; version++;
    permute([&](size_t v, size_t m) { static thread_local std::vector<uint16_t> id; id.resize(m); bool same_ = true; for (size_t i = 0; i < m; i++) { id[perm[v * BN + i]] = (uint16_t)i; same_ &= perm[v * BN + i] == i; } return same_ ? (const std::vector<uint16_t>*)nullptr : (const std::vector<uint16_t>*)&id; }); perm.clear(); }
  void sort_blocks(const std::vector<Choice>& ch) {
    unsort(); bool any = false; for (auto& c : ch) any |= c.srt; if (!any) return; version++; perm.resize(n); for (size_t i = 0; i < n; i++) perm[i] = (uint16_t)(i % BN);
    permute([&](size_t v, size_t m) { static thread_local std::vector<uint16_t> id; int k = -1; for (int p = 0; p < d; p++) if (ch[v * d + p].srt) k = ch[v * d + p].base * d + p; if (k < 0) return (const std::vector<uint16_t>*)nullptr; id.resize(m); std::iota(id.begin(), id.end(), (uint16_t)0); const float* x = rows.p + v * BN * 2 * d + k;
      std::stable_sort(id.begin(), id.end(), [&](uint16_t a, uint16_t b) { return x[(size_t)a * 2 * d] < x[(size_t)b * 2 * d]; }); return (const std::vector<uint16_t>*)&id; });
  }
  PairMap pm(int level) const { return PairMap{level > 0, dual}; }
  // value pair p of item i of a level
  inline void item(int level, size_t i, int p, float& x, float& y) const {
    if (level == 0) { const float* r = rows.p + i * 2 * d; x = r[p]; y = r[d + p]; return; }
    const float* b = lv[level - 1].box.data() + i * 4 * d;
    if (!dual) { x = b[p]; y = b[3 * d + p]; } else if (p < d) { x = b[p]; y = b[2 * d + p]; } else { x = b[p]; y = b[2 * d + p]; }
  }
  void make_boxes(int level) {
    Level& L = lv[level]; L.box.assign(L.blocks * 4 * d, 0);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) {
      float* b = L.box.data() + v * 4 * d; CornerBox::init(b, d); size_t e = std::min(L.items, (v + 1) * BN);
      for (size_t i = v * BN; i < e; i++) if (level == 0) CornerBox::add_row(b, rows.p + i * 2 * d, d); else CornerBox::add_box(b, lv[level - 1].box.data() + i * 4 * d, d);
    }
  }
  // frame of the first / second value of pair p in block v
  void frames(int level, size_t v, int p, float* f) const {
    const float* b = lv[level].box.data() + v * 4 * d;
    if (level == 0) { f[0] = b[p]; f[1] = b[d + p]; f[2] = b[2 * d + p]; f[3] = b[3 * d + p]; return; }
    f[0] = f[2] = 1e38f; f[1] = f[3] = -1e38f; size_t e = std::min(lv[level].items, (v + 1) * BN);
    for (size_t i = v * BN; i < e; i++) { float x, y; item(level, i, p, x, y); f[0] = std::min(f[0], x); f[1] = std::max(f[1], x); f[2] = std::min(f[2], y); f[3] = std::max(f[3], y); }
  }
  void shape(bool sep) {                          // levels without codes
    lv.clear(); size_t items = n; int level = 0;
    while (true) { lv.emplace_back(); Level& L = lv.back(); L.items = items; L.blocks = (items + BN - 1) / BN; L.P = level == 0 ? d : (dual ? 2 * d : d); L.sep = sep; L.same = level == 0 ? same : std::vector<uint8_t>(L.P, 0); L.whole = whole.data(); make_boxes(level); if (L.blocks == 1) break; items = L.blocks; level++; }
  }
  Weights weights(int level, const std::vector<Query>& Q, const std::vector<float>& dom, AllocOpt o) const { Weights W = weights_raw(level, Q, dom, o); if (!o.agnostic && !Q.empty()) mix(level, W, o.eps, o.prior, o.back, o.back == 2 ? column_shares(Q, dom, 0) : std::vector<double>()); return W; }
  // counted weights without mixture; w1, w2: widths of the frames relative to the domain, g1, g2: mean density of the crossings per pair, m1, m2: mean weight over the blocks in which the side varies
  Weights weights_raw(int level, const std::vector<Query>& Q, const std::vector<float>& dom, AllocOpt o) const {
    const Level& L = lv[level]; Weights W; W.n1.assign(L.blocks * L.P, 0); W.n2.assign(L.blocks * L.P, 0); PairMap m = pm(level);
    std::vector<float> fr(L.blocks * L.P * 4);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) frames(level, v, p, fr.data() + (v * L.P + p) * 4);
    auto dw = [&](int p) { float w = dom[p % d]; return w > 0 ? w : 1.0f; };
    if (o.agnostic || Q.empty()) {
      for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) { const float* f = &fr[(v * L.P + p) * 4]; W.n1[v * L.P + p] = (f[1] - f[0]) / dw(p); W.n2[v * L.P + p] = (f[3] - f[2]) / dw(p); }
      return W;
    }
    std::vector<std::vector<Test>> TT; for (auto& q : Q) { std::vector<Test> t(4 * d); t.resize(make_tests(q, t.data())); TT.push_back(t); }
    std::vector<double> g1(L.P, 0), g2(L.P, 0);
#pragma omp parallel
    { double pass[MAXT], cr[MAXT]; int pr[MAXT], wh[MAXT];
#pragma omp for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) {
      for (auto& T : TT) {
        int k = (int)T.size(), zero = 0, zi = -1; double all = 1;
        for (int i = 0; i < k; i++) {
          const Test& t = T[i]; pair_of(t, d, m, pr[i], wh[i]); const float* f = &fr[(v * L.P + pr[i]) * 4]; double sm = o.sm * dw(t.dim), lo = f[2 * wh[i]], hi = f[2 * wh[i] + 1], a = t.t - sm, b = t.t + sm;
          double P = (below(b, lo, hi) - below(a, lo, hi)) / (2 * sm); if (t.ge) P = 1 - P; P = std::min(1.0, std::max(0.0, P)); pass[i] = P; if (P <= 1e-9) { zero++; zi = i; } else all *= P;
          cr[i] = std::max(0.0, std::min(b, hi) - std::max(a, lo)) / (2 * sm);
        }
        if (zero > 1) continue;
        for (int i = 0; i < k; i++) { if (zero == 1 && i != zi) continue; double w = cr[i] * (zero ? all : all / pass[i]); if (o.alone && w > 0) for (int j = 0; j < k; j++) if (j != i && T[j].dim == T[i].dim && pass[j] > 1e-9) w /= pass[j]; (wh[i] ? W.n2 : W.n1)[v * L.P + pr[i]] += (float)w; }
      }
      for (int p = 0; p < L.P; p++) { W.n1[v * L.P + p] /= Q.size(); W.n2[v * L.P + p] /= Q.size(); }
    } }
    for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) { const float* f = &fr[(v * L.P + p) * 4]; double w1 = (f[1] - f[0]) / dw(p), w2 = (f[3] - f[2]) / dw(p); if (w1 > 0) g1[p] += W.n1[v * L.P + p] / w1; if (w2 > 0) g2[p] += W.n2[v * L.P + p] / w2; }      // block after block, the same order for every number of threads
    W.w1.resize(L.blocks * L.P); W.w2.resize(L.blocks * L.P); W.g1.resize(L.P); W.g2.resize(L.P); for (int p = 0; p < L.P; p++) { W.g1[p] = g1[p] / L.blocks; W.g2[p] = g2[p] / L.blocks; }
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) { const float* f = &fr[(v * L.P + p) * 4]; W.w1[v * L.P + p] = (float)((f[1] - f[0]) / dw(p)); W.w2[v * L.P + p] = (float)((f[3] - f[2]) / dw(p)); }
    W.m1.assign(L.P, 0); W.m2.assign(L.P, 0); for (int p = 0; p < L.P; p++) { double a = 0, b = 0; size_t ka = 0, kb = 0; for (size_t v = 0; v < L.blocks; v++) { size_t i = v * L.P + p; if (W.w1[i] > 0) { a += W.n1[i]; ka++; } if (W.w2[i] > 0) { b += W.n2[i]; kb++; } } W.m1[p] = ka ? a / ka : 0; W.m2[p] = kb ? b / kb : 0; }
    return W;
  }
  std::vector<double> column_shares(const std::vector<Query>& Q, const std::vector<float>& dom, int rule) const {
    std::vector<double> e(2 * d, 0); if (rule) { AllocOpt o; Weights W = weights_raw(0, Q, dom, o); for (size_t v = 0; v < lv[0].blocks; v++) for (int p = 0; p < d; p++) { e[p] += W.n1[v * d + p]; e[d + p] += W.n2[v * d + p]; } if (rule == 1) for (int p = 0; p < d; p++) e[p] = e[d + p] = 0.5 * (e[p] + e[d + p]); return e; }
    std::vector<double> pr(d, 0), sl(d, 0); std::mt19937_64 g(7); const int ns = 4000; std::vector<size_t> smp(ns); for (auto& x : smp) { x = g() % n; if (!perm.empty()) { const size_t s = x / BN * BN; size_t k = 0; while (perm[s + k] != x - s) k++; x = s + k; } }      // the same boxes, wherever a sorted coding has put them
    for (auto& q : Q) { Test T[MAXT]; int nt = make_tests(q, T); for (int j = 0; j < d; j++) { bool ask = false; int ok = 0; for (int i = 0; i < nt; i++) ask |= T[i].dim == j; if (!ask) continue; for (size_t x : smp) { bool y = true; for (int i = 0; i < nt; i++) if (T[i].dim == j) y &= exact_pass(rows.p + x * 2 * d, d, T + i, 1); ok += y; } pr[j]++; sl[j] += (double)ok / ns; } }
    std::vector<int> id(d); std::iota(id.begin(), id.end(), 0); for (int j = 0; j < d; j++) { if (pr[j] > 0) sl[j] /= pr[j]; pr[j] /= std::max<size_t>(1, Q.size()); } std::sort(id.begin(), id.end(), [&](int x, int y) { return pr[x] * (1 - sl[x]) > pr[y] * (1 - sl[y]); });
    double Pj = 1; for (int j : id) { e[j] = e[d + j] = std::sqrt(pr[j] * Pj); Pj *= 1 - pr[j] * (1 - sl[j]); } return e;
  }
  Weights column_weights(const std::vector<double>& e, const std::vector<float>& dom, double prior) const {
    const Level& L = lv[0]; Weights W; W.n1.assign(L.blocks * d, 0); W.n2 = W.n1; W.w1 = W.n1; W.w2 = W.n1; W.g1.assign(d, 0); W.g2.assign(d, 0); (void)dom;
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < d; p++) { float f[4]; frames(0, v, p, f); size_t i = v * d + p; if (f[1] > f[0]) { W.n1[i] = (float)e[p]; W.w1[i] = 1; } if (f[3] > f[2]) { W.n2[i] = (float)e[d + p]; W.w2[i] = 1; } }
    mix(0, W, 0, prior); return W;
  }
  // What a block gets that the log does not know: a share eps of a background, and a share `prior` of the mean weight of the block for every side that varies (insurance for sides nobody asked).
  // Background: 0 limits fall evenly over the domain (weight = width of the frame x mean density); 1 limits follow the data (the mean weight of this side over all blocks); 2 the same with Rotem's shares.
  void mix(int level, Weights& W, double eps, double prior, int back = 0, const std::vector<double>& col = {}) const {
    const Level& L = lv[level]; const int P = L.P; std::vector<double> c1 = W.m1, c2 = W.m2; if (back == 2) { double a = 0, b = 0; for (int p = 0; p < P; p++) { a += W.m1[p] + W.m2[p]; b += col[p] + col[P + p]; } for (int p = 0; p < P; p++) { c1[p] = b > 0 ? col[p] * a / b : 0; c2[p] = b > 0 ? col[P + p] * a / b : 0; } }
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) { size_t i = v * P; double all = 0; for (int p = 0; p < P; p++) { double x = back ? (W.w1[i + p] > 0 ? c1[p] : 0) : W.w1[i + p] * W.g1[p], y = back ? (W.w2[i + p] > 0 ? c2[p] : 0) : W.w2[i + p] * W.g2[p]; W.n1[i + p] = (float)((1 - eps) * W.n1[i + p] + eps * x); W.n2[i + p] = (float)((1 - eps) * W.n2[i + p] + eps * y); all += (double)W.n1[i + p] + W.n2[i + p]; }
      float add = (float)(prior * all / (2 * P)), k = (float)(1 - prior); for (int p = 0; p < P; p++) { if (W.w1[i + p] > 0) W.n1[i + p] = k * W.n1[i + p] + add; if (W.w2[i + p] > 0) W.n2[i + p] = k * W.n2[i + p] + add; } }
  }
  // range of D = k_second - k_first for every grid b = 0..GRID, for both choices of the base corner
  void drange(int level, size_t v, int p, const float* f, int32_t* mn, int32_t* mx) const {
    size_t s = v * BN, e = std::min(lv[level].items, s + BN); int m = (int)(e - s); int64_t kx[BN], ky[BN];
    for (int base = 0; base < 2; base++) {
      float a = f[2 * base], sc = scale_for(f[2 * base], f[2 * base + 1], whole[p % d]);
      for (int i = 0; i < m; i++) { float x, y; item(level, s + i, p, x, y); kx[i] = Qmap(x, a, sc); ky[i] = Qmap(y, a, sc); }
      for (int b = 0; b <= GRID; b++) { int r = GRID - b; int64_t lo = INT64_MAX, hi = INT64_MIN; for (int i = 0; i < m; i++) { int64_t D = (ky[i] >> r) - (kx[i] >> r); lo = std::min(lo, D); hi = std::max(hi, D); }
        mn[base * (GRID + 1) + b] = (int32_t)std::max<int64_t>(lo, -2000000000LL); mx[base * (GRID + 1) + b] = (int32_t)std::min<int64_t>(hi, 2000000000LL); }
    }
  }
  static double p2(int e) { static const std::vector<double> t = [] { std::vector<double> x(129); for (int i = 0; i < 129; i++) x[i] = std::ldexp(1.0, i - 64); return x; }(); return t[e + 64]; }
  static int bitlen(int64_t x) { return x > 0 ? 64 - __builtin_clzll((u64)x) : 0; }
  // share of the frame that one cell covers at b bits: 2^-b; whole numbers: numbers per cell / numbers in the frame, 0 once every number has its cell
  static double cell_share(double W, int st, int b) { return st == 0 ? p2(-b) : b >= st ? 0.0 : std::min(1.0, p2(st - b) / (W + 1)); }
  // cheapest coding of one pair at price th per bit: expected open cases + th * bits
  // the same with three more ways: corners apart; and, in *sj and *sc, the best way whose base corner is the sorted side of the block
  static double J_single(double N, double W, int st, int b, double th) { return (N > 0 ? N * cell_share(W, st, b) : 0) + th * b; }
  static Choice best_way(double N1, double N2, const float* f, const int32_t* mn, const int32_t* mx, double th, int bmax, bool whole_, double* J, double* sj, Choice* sc) {
    double W[2] = {(double)f[1] - f[0], (double)f[3] - f[2]}, N[2] = {N1, N2}; int st[2] = {star_bits(f[0], f[1], whole_), star_bits(f[2], f[3], whole_)}, bs[2]; double js[2], bj; *sj = 1e300;
    for (int c = 0; c < 2; c++) { bs[c] = W[c] > 0 ? best_single(N[c], th, bmax, W[c], st[c]) : 0; js[c] = J_single(W[c] > 0 ? N[c] : 0, W[c], st[c], bs[c], th); }
    Choice best = best_pair(N1, N2, f, mn, mx, th, bmax, whole_, &bj); if (js[0] + js[1] < bj * (1 - 1e-12)) { bj = js[0] + js[1]; best = Choice{0, (uint8_t)bs[0], (uint8_t)bs[1], APART}; }
    *J = bj;
    for (int base = 0; base < 2; base++) { if (!(W[base] > 0)) continue; const double Nb = N[base], Nd = N[1 - base], Wd = W[1 - base]; const int s0 = st[base], bm = s0 ? std::min(s0, GRID) : bmax;
      for (int b = 1; b <= bm; b++) { const int pb = sorted_planes(b); if (b < bm && sorted_planes(b + 1) == pb) continue; const double Jb = Nb * cell_share(W[base], s0, b) + th * pb; if (Jb >= *sj) continue;
        if (Jb + js[1 - base] < *sj) { *sj = Jb + js[1 - base]; *sc = Choice{(uint8_t)base, (uint8_t)b, (uint8_t)bs[1 - base], APART, 1}; }
        const int64_t lo = mn[base * (GRID + 1) + b], hi = mx[base * (GRID + 1) + b]; if (lo <= -2000000000 || hi >= 2000000000) continue; const double cell = s0 ? p2(s0 - b) / (Wd + 1) : Wd > 0 ? W[base] * p2(-b) / Wd : 0;
        for (int sh = 0; sh <= GRID; sh++) { int c = bitlen((hi - lo) >> sh); double x = Jb + th * c + (!(Nd > 0) || !(Wd > 0) || (s0 && b >= s0 && sh == 0) ? 0 : Nd * std::min(1.0, cell * p2(sh))); if (x < *sj && c <= GRID) { *sj = x; *sc = Choice{(uint8_t)base, (uint8_t)b, (uint8_t)c, (uint8_t)sh, 1}; } if (c == 0) break; } } }
    return best;
  }
  static Choice best_pair(double N1, double N2, const float* f, const int32_t* mn, const int32_t* mx, double th, int bmax, bool whole_, double* Jout = nullptr) {
    double W[2] = {(double)f[1] - f[0], (double)f[3] - f[2]}, N[2] = {N1, N2}; Choice best{0, 0, 0, 0}; double bj = 1e300;
    for (int base = 0; base < 2; base++) {
      if (!(W[base] > 0) && W[1 - base] > 0) continue;
      double Nb = N[base], Nd = N[1 - base], Wd = W[1 - base]; int st = star_bits(f[2 * base], f[2 * base + 1], whole_), bm = st ? std::min(st, GRID) : bmax;
      for (int b = 0; b <= bm; b++) {
        if (mn[base * (GRID + 1) + b] <= -2000000000 || mx[base * (GRID + 1) + b] >= 2000000000) break;
        int64_t R = (int64_t)mx[base * (GRID + 1) + b] - mn[base * (GRID + 1) + b]; double cb = Nb * cell_share(W[base], st, b), cell = st ? p2(st - b) / (Wd + 1) : Wd > 0 ? W[base] * p2(-b) / Wd : 0;
        if (th * b >= bj) break;
        for (int sh = 0; sh <= GRID; sh++) {
          int c = bitlen(R >> sh); double od = !(Nd > 0) || (st && b >= st && sh == 0) ? 0 : Nd * std::min(1.0, cell * p2(sh)), J = cb + od + th * (b + c);
          if (J < bj && c <= GRID) { bj = J; best = Choice{(uint8_t)base, (uint8_t)b, (uint8_t)c, (uint8_t)sh}; }
          if (c == 0) break;
        }
      }
    }
    if (Jout) *Jout = bj;
    return best;
  }
  static int best_single(double N, double th, int bmax, double W = 1, int st = 0) {
    if (!(N > 0)) return 0; if (st) { int best = 0; double bj = 1e300; for (int b = 0; b <= st; b++) { double J = N * cell_share(W, st, b) + th * b; if (J < bj) { bj = J; best = b; } } return best; }
    int b = (int)std::ceil(std::log2(N / (2 * th))); return std::min(bmax, std::max(0, b));
  }

  // codes of a level for given bits; ch: blocks x P (pairs) or bits: blocks x 2P (separate corners)
  void encode(int level, const std::vector<Choice>* ch, const std::vector<uint8_t>* bits) {
    Level& L = lv[level]; const int H = L.H(); L.h.assign(L.blocks * H, Hdr{0, 0, 0, 0, 0}); L.off.assign(L.blocks + 1, 0); L.srt.clear(); if (level == 0) { if (ch) sort_blocks(*ch); else unsort(); if (!perm.empty()) { L.srt.assign(L.blocks, NOSORT); for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) if ((*ch)[v * L.P + p].srt) L.srt[v] = (uint8_t)p; } }
    for (size_t v = 0; v < L.blocks; v++) { uint32_t at = 0; for (int q = 0; q < H; q++) { Hdr& h = L.h[v * H + q]; if (at > (uint32_t)ATM) throw std::runtime_error("too many bits in a block"); h.at = (uint16_t)at; if (L.sep) { int b = (*bits)[v * H + q]; h.code = pack(b, 0, 0, 0); at += b; } else { Choice c = (*ch)[v * H + q]; h.code = pack(c.b, c.c, c.sh, c.base); at += (c.srt ? sorted_planes(c.b) : c.b) + c.c; } } L.off[v + 1] = L.off[v] + at; }
    L.pl.alloc(L.off[L.blocks]);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) {
      size_t s = v * BN, e = std::min(L.items, s + BN);
      for (int q = 0; q < H; q++) {
        Hdr& h = L.h[v * H + q]; int b = hb(h), c = hc(h), sh = hs(h), base = hbase(h), p = L.sep ? q % L.P : q; if (L.sep) base = q / L.P;
        float f[4]; frames(level, v, p, f); h.a = f[2 * base]; h.s = scale_for(f[2 * base], f[2 * base + 1], whole[p % d]); Plane* P = L.pl.p + L.off[v] + (h.at & ATM); int r = GRID - b, st = star_bits(f[2 * base], f[2 * base + 1], whole[p % d]);
        const bool srt = !L.srt.empty() && L.srt[v] == q, apart = !L.sep && sh == APART; const int pb = srt ? sorted_planes(b) : b, st2 = star_bits(f[2 - 2 * base], f[3 - 2 * base], whole[p % d]); if (st && b >= st) h.at |= sh == 0 && !L.sep ? X1 | X2 : X1; if (apart && st2 && c >= st2) h.at |= X2;
        int64_t k1[BN], k2[BN], mn = INT64_MAX, mx = INT64_MIN;
        for (size_t i = s; i < e; i++) { float x, y; item(level, i, p, x, y); float u = base ? y : x, w = base ? x : y; k1[i - s] = Qmap(u, h.a, h.s) >> r; k2[i - s] = Qmap(w, h.a, h.s) >> r; int64_t D = base ? k1[i - s] - k2[i - s] : k2[i - s] - k1[i - s]; mn = std::min(mn, D); mx = std::max(mx, D);
          if (!srt) for (int j = 0; j < b; j++) P[j].w[(i - s) >> 6] |= (u64)(k1[i - s] >> j & 1) << ((i - s) & 63); }
        if (srt) SortedSide::write(P, b, k1, (int)(e - s));
        if (L.sep) continue;
        if (apart) { const float a2 = f[2 - 2 * base], s2 = scale_for(f[2 - 2 * base], f[3 - 2 * base], whole[p % d]); for (size_t i = s; c && i < e; i++) { float x, y; item(level, i, p, x, y); int64_t g = Qmap(base ? x : y, a2, s2) >> (GRID - c); for (int j = 0; j < c; j++) P[pb + j].w[(i - s) >> 6] |= (u64)(g >> j & 1) << ((i - s) & 63); } continue; }
        if (((mx - mn) >> sh) >= ((int64_t)1 << c)) throw std::runtime_error("second corner does not fit its bits");
        int64_t R = (mx - mn) >> sh;                                  // D in [mn + (g << sh), + 2^sh - 1]
        if (base == 0) h.off0 = (int32_t)mn; else h.off0 = (int32_t)(-mn - (R << sh) - (((int64_t)1 << sh) - 1));
        for (size_t i = s; i < e; i++) { int64_t D = base ? k1[i - s] - k2[i - s] : k2[i - s] - k1[i - s], g = (D - mn) >> sh; if (base) g = R - g; for (int j = 0; j < c; j++) P[pb + j].w[(i - s) >> 6] |= (u64)(g >> j & 1) << ((i - s) & 63); }
      }
    }
  }
  // ---- policies. equal: b bits for every bound. fixed: given bits per bound. priced: one price per bit for the level.
  void code_equal(int level, int b) { code_fixed(level, std::vector<int>(2 * lv[level].P, b)); }
  void code_fixed(int level, const std::vector<int>& per_bound) { Level& L = lv[level]; L.sep = true; std::vector<uint8_t> x(L.blocks * 2 * L.P); for (size_t i = 0; i < x.size(); i++) { int q = (int)(i % (2 * L.P)); x[i] = q >= L.P && L.same[q - L.P] ? 0 : (uint8_t)per_bound[q]; } encode(level, nullptr, &x); }
  // most bits that make sense for a side: none if it holds one value in the block, and no more than give every whole number its cell
  static int side_cap(float lo, float hi, bool whole_, int bmax) { if (!(hi > lo)) return 0; int st = star_bits(lo, hi, whole_); return st ? std::min(st, GRID) : bmax; }
  // the older rules on our layout: every block deals S bits per box, one at a time, to the side with the largest e / 2^(bits it has). Sides that hold one value take no
  // part, so the sides that vary share the whole budget. e(v, side) with side = dimension (lower corner) or P + dimension (upper corner)
  template <class E> void code_deal(double S, int bmax, E e) {
    Level& L = lv[0]; const int P = L.P; L.sep = true; std::vector<uint8_t> x(L.blocks * 2 * P, 0);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) { std::vector<double> w(2 * P, -1); std::vector<int> cap(2 * P, 0); for (int q = 0; q < 2 * P; q++) { if (q >= P && L.same[q - P]) continue; float f[4]; frames(0, v, q % P, f); int c = q >= P; cap[q] = side_cap(f[2 * c], f[2 * c + 1], whole[q % P], bmax); if (cap[q]) w[q] = e(v, q); }
      for (int left = (int)S; left > 0; left--) { int q = (int)(std::max_element(w.begin(), w.end()) - w.begin()); if (!(w[q] > 0)) break; w[q] /= 2; if (++x[v * 2 * P + q] >= cap[q]) w[q] = -1; } }
    encode(0, nullptr, &x);
  }
  // hand out S bits: each time one more bit for (both corners of) the dimension with the largest e, which is then halved; a point dimension costs one bit, not two
  template <class F> static void split(const Level& L, std::vector<double>& e, int S, int bmax, F give) {
    std::vector<int> b(e.size(), 0); int left = S; while (left > 0) { int p = (int)(std::max_element(e.begin(), e.end()) - e.begin()); if (e[p] < 0) break; int c = L.same[p] ? 1 : 2; if (c > left) { e[p] = -1; continue; } e[p] /= 2; left -= c; give(p); if (++b[p] >= bmax) e[p] = -1; }
  }
  // older rules on our layout (same blocks, frames and codes; only the number of bits differs)
  void code_atree(int level, const std::vector<float>& dom, double S) {           // A-tree, Section 3.3: bits by the edge length of the parent box, both sides alike
    Level& L = lv[level]; L.sep = true; std::vector<uint8_t> x(L.blocks * 2 * L.P, 0);
    for (size_t v = 0; v < L.blocks; v++) { std::vector<double> e(L.P); for (int p = 0; p < L.P; p++) { float f[4]; frames(level, v, p, f); double w = dom[p % d]; e[p] = w > 0 ? std::max(0.0, (double)f[3] - f[0]) / w : 0; }
      split(L, e, (int)S, 14, [&](int p) { x[v * 2 * L.P + p]++; if (!L.same[p]) x[v * 2 * L.P + L.P + p]++; }); }
    encode(level, nullptr, &x);
  }
  void code_dims(int level, const Weights& W, double S, int bmax = MOST) {          // one number per dimension for all blocks and both sides, from the workload (as bins in Rotem et al. 2006)
    Level& L = lv[level]; std::vector<double> e(L.P, 0); for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < L.P; p++) e[p] += W.n1[v * L.P + p] + W.n2[v * L.P + p];
    std::vector<int> b(2 * L.P, 0); split(L, e, (int)S, bmax, [&](int p) { b[p]++; b[L.P + p]++; }); code_fixed(level, b);
  }
  enum Kind { PAIRS = 0, SEPARATE = 1, EQUAL_PER_BLOCK = 2 };
  double last_price = 0; std::vector<int32_t> dr0; std::vector<float> fr0;                 // level 0: ranges of the differences and frames, computed once
  struct Bits { std::vector<Choice> ch; std::vector<uint8_t> sep; double used = 0; };       // bits of all blocks for one rule: pairs, or both corners apart
  double code_priced(int level, const Weights& W, Kind kind, double price, double budget_bits, int bmax = MOST, Ways ways = {}) {   // budget_bits per item if > 0, else the price
    Bits b = allocate(level, W, kind, price, budget_bits, bmax, ways); lv[level].sep = kind != PAIRS; encode(level, kind == PAIRS ? &b.ch : nullptr, kind == PAIRS ? nullptr : &b.sep); return b.used;
  }
  Bits allocate(int level, const Weights& W, Kind kind, double price, double budget_bits, int bmax = MOST, Ways ways = {}) {
    Level& L = lv[level]; const size_t B = L.blocks; const int P = L.P; Bits res; std::vector<Choice>& ch = res.ch; std::vector<uint8_t>& bits = res.sep; std::vector<int32_t> dr1; std::vector<float> fr1; std::vector<int32_t>& dr = level ? dr1 : dr0; std::vector<float>& fr = level ? fr1 : fr0;
    if (fr.empty()) { fr.resize(B * P * 4);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < B; v++) for (int p = 0; p < P; p++) frames(level, v, p, &fr[(v * P + p) * 4]); }
    if (kind == PAIRS) ch.resize(B * P);
    if (kind == PAIRS && dr.empty()) { dr.resize(B * P * 4 * (GRID + 1));
#pragma omp parallel for schedule(static)
      for (size_t v = 0; v < B; v++) for (int p = 0; p < P; p++) { int32_t* q = &dr[(v * P + p) * 4 * (GRID + 1)]; drange(level, v, p, &fr[(v * P + p) * 4], q, q + 2 * (GRID + 1)); }
    }
    if (kind != PAIRS) bits.resize(B * 2 * P);
    auto run = [&](double th, size_t step) {                         // bits per box at price th, on every step-th block
      double tot = 0, all = 0;
#pragma omp parallel for schedule(static) reduction(+ : tot, all)
      for (size_t v = 0; v < B; v += step) {
        double cnt = (double)(std::min(L.items, (v + 1) * BN) - v * BN); all += cnt;
        if (kind == PAIRS && level == 0 && (ways.more || ways.sorted)) { double gain = 0; int bp = -1; Choice bc{0, 0, 0, 0}; for (int p = 0; p < P; p++) { size_t i = v * P + p; const int32_t* q = &dr[i * 4 * (GRID + 1)]; double J, sj; Choice sc{0, 0, 0, 0}; Choice c = best_way(W.n1[i], W.n2[i], &fr[i * 4], q, q + 2 * (GRID + 1), th, bmax, whole[p], &J, &sj, &sc); ch[i] = c; tot += cnt * (c.b + c.c); if (ways.sorted && J - sj > gain * (1 + 1e-12) + 1e-300) { gain = J - sj; bp = p; bc = sc; } }
          if (bp >= 0) { Choice& c = ch[v * P + bp]; tot += cnt * (sorted_planes(bc.b) + bc.c - c.b - c.c); c = bc; } }
        else if (kind == PAIRS) for (int p = 0; p < P; p++) { size_t i = v * P + p; const int32_t* q = &dr[i * 4 * (GRID + 1)]; Choice c = best_pair(W.n1[i], W.n2[i], &fr[i * 4], q, q + 2 * (GRID + 1), th, bmax, whole[p % d]); ch[i] = c; tot += cnt * (c.b + c.c); }
        else if (kind == SEPARATE) for (int p = 0; p < P; p++) { const float* f = &fr[(v * P + p) * 4]; bool wh = whole[p % d], one = L.same[p]; int b1 = best_single(one ? W.n1[v * P + p] + W.n2[v * P + p] : W.n1[v * P + p], th, bmax, (double)f[1] - f[0], star_bits(f[0], f[1], wh)), b2 = one ? 0 : best_single(W.n2[v * P + p], th, bmax, (double)f[3] - f[2], star_bits(f[2], f[3], wh)); bits[v * 2 * P + p] = b1; bits[v * 2 * P + P + p] = b2; tot += cnt * (b1 + b2); }
        else { double N = 0; for (int p = 0; p < P; p++) N += W.n1[v * P + p] + W.n2[v * P + p]; int cap[2 * 512], K = 0; for (int q = 0; q < 2 * P; q++) { const float* f = &fr[(v * P + q % P) * 4]; int c = q >= P; cap[q] = c && L.same[q - P] ? 0 : side_cap(f[2 * c], f[2 * c + 1], whole[q % P % d], bmax); K += cap[q] > 0; } int b = K ? best_single(N / K, th, bmax) : 0; for (int q = 0; q < 2 * P; q++) { int x = std::min(b, cap[q]); bits[v * 2 * P + q] = (uint8_t)x; tot += cnt * x; } }
      }
      return tot / all;
    };
    double th = price;
    if (budget_bits > 0) { double lo = 1e-12, hi = 1e2; size_t step = 1 + B / 512; for (int it = 0; it < 40; it++) { double mid = std::sqrt(lo * hi); if (run(mid, step) > budget_bits) lo = mid; else hi = mid; } th = hi;
      for (int it = 0; it < 20 && step > 1 && run(th, 1) > budget_bits; it++) th *= 1.02; }
    res.used = run(th, 1); last_price = th; return res;
  }
  // ---- the constants of the weights (spread sm, background and its share eps, insurance prior), chosen on training queries that were held out: the first half of
  // the log gives the weights, the second half is run on the coded blocks and its page reads are counted, then the halves change places. The log keeps its own order (time, or
  // place by place), so that the held-out half asks at other times or places, as later queries will. At most
  // `sample` blocks take part. Insurance: afterwards prior and eps are raised to the largest values that cost at most `premium` more on the held-out queries;
  // this protects sides and places that nobody has asked for yet.
  struct Tuned { double sm = 0.02, eps = 0.2, prior = 0.02, held = 0, held_default = 0; int rule = 0, tried = 0; };             // rule: background of our weights, or rule of the column weights
  Tuned tune(const std::vector<Query>& Q, const std::vector<float>& dom, Kind kind, Ways ways, bool columns, double budget, double premium, int bmax = MOST, size_t sample = 2048) const {
    Tuned best; if (columns) best.prior = 0; if (Q.size() < 16) return best; std::vector<Query> H[2]; for (size_t i = 0; i < Q.size(); i++) H[2 * i >= Q.size()].push_back(Q[i]);
    BitIndex J; J.d = d; J.dual = dual; J.whole = whole; J.same = same; J.rpp = rpp; const size_t B = lv[0].blocks, step = std::max<size_t>(1, (B + sample - 1) / sample); std::vector<size_t> pick; for (size_t v = 0; v < B; v += step) pick.push_back(v);
    J.n = (pick.size() - 1) * BN + std::min(n - pick.back() * BN, (size_t)BN); J.order.resize(J.n); std::iota(J.order.begin(), J.order.end(), 0u); J.rows.alloc(J.n * 2 * d);
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < pick.size(); i++) { const size_t s = pick[i] * BN, m = std::min(n - s, (size_t)BN);      // the rows in the order of the packing, whatever a sorted coding has done to them before
      if (perm.empty()) std::memcpy(J.rows.p + i * BN * 2 * d, rows.p + s * 2 * d, m * 8 * d); else for (size_t k = 0; k < m; k++) std::memcpy(J.rows.p + (i * BN + perm[s + k]) * 2 * d, rows.p + (s + k) * 2 * d, 8 * d); }
    J.shape(false); for (size_t L = 1; L < J.lv.size(); L++) J.code_equal((int)L, 8);
    static const double SM[] = {0.002, 0.005, 0.02, 0.05, 0.1}, EP[] = {0.02, 0.05, 0.2, 0.4, 0.8, 1.0}, PR[] = {0, 1e-5, 1e-4, 1e-3, 0.005, 0.02, 0.05, 0.1};
    std::vector<std::pair<double, Weights>> raw[2]; std::vector<double> col[2][3]; std::vector<std::vector<double>> memo;
    auto cost = [&](double x, double eps, double pr, int back) { if (eps == 1 && !columns) x = 0.02; for (auto& m : memo) if (m[0] == x && m[1] == eps && m[2] == pr && m[4] == back) return m[3]; double c = 0; int64_t pages = 0, open = 0;      // whole numbers over both halves: a sum of fractions would depend on the threads, and with it the choice between two settings that are level; of two that are level the one tried first stays. x: spread, or number of the column rule
      for (int f = 0; f < 2; f++) { Weights W; if (columns) { auto& e = col[f][(int)x]; if (e.empty()) e = J.column_shares(H[f], dom, (int)x); W = J.column_weights(e, dom, pr); }
        else { size_t r = 0; while (r < raw[f].size() && raw[f][r].first != x) r++; if (r == raw[f].size()) { AllocOpt o; o.sm = x; raw[f].push_back({x, J.weights_raw(0, H[f], dom, o)}); } W = raw[f][r].second; if (back == 2 && col[f][0].empty()) col[f][0] = J.column_shares(H[f], dom, 0); J.mix(0, W, eps, pr, back, back == 2 ? col[f][0] : std::vector<double>()); }
        J.code_priced(0, W, kind, 0, budget, bmax, ways); const std::vector<Query>& T = H[1 - f];
#pragma omp parallel reduction(+ : pages, open)
        { Answer an; Stats st;
#pragma omp for schedule(dynamic, 1)
          for (size_t i = 0; i < T.size(); i++) J.search(T[i], an, st);
          pages += (int64_t)st.pages; open += (int64_t)st.open; } }
      c = ((double)pages + 1e-3 * (double)open) / Q.size(); memo.push_back({x, eps, pr, c, (double)back}); return c; };
    if (columns) { best.held_default = best.held = cost(0, 0, 0, 0); for (int k = 0; k < 3; k++) for (double x : PR) { double c = cost(k, 0, x, 0); if (c < best.held) { best.held = c; best.rule = k; best.prior = x; } }
      const double lim = best.held * (1 + premium) + 1e-12; for (double x : PR) if (x > best.prior && cost(best.rule, 0, x, 0) <= lim) best.prior = x; best.held = cost(best.rule, 0, best.prior, 0); best.tried = (int)memo.size(); return best; }
    best.held_default = best.held = cost(best.sm, best.eps, best.prior, 0);
    for (int bk = 0; bk < 3; bk++) for (double e : {0.2, 1.0}) { double c = cost(best.sm, e, 0.02, bk); if (c < best.held) { best.held = c; best.eps = e; best.rule = bk; } }        // starts: mostly counted, or background only
    for (int round = 0; round < 3; round++) { const Tuned old = best;
      for (double x : EP) { double c = cost(best.sm, x, best.prior, best.rule); if (c < best.held) { best.held = c; best.eps = x; } }
      for (double x : PR) { double c = cost(best.sm, best.eps, x, best.rule); if (c < best.held) { best.held = c; best.prior = x; } }
      for (double x : SM) { double c = cost(x, best.eps, best.prior, best.rule); if (c < best.held) { best.held = c; best.sm = x; } }
      for (int bk = 0; bk < 3; bk++) { double c = cost(best.sm, best.eps, best.prior, bk); if (c < best.held) { best.held = c; best.rule = bk; } }
      if (old.sm == best.sm && old.eps == best.eps && old.prior == best.prior && old.rule == best.rule) break; }
    const double lim = best.held * (1 + premium) + 1e-12; for (double x : PR) if (x > best.prior && cost(best.sm, best.eps, x, best.rule) <= lim) best.prior = x; for (double x : EP) if (x > best.eps && cost(best.sm, x, best.prior, best.rule) <= lim) best.eps = x;
    best.held = cost(best.sm, best.eps, best.prior, best.rule); best.tried = (int)memo.size(); return best;
  }
  // ---- how many bits per box the exact values need without loss: per side of a block the smaller of (range of the values, floats taken by their bit pattern) and
  // (dictionary of the block); the second corner on its own or as difference to the first. sorted: the best side of each block kept as a rising sequence.
  double lossless_bits(bool sorted) const {
    const Level& L = lv[0]; double tot = 0;
#pragma omp parallel for schedule(static) reduction(+ : tot)
    for (size_t v = 0; v < L.blocks; v++) { size_t s = v * BN, m = std::min(n - s, (size_t)BN); double b = 0, gain = 0; std::vector<int64_t> k[3]; for (auto& x : k) x.resize(m);
      auto cost = [&](std::vector<int64_t>& z, int* idx) { std::sort(z.begin(), z.end()); int f = bitlen(z.back() - z.front()); size_t u = std::unique(z.begin(), z.end()) - z.begin(); int g = bitlen((int64_t)u - 1); double cf = f + 32.0 / m, cg = g + 32.0 * u / m; *idx = cf <= cg ? f : g; return std::min(cf, cg); };
      for (int p = 0; p < d; p++) { for (size_t i = 0; i < m; i++) { const float* r = rows.p + (s + i) * 2 * d; for (int c = 0; c < 2; c++) { float x = r[c * d + p]; if (whole[p]) k[c][i] = (int64_t)x; else { int32_t q; std::memcpy(&q, &x, 4); k[c][i] = q < 0 ? (int64_t)INT32_MIN - q : q; } } k[2][i] = k[1][i] - k[0][i]; }
        int i0, i1 = 0, i2; double l = cost(k[0], &i0), h = same[p] ? 0 : cost(k[1], &i1), D = same[p] ? 0 : cost(k[2], &i2), best = same[p] ? l : std::min(l + h, std::min(l, h) + D); b += best;
        gain = std::max(gain, best - (l - i0 + sorted_planes(i0) + (same[p] ? 0 : std::min(h, D)))); if (!same[p]) gain = std::max(gain, best - (h - i1 + sorted_planes(i1) + std::min(l, D))); }
      tot += (b - (sorted ? std::max(0.0, gain) : 0)) * (double)m; }
    return tot / n;
  }
  // ---- pages for one query: undecided boxes only (the query returns a count or ids), and all boxes of the answer as well (it returns the boxes). Not timed.
  struct Profile { double pages = 0, joined = 0, answer_pages = 0, either = 0, either_joined = 0, near = 0, either_near = 0; };       // joined: requests for neighbouring pages together; near: gaps up to GAP pages read along
  static Profile profile_of(std::vector<uint32_t>& o, std::vector<uint32_t>& a) {     // page numbers, ascending, may repeat
    auto uniq = [](std::vector<uint32_t>& x) { std::sort(x.begin(), x.end()); x.erase(std::unique(x.begin(), x.end()), x.end()); };
    uniq(o); uniq(a); Profile P; P.pages = (double)o.size(); P.joined = requests(o, 0); P.near = requests(o, GAP); P.answer_pages = (double)a.size(); std::vector<uint32_t> u; std::set_union(o.begin(), o.end(), a.begin(), a.end(), std::back_inserter(u)); P.either = (double)u.size(); P.either_joined = requests(u, 0); P.either_near = requests(u, GAP); return P;
  }
  void touched(const Query& q, std::vector<uint32_t>& o, std::vector<uint32_t>& a) const {          // o: pages with undecided boxes, a: pages with answers, both ascending, each once
    Answer& A = own_answer(); Stats st; search(q, A, st); o.clear(); for (const Open& x : scratch().pend) o.push_back(x.page); std::sort(o.begin(), o.end()); o.erase(std::unique(o.begin(), o.end()), o.end()); A.pages([&](uint32_t x, uint32_t h) { return page_of(x, h); }, a); }
  // the same with exact values by column: an undecided box is read side by side, the most selective open test first, until a side rejects it
  void touched_columns(const Query& q, const ColumnPages& C, std::vector<uint32_t>& o) const {
    Answer& A = own_answer(); Stats st; search(q, A, st); o.clear(); const Scratch& Z = scratch(); const Level& L = lv[0]; std::vector<Plane> op;
    for (const Job& J : Z.jobs) { const Test* T = Z.jobT.data() + J.at; const size_t v = J.block, base = v * BN, cnt = L.count(v); Plane live, t, f; op.resize(J.nt); bool any = true; for (int w = 0; w < WD; w++) { const size_t b = cnt > (size_t)w * 64 ? std::min<size_t>(64, cnt - w * 64) : 0; live.w[w] = b == 64 ? ~(u64)0 : (((u64)1 << b) - 1); }
      for (uint32_t i = 0; i < J.nt && any; i++) { int p, wh; pair_of(T[i], d, pm(0), p, wh); eval_test(L, v, p, wh, T[i].ge, T[i].t, t, f, st); u64 z = 0; for (int w = 0; w < WD; w++) { live.w[w] &= ~f.w[w]; op[i].w[w] = ~t.w[w] & ~f.w[w]; z |= live.w[w]; } any = z != 0; }
      if (any) for (uint32_t i = 0; i < J.nt; i++) for (int w = 0; w < WD; w++) { u64 x = live.w[w] & op[i].w[w]; while (x) { const int b = __builtin_ctzll(x); x &= x - 1; const size_t pos = base + w * 64 + b; C.touch(T[i].corner * d + T[i].dim, pos, o); if (!exact_pass(rows.p + pos * 2 * d, d, T + i, 1)) live.w[w] &= ~((u64)1 << b); } } }
    std::sort(o.begin(), o.end()); o.erase(std::unique(o.begin(), o.end()), o.end());
  }
  Profile profile(const Query& q) const { std::vector<uint32_t> o, a; touched(q, o, a); return profile_of(o, a); }
  size_t bytes() const { size_t s = 0; for (auto& L : lv) s += L.bytes(); return s; }
  double code_bits() const { return (double)lv[0].pl.n * BN / n; }

  // ---- search. Answers are positions in the stored order (order[] maps them to the ids of the input).
  bool masks(int level, size_t v, const Test* T, int nt, Plane& cand, Plane& sure, Stats& s) const {
    const Level& L = lv[level]; size_t cnt = std::min(L.items, (v + 1) * BN) - v * BN; Plane t, f; PairMap m = pm(level);
    for (int w = 0; w < WD; w++) { size_t b = cnt > (size_t)w * 64 ? std::min<size_t>(64, cnt - w * 64) : 0; cand.w[w] = b == 64 ? ~(u64)0 : (((u64)1 << b) - 1); sure.w[w] = cand.w[w]; }
    const bool srt = !L.srt.empty() && L.srt[v] != NOSORT; bool late = false;                        // tests that must decode the sorted side come last: most blocks are rejected before
    for (int turn = 0; turn < 1 + (int)late; turn++) for (int i = 0; i < nt; i++) {
      int p, wh; pair_of(T[i], d, m, p, wh); if (srt) { const Hdr& h = L.h[v * L.H() + p]; bool slow = L.srt[v] == p && wh != hbase(h) && hs(h) != APART; if (slow != (turn == 1)) { late |= slow; continue; } }
      eval_test(L, v, p, wh, T[i].ge, T[i].t, t, f, s); u64 any = 0;
      cand.v() &= ~f.v(); sure.v() &= t.v(); for (int w = 0; w < WD; w++) any |= cand.w[w];
      if (!any) return false;
    }
    return true;
  }
  static void add_job(size_t v, const Test* T, int nt) { auto& jobs = scratch().jobs; auto& jobT = scratch().jobT; jobs.push_back(Job{(uint32_t)v, (uint32_t)jobT.size(), (uint32_t)nt}); jobT.insert(jobT.end(), T, T + nt); }
  void descend(int level, size_t v, const Test* T, int nt, Answer& out, Stats& s) const {        // phase 1: directory
    Plane cand, sure; s.nodes++; if (!masks(level, v, T, nt, cand, sure, s)) return;
    Test R[MAXT]; const Level& K = lv[level - 1];
    for (int w = 0; w < WD; w++) { u64 c = cand.w[w]; while (c) { int i = __builtin_ctzll(c); c &= c - 1; size_t kid = v * BN + w * 64 + i;
        int k = classify(K.box.data() + kid * 4 * d, d, T, nt, R, level == 1 ? false : !dual);
        if (k < 0) continue;
        if (k == 0) { size_t a = kid, b = kid + 1; for (int q = level - 1; q >= 0; q--) { a *= BN; b *= BN; } out.range(a, std::min(b, n)); s.full++; continue; }
        if (level == 1) add_job(kid, R, k); else descend(level - 1, kid, R, k, out, s); } }
  }
  void fetch(const Job& j, const Test* jt, bool planes) const {
    const Level& L = lv[0];
    for (uint32_t i = 0; i < j.nt; i++) { const Test& t = jt[i]; const Hdr* h = &L.h[(size_t)j.block * L.H() + t.dim + (L.sep && t.corner && !L.same[t.dim] ? L.P : 0)]; if (!planes) { __builtin_prefetch(h); continue; }
      const Plane* p = L.pl.p + L.off[j.block] + (h->at & ATM); int k = (!L.srt.empty() && L.srt[j.block] == t.dim ? sorted_planes(hb(*h)) : hb(*h)) + hc(*h); for (int q = 0; q < k; q++) __builtin_prefetch(p + q); }
  }
  void search(const Query& q, Answer& out, Stats& s) const {
    Scratch& Z = scratch(); auto &iobuf = Z.iobuf; auto &pg = Z.pg; auto &pend = Z.pend; auto &jobs = Z.jobs; auto &jobT = Z.jobT;
    Test T[MAXT], R[MAXT]; int nt = make_tests(q, T); out.room(n); out.clear(); int top = (int)lv.size() - 1; pend.clear(); pg.clear(); jobs.clear(); jobT.clear();
    int k = classify(lv[top].box.data(), d, T, nt, R, false); if (k < 0) return;
    if (k == 0) { out.range(0, n); return; }
    if (scan_all) for (size_t v = 0; v < lv[0].blocks; v++) add_job(v, R, k); else if (top == 0) add_job(0, R, k); else descend(top, 0, R, k, out, s);
    Plane cand, sure; uint32_t last = 0xffffffffu;                                                // phase 2: codes of the blocks that are left
    for (size_t j = 0; j < jobs.size(); j++) {
      if (j + 3 < jobs.size()) { __builtin_prefetch(&lv[0].off[jobs[j + 3].block]); fetch(jobs[j + 3], &jobT[jobs[j + 3].at], false); } if (j + 1 < jobs.size()) fetch(jobs[j + 1], &jobT[jobs[j + 1].at], true);
      const Job& J = jobs[j]; s.blocks++; if (!masks(0, J.block, jobT.data() + J.at, J.nt, cand, sure, s)) continue; uint32_t base = J.block * BN;
      for (int w = 0; w < WD; w++) {
        u64 h = sure.w[w] & cand.w[w], o = cand.w[w] & ~sure.w[w]; if (h) { s.sure += __builtin_popcountll(h); out.mask(base + w * 64, h); }
        while (o) { uint32_t pos = base + w * 64 + __builtin_ctzll(o), g = page_of(pos, last); o &= o - 1; if (g != last) { s.pages++; s.joined += last == 0xffffffffu || g != last + 1; last = g; if (src) pg.push_back(g); } pend.push_back(Open{pos, (uint32_t)j, g}); }
      }
    }
    s.open += pend.size(); size_t before = out.k;                                                 // phase 3: exact boxes of the open cases
    auto check = [&](const float* r, const Open& o) { const Job& J = jobs[o.job]; if (exact_pass(r, d, jobT.data() + J.at, J.nt)) out.push(o.pos); };
    if (!src) for (size_t i = 0; i < pend.size(); i++) { if (i + 8 < pend.size()) __builtin_prefetch(rows.p + (size_t)pend[i + 8].pos * 2 * d); check(rows.p + (size_t)pend[i].pos * 2 * d, pend[i]); }
    else if (!pend.empty()) { iobuf.resize((pg.size() + 1) * 4096 + 64); char* buf = (char*)(((uintptr_t)iobuf.data() + 4095) & ~(uintptr_t)4095); src->read(pg.data(), pg.size(), buf); size_t g = 0;
      if (!packed) for (const Open& o : pend) { while (pg[g] != o.page) g++; check((const float*)(buf + g * 4096) + (o.pos % rpp) * 2 * d, o); }
      else { size_t cur = SIZE_MAX; for (const Open& o : pend) { while (pg[g] != o.page) g++; if (cur != g) { cur = g; Z.rd.open(buf + g * 4096, d, packed->whole.data()); } const Job& J = jobs[o.job]; if (Z.rd.pass((int)(o.pos - packed->start[o.page]), jobT.data() + J.at, J.nt)) out.push(o.pos); } } }
    s.wrong_open += pend.size() - (out.k - before);
  }
  // the same search with the exact values in a column file
  void search_columns(const Query& q, const ColumnFile& F, Answer& out, Stats& s) const {
    Scratch& Z = scratch(); auto &pend = Z.pend; auto &jobs = Z.jobs; auto &jobT = Z.jobT; Test T[MAXT], R[MAXT]; const int nt = make_tests(q, T); out.room(n); out.clear(); const int top = (int)lv.size() - 1; pend.clear(); jobs.clear(); jobT.clear();
    const int k = classify(lv[top].box.data(), d, T, nt, R, false); if (k < 0) return; if (k == 0) { out.range(0, n); return; } if (top == 0) add_job(0, R, k); else descend(top, 0, R, k, out, s);
    static thread_local std::vector<Plane> op; op.clear(); Plane cand, sure, t, f; const Level& L = lv[0];
    for (size_t j = 0; j < jobs.size(); j++) { if (j + 3 < jobs.size()) { __builtin_prefetch(&L.off[jobs[j + 3].block]); fetch(jobs[j + 3], &jobT[jobs[j + 3].at], false); } if (j + 1 < jobs.size()) fetch(jobs[j + 1], &jobT[jobs[j + 1].at], true);
      const Job J = jobs[j]; const Test* jt = jobT.data() + J.at; s.blocks++; if (!masks(0, J.block, jt, J.nt, cand, sure, s)) continue; const uint32_t base = J.block * BN; u64 un = 0; for (int w = 0; w < WD; w++) { const u64 h = sure.w[w] & cand.w[w]; un |= cand.w[w] & ~sure.w[w]; if (h) { s.sure += __builtin_popcountll(h); out.mask(base + w * 64, h); } } if (!un) continue;
      const uint32_t at = (uint32_t)op.size(); op.resize(at + J.nt); for (uint32_t i = 0; i < J.nt; i++) { int p, wh; pair_of(jt[i], d, pm(0), p, wh); eval_test(L, J.block, p, wh, jt[i].ge, jt[i].t, t, f, s); for (int w = 0; w < WD; w++) op[at + i].w[w] = ~t.w[w] & ~f.w[w]; }
      for (int w = 0; w < WD; w++) { u64 o = cand.w[w] & ~sure.w[w]; while (o) { pend.push_back(Open{base + w * 64 + (uint32_t)__builtin_ctzll(o), (uint32_t)j, at}); o &= o - 1; } } }
    s.open += pend.size(); const size_t before = out.k, open_ = pend.size(); F.refine(jobs, jobT, pend, [&](const Open& x, uint32_t i) { const uint32_t b = x.pos % BN; return op[x.page + i].w[b >> 6] >> (b & 63) & 1; }, out, s); s.wrong_open += open_ - (out.k - before);
  }
  // ---- certificate: what no choice of codes with the same number of bits can undercut, for a given set of queries. Counts only, no model.
  // A stored side is open for a box if a test on it is open and none on it is false. Count, for every block, every side and every way to code it, the
  // (query, box) pairs whose side is open while all tests on other sides hold exactly. Tests that hold exactly are never false, so the number U of open
  // sides in pairs that no test rejects is at least the sum of these counts; the sum separates over the dimensions, and for a price th per bit
  // the minimum of counts + th * bits is found dimension by dimension. Ways to code a dimension: both corners on their own (b and b2 bits), or
  // the second corner from the first (base corner, b, shift sh), or, for a point dimension, one value.
  struct Curves {
    std::vector<uint32_t> u;                       // blocks x 2d x (GRID + 1): side coded on its own with c bits
    std::vector<uint32_t> w;                       // blocks x d x 2 x (GRID + 1) x (GRID + 1): second corner known up to 2^sh cells of the grid of the base corner with b bits
    std::vector<int32_t> dr;                       // blocks x d x 4 x (GRID + 1): smallest and largest difference of the cell numbers (see drange)
  };
  static constexpr size_t WS = 2 * (GRID + 1) * (GRID + 1), DS = 4 * (GRID + 1);
  int side(const Test& t) const { return t.dim + (t.corner && !lv[0].same[t.dim] ? d : 0); }
  Curves curves(const std::vector<Query>& Q) const {
    const Level& L = lv[0]; const int G1 = GRID + 1; Curves C; C.u.assign(L.blocks * 2 * d * G1, 0); C.w.assign(L.blocks * d * WS, 0); C.dr.assign(L.blocks * d * DS, 0);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L.blocks; v++) for (int p = 0; p < d; p++) { float f[4]; frames(0, v, p, f); int32_t* q = &C.dr[(v * d + p) * DS]; drange(0, v, p, f, q, q + 2 * G1); }
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t qi = 0; qi < Q.size(); qi++) { Test T[MAXT], R[MAXT]; int nt = make_tests(Q[qi], T); struct TI { int of, st, stb; float a, s, ab, sb; int64_t kt, ktb; bool der, onb; }; std::vector<TI> I(MAXT); std::vector<int> si;
      for (size_t v = 0; v < L.blocks; v++) { int k = classify(L.box.data() + v * 4 * d, d, T, nt, R, false); if (k <= 0) continue; si.clear();
        for (int i = 0; i < k; i++) { int s = side(R[i]), j = R[i].dim, c = s >= d; size_t x = std::find(si.begin(), si.end(), s) - si.begin(); if (x == si.size()) si.push_back(s); float f[4]; frames(0, v, j, f); TI& t = I[i]; t.of = (int)x;
          t.a = f[2 * c]; t.s = scale_for(f[2 * c], f[2 * c + 1], whole[j]); t.st = star_bits(f[2 * c], f[2 * c + 1], whole[j]); t.kt = Qmap(R[i].t, t.a, t.s);
          int o = 1 - R[i].corner; t.der = !L.same[j]; t.ab = f[2 * o]; t.sb = scale_for(f[2 * o], f[2 * o + 1], whole[j]); t.stb = star_bits(f[2 * o], f[2 * o + 1], whole[j]); t.ktb = Qmap(R[i].t, t.ab, t.sb); t.onb = true; }
        int S = (int)si.size(); std::vector<int> zf(S), zo(S); size_t e = std::min(n, (v + 1) * (size_t)BN); std::vector<char> ok(k);
        for (size_t i = v * BN; i < e; i++) { const float* r = rows.p + i * 2 * d; int bad = 0, bs = -1; std::fill(zf.begin(), zf.end(), 99); std::fill(zo.begin(), zo.end(), -1);
          for (int q = 0; q < k; q++) { float x = r[R[q].corner * d + R[q].dim]; ok[q] = R[q].ge ? x >= R[q].t : x <= R[q].t; int z = GRID - bitlen(Qmap(x, I[q].a, I[q].s) ^ I[q].kt); if (I[q].st) z = std::min(z, I[q].st - 1); if (z < 0) z = -1;
            if (!ok[q]) { if (zf[I[q].of] == 99) { bad++; bs = I[q].of; } zf[I[q].of] = std::min(zf[I[q].of], z); } else zo[I[q].of] = std::max(zo[I[q].of], z); }
          if (bad > 1) continue;
          for (int s = bad ? bs : 0; s < (bad ? bs + 1 : S); s++) { int z = bad ? zf[s] : zo[s]; if (z >= 0) {
#pragma omp atomic
              C.u[(v * 2 * d + si[s]) * G1 + z]++; }
            int j = si[s] % d; if (L.same[j]) continue; int which = si[s] >= d, base = 1 - which; const int32_t* mn = &C.dr[(v * d + j) * DS] + base * G1; uint32_t* W = &C.w[(v * d + j) * WS + base * G1 * G1]; int q0 = 0; while (I[q0].of != s) q0++;
            const int64_t kb = Qmap(r[base * d + j], I[q0].ab, I[q0].sb), kd = Qmap(r[which * d + j], I[q0].ab, I[q0].sb); const int st = I[q0].stb, bm = st ? st : GRID;
            for (int b = 0; b <= bm; b++) { if (mn[b] <= -2000000000) break; int sh = GRID - b; int64_t D = base == 0 ? (kd >> sh) - (kb >> sh) : (kb >> sh) - (kd >> sh); int far = 0, near = 99;   // smallest shift at which the test is open: of all tests that fail, else of any test
              for (int q = 0; q < k; q++) if (I[q].of == s) { int64_t Dt = base == 0 ? (I[q].ktb >> sh) - (kb >> sh) : (kb >> sh) - (I[q].ktb >> sh); int g = Dt < mn[b] ? 99 : bitlen((D - mn[b]) ^ (Dt - mn[b])); if (st && b >= st) g = std::max(g, 1); if (!ok[q]) far = std::max(far, g); else near = std::min(near, g); }
              int g = bad ? far : near; if (g <= GRID) {
#pragma omp atomic
                W[b * G1 + g]++; } } } } } }
#pragma omp parallel for schedule(static)
    for (size_t x = 0; x < L.blocks * 2 * d; x++) for (int c = GRID - 1; c >= 0; c--) C.u[x * G1 + c] += C.u[x * G1 + c + 1];
#pragma omp parallel for schedule(static)
    for (size_t x = 0; x < L.blocks * d * 2 * G1; x++) for (int g = 1; g <= GRID; g++) C.w[x * G1 + g] += C.w[x * G1 + g - 1];
    return C;
  }
  // open sides that the counts give for the codes of this index: a lower bound of open_sides()
  u64 first_order_sides(const Curves& C) const {
    const Level& L = lv[0]; const int G1 = GRID + 1; u64 t = 0;
    for (size_t v = 0; v < L.blocks; v++) for (int j = 0; j < d; j++) {
      if (L.sep) { t += C.u[(v * 2 * d + j) * G1 + hb(L.h[v * 2 * d + j])]; if (!L.same[j]) t += C.u[(v * 2 * d + d + j) * G1 + hb(L.h[v * 2 * d + d + j])]; continue; }
      const Hdr& h = L.h[v * d + j]; int base = hbase(h), b = hb(h), sh = std::min(GRID, hs(h)); t += C.u[(v * 2 * d + (base && !L.same[j] ? d : 0) + j) * G1 + b]; if (hs(h) == APART) t += C.u[(v * 2 * d + (base ? 0 : d) + j) * G1 + hc(h)]; else if (!L.same[j]) t += C.w[(v * d + j) * WS + (base * G1 + b) * G1 + sh]; }
    return t;
  }
  // largest lower bound over the price: every choice of codes with at most S bits per box leaves at least this many open sides in total.
  // pairs = false: only codes that keep the two corners apart
  double floor_open(const Curves& C, double S, bool pairs, bool sorted = false) const {
    const Level& L = lv[0]; const int G1 = GRID + 1; double best = 0, lo = 1e-9, hi = 1e6;
    for (int it = 0; it < 50; it++) { double th = std::sqrt(lo * hi), val = 0, bits = 0;
#pragma omp parallel for schedule(static) reduction(+ : val, bits)
      for (size_t v = 0; v < L.blocks; v++) { double m = (double)(std::min(n, (v + 1) * (size_t)BN) - v * BN);
        double gain = 0; int gb = 0;
        for (int j = 0; j < d; j++) { double sj = 0, one[2] = {0, 0}; int sb = 0, onb[2] = {0, 0}; bool any = false; for (int k = 0; k < (L.same[j] ? 1 : 2); k++) { const uint32_t* c = &C.u[(v * 2 * d + j + k * d) * G1]; double bj = c[0]; int bb = 0; any |= c[0] > 0; if (c[0]) for (int b = 1; b <= GRID; b++) { double x = c[b] + th * m * b; if (x < bj) { bj = x; bb = b; } } sj += bj; sb += bb; one[k] = bj; onb[k] = bb; }
          if (pairs && any && !L.same[j]) for (int base = 0; base < 2; base++) { const uint32_t* c = &C.u[(v * 2 * d + j + base * d) * G1], *W = &C.w[(v * d + j) * WS + base * G1 * G1]; const int32_t* mn = &C.dr[(v * d + j) * DS] + base * G1, *mx = mn + 2 * G1; float f[4]; frames(0, v, j, f); int st = star_bits(f[2 * base], f[2 * base + 1], whole[j]), bm = st ? st : GRID;
            if (!(f[2 * base + 1] > f[2 * base]) && f[3 - 2 * base] > f[2 - 2 * base]) continue;
            for (int b = 0; b <= bm && th * m * b < sj; b++) { if (mn[b] <= -2000000000 || mx[b] >= 2000000000) break; for (int sh = 0; sh <= GRID; sh++) { int cb = bitlen(((int64_t)mx[b] - mn[b]) >> sh); double x = (double)c[b] + W[b * G1 + sh] + th * m * (b + cb); if (x < sj) { sj = x; sb = b + cb; } if (!cb) break; } } }
          if (sorted && any) { double sjs = 1e300; int sbs = 0; for (int base = 0; base < (L.same[j] ? 1 : 2); base++) { const uint32_t* c = &C.u[(v * 2 * d + j + base * d) * G1], *W = &C.w[(v * d + j) * WS + base * G1 * G1]; const int32_t* mn = &C.dr[(v * d + j) * DS] + base * G1, *mx = mn + 2 * G1; float f[4]; frames(0, v, j, f); if (!(f[2 * base + 1] > f[2 * base])) continue; int st = star_bits(f[2 * base], f[2 * base + 1], whole[j]), bm = st ? st : GRID;
              for (int b = 1; b <= bm; b++) { int pb = sorted_planes(b); double x0 = c[b] + th * m * pb; if (x0 >= sjs) continue; if (x0 + one[1 - base] < sjs) { sjs = x0 + one[1 - base]; sbs = pb + onb[1 - base]; } if (L.same[j] || mn[b] <= -2000000000 || mx[b] >= 2000000000) continue; for (int sh = 0; sh <= GRID; sh++) { int cb = bitlen(((int64_t)mx[b] - mn[b]) >> sh); double x = x0 + W[b * G1 + sh] + th * m * cb; if (x < sjs) { sjs = x; sbs = pb + cb; } if (!cb) break; } } }
            if (sj - sjs > gain) { gain = sj - sjs; gb = sbs - sb; } }
          val += sj; bits += m * sb; } val -= gain; bits += m * gb; }
      best = std::max(best, val - th * S * n); if (bits > S * n) lo = th; else hi = th; }
    return best;
  }
  // open sides of an index in all (query, box) pairs that no test rejects, over all blocks that the directory leaves; not part of any timing
  u64 open_sides(const std::vector<Query>& Q) const {
    const Level& L = lv[0]; u64 tot = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : tot)
    for (size_t qi = 0; qi < Q.size(); qi++) { Test T[MAXT], R[MAXT]; int nt = make_tests(Q[qi], T); std::vector<int> si; std::vector<Plane> op; Stats st;
      for (size_t v = 0; v < L.blocks; v++) { int k = classify(L.box.data() + v * 4 * d, d, T, nt, R, false); if (k <= 0) continue; si.clear(); op.clear(); size_t cnt = std::min(n, (v + 1) * (size_t)BN) - v * BN; Plane cand; for (int w = 0; w < WD; w++) { size_t b = cnt > (size_t)w * 64 ? std::min<size_t>(64, cnt - w * 64) : 0; cand.w[w] = b == 64 ? ~(u64)0 : (((u64)1 << b) - 1); }
        for (int i = 0; i < k; i++) { Plane t, f; eval_test(L, v, R[i].dim, R[i].corner, R[i].ge, R[i].t, t, f, st); int s = side(R[i]); size_t x = std::find(si.begin(), si.end(), s) - si.begin(); if (x == si.size()) { si.push_back(s); op.push_back(Plane{}); } op[x].v() |= ~(t.v() | f.v()); cand.v() &= ~f.v(); }
        for (auto& o : op) for (int w = 0; w < WD; w++) tot += __builtin_popcountll(o.w[w] & cand.w[w]); } }
    return tot;
  }
  // expected open boxes per query under the model of the allocator, for the codes as they are
  double predict_open(int level, const Weights& W) const {
    const Level& L = lv[level]; double tot = 0;
    for (size_t v = 0; v < L.blocks; v++) { double m = (double)(std::min(L.items, (v + 1) * BN) - v * BN);
      for (int p = 0; p < L.P; p++) { double N1 = W.n1[v * L.P + p], N2 = W.n2[v * L.P + p]; float f[4]; frames(level, v, p, f); bool wh = whole[p % d]; double W1 = (double)f[1] - f[0], W2 = (double)f[3] - f[2];
        if (L.sep && L.same[p]) { N1 += N2; N2 = 0; }
        if (L.sep) { tot += m * (N1 * cell_share(W1, star_bits(f[0], f[1], wh), hb(L.h[v * 2 * L.P + p])) + N2 * cell_share(W2, star_bits(f[2], f[3], wh), hb(L.h[v * 2 * L.P + L.P + p]))); continue; }
        const Hdr& h = L.h[v * L.P + p]; int base = hbase(h), st = star_bits(f[2 * base], f[2 * base + 1], wh), b = hb(h), sh = hs(h); if (sh == APART) { tot += m * ((base ? N2 : N1) * cell_share(base ? W2 : W1, st, b) + (base ? N1 : N2) * cell_share(base ? W1 : W2, star_bits(f[2 - 2 * base], f[3 - 2 * base], wh), hc(h))); continue; } double Wb = base ? W2 : W1, Wd = base ? W1 : W2, Nb = base ? N2 : N1, Nd = base ? N1 : N2;
        tot += m * (Nb * cell_share(Wb, st, b) + (st && b >= st && sh == 0 ? 0 : Wd > 0 ? Nd * std::min(1.0, (st ? p2(st - b) / (Wd + 1) : Wb * p2(-b) / Wd) * p2(sh)) : 0)); } }
    return tot;
  }
};

// ------------------------------------------------------------------ packed tree with exact floats (R-tree or corner tree)
// A block index without codes: for every group of G boxes the directory keeps the ranges of both corners (4 d floats). Undecided groups are read, by rows or by column. Counting only.
struct ZoneIndex {
  static constexpr int FAN = 32; int d = 0; size_t n = 0; const float* rows = nullptr; std::vector<uint32_t> start; std::vector<std::vector<float>> up; bool fixed = true;      // up[0]: ranges of the groups; up[k + 1]: ranges of 32 entries of up[k]
  size_t groups() const { return start.empty() ? 0 : start.size() - 1; }
  // parts: borders of parts that no group may cross (leaves of a query-driven tree), first 0, last n
  void build(const float* r, size_t n_, int d_, int G, const std::vector<uint32_t>& parts) { rows = r; n = n_; d = d_; fixed = parts.size() == 2; start.clear(); for (size_t p = 0; p + 1 < parts.size(); p++) { const size_t a = parts[p], m = parts[p + 1] - a, c = (m + G - 1) / G; for (size_t i = 0; i < c; i++) start.push_back((uint32_t)(fixed ? i * G : a + m * i / c)); } start.push_back((uint32_t)n);
    up.assign(1, std::vector<float>(groups() * 4 * d));
#pragma omp parallel for schedule(static)
    for (size_t g = 0; g < groups(); g++) { float* b = &up[0][g * 4 * d]; CornerBox::init(b, d); for (size_t i = start[g]; i < start[g + 1]; i++) CornerBox::add_row(b, rows + i * 2 * d, d); }
    while (up.back().size() > (size_t)4 * d) { const std::vector<float>& c = up.back(); const size_t m = c.size() / (4 * d), k = (m + FAN - 1) / FAN; std::vector<float> x(k * 4 * d); for (size_t g = 0; g < k; g++) { CornerBox::init(&x[g * 4 * d], d); for (size_t i = g * FAN; i < std::min(m, (g + 1) * (size_t)FAN); i++) CornerBox::add_box(&x[g * 4 * d], &c[i * 4 * d], d); } up.push_back(std::move(x)); } }
  size_t bytes() const { size_t s = fixed ? 0 : start.size() * 4; for (auto& u : up) s += u.size() * 4; return s; }
  // f(first, end, tests that remain, their number) for undecided groups, all(first, end) for groups that qualify as a whole
  template <class F, class A> void walk(size_t lev, size_t g, const Test* T, int nt, F& f, A& all) const { Test R[MAXT]; const int k = classify(&up[lev][g * 4 * d], d, T, nt, R, false); if (k < 0) return; size_t a = g, e = g + 1; for (size_t q = 0; q < lev; q++) { a *= FAN; e *= FAN; }
    if (k == 0) { all((size_t)start[a], (size_t)start[std::min(e, groups())]); return; } if (lev == 0) { f((size_t)start[g], (size_t)start[g + 1], (const Test*)R, k); return; } const size_t m = up[lev - 1].size() / (4 * d); for (size_t i = g * FAN; i < std::min(m, (g + 1) * (size_t)FAN); i++) walk(lev - 1, i, R, k, f, all); }
  template <class F, class A> void each(const Query& q, F f, A all) const { Test T[MAXT]; const int nt = make_tests(q, T); if (n) walk(up.size() - 1, 0, T, nt, f, all); }
  void touched_rows(const Query& q, const PackedPages& P, std::vector<uint32_t>& o) const { o.clear(); uint32_t h = 0; each(q, [&](size_t a, size_t e, const Test*, int) { h = P.page_of((uint32_t)a, h); const uint32_t z = P.page_of((uint32_t)(e - 1), h); for (uint32_t p = h; p <= z; p++) if (o.empty() || o.back() < p) o.push_back(p); }, [](size_t, size_t) {}); }
  void touched_columns(const Query& q, const ColumnPages& C, std::vector<uint32_t>& o) const { o.clear(); std::vector<uint32_t> live; each(q, [&](size_t a, size_t e, const Test* R, int k) { live.clear(); for (size_t i = a; i < e; i++) live.push_back((uint32_t)i);
      for (int i = 0; i < k && !live.empty(); i++) { size_t m = 0; for (uint32_t p : live) { C.touch(R[i].corner * d + R[i].dim, p, o); if (exact_pass(rows + (size_t)p * 2 * d, d, R + i, 1)) live[m++] = p; } live.resize(m); } }, [](size_t, size_t) {}); std::sort(o.begin(), o.end()); o.erase(std::unique(o.begin(), o.end()), o.end()); }
  // undecided groups in pieces that lie in one run each; a piece is tested as a whole, side by side, the pages of a round are read together
  void search_columns(const Query& q, const ColumnFile& F, Answer& out, Stats& s) const { struct Piece { uint32_t pos, n, job; size_t at; bool live; }; static thread_local std::vector<Piece> P; static thread_local std::vector<uint8_t> keep; Scratch& Z = scratch(); P.clear(); Z.jobs.clear(); Z.jobT.clear(); out.room(n); out.clear(); size_t tot = 0; uint32_t most = 0; const ColumnPages& C = *F.C; const uint32_t W = ColumnPages::W;
    each(q, [&](size_t a, size_t e, const Test* R, int k) { const uint32_t j = (uint32_t)Z.jobs.size(); Z.jobs.push_back(Job{0, (uint32_t)Z.jobT.size(), (uint32_t)k}); Z.jobT.insert(Z.jobT.end(), R, R + k); most = std::max(most, (uint32_t)k); for (size_t i = a; i < e;) { const size_t z = std::min(e, (i / W + 1) * W); P.push_back({(uint32_t)i, (uint32_t)(z - i), j, tot, true}); tot += z - i; i = z; } s.blocks++; }, [&](size_t a, size_t e) { out.range(a, e); s.full++; });
    s.open += tot; keep.assign(tot + 8, 1); if (F.pg.size() < C.pages + 1) F.pg.assign(C.pages + 1, nullptr);
    for (uint32_t i = 0; i < most; i++) { F.want.clear(); auto test = [&](const Piece& p) -> const Test* { const Job& J = Z.jobs[p.job]; return p.live && i < J.nt ? &Z.jobT[J.at + i] : nullptr; };
      for (const Piece& p : P) if (const Test* T = test(p)) { const uint8_t* k = &keep[p.at]; uint32_t a = 0, e = p.n - 1; while (!k[a]) a++; while (!k[e]) e--; const int c = T->corner * d + T->dim; C.touch(c, p.pos + a, F.want); if (e > a) C.touch(c, p.pos + e, F.want); }       // a run fills at most two pages behind its dictionary, so its first and last value name them all
      s.pages += F.bring(i); for (Piece& p : P) if (const Test* T = test(p)) { uint8_t* k = &keep[p.at]; uint32_t a = 0, e = p.n; while (!k[a]) a++; while (!k[e - 1]) e--; C.filter(C.run_of(T->corner * d + T->dim, p.pos), (int)(p.pos % W + a), (int)(e - a), *T, F.pg.data(), k + a, Z.codes); p.live = PackedPages::any(k, (int)p.n); } }
    for (const Piece& p : P) if (p.live) for (uint32_t i = 0; i < p.n; i++) if (keep[p.at + i]) out.push(p.pos + i); for (uint32_t p : F.used) F.pg[p] = nullptr; F.used.clear(); }
};
// Query-driven blocks (greedy construction of Yang et al. 2020): a part is cut at a logged limit of one side where most (box, logged query) pairs are skipped; both halves keep at least `least` boxes. Returns the borders of
// the parts and puts the boxes of `ord` into their order; within a part the order that came in is kept.
inline std::vector<uint32_t> query_driven_parts(const Boxes& X, const std::vector<Query>& Q, std::vector<uint32_t>& ord, size_t least, size_t most_cuts = 64) {
  const int d = X.d; struct Lim { int side; bool ge; float t; }; std::vector<std::vector<Lim>> L; for (auto& q : Q) { Test T[MAXT]; const int nt = make_tests(q, T); L.emplace_back(); for (int i = 0; i < nt; i++) L.back().push_back({T[i].corner * d + T[i].dim, (bool)T[i].ge, T[i].t}); }
  struct Part { size_t s, e; std::vector<uint32_t> q; }; std::vector<Part> cur(1), nxt, done; cur[0].s = 0; cur[0].e = X.n; for (size_t i = 0; i < L.size(); i++) cur[0].q.push_back((uint32_t)i);
  while (!cur.empty()) { nxt.assign(cur.size() * 2, Part{0, 0, {}}); std::vector<uint8_t> leaf(cur.size(), 0);
#pragma omp parallel for schedule(dynamic, 1)
    for (size_t c = 0; c < cur.size(); c++) { Part& P = cur[c]; const size_t m = P.e - P.s; double best = 0; int bs = -1; float bv = 0; if (m >= 2 * least && !P.q.empty()) { const size_t ns = std::min<size_t>(m, 20000); std::vector<float> x(ns); std::vector<std::vector<float>> ge(2 * d), le(2 * d); for (uint32_t q : P.q) for (auto& l : L[q]) (l.ge ? ge : le)[l.side].push_back(l.t);
        for (int k = 0; k < 2 * d; k++) { auto &G = ge[k], &E = le[k]; if (G.empty() && E.empty()) continue; std::sort(G.begin(), G.end()); std::sort(E.begin(), E.end()); std::vector<float> cut(G); for (float t : E) cut.push_back(std::nextafterf(t, 1e38f)); std::sort(cut.begin(), cut.end()); cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
          if (cut.size() > most_cuts) { for (size_t i = 0; i < most_cuts; i++) cut[i] = cut[i * cut.size() / most_cuts]; cut.resize(most_cuts); } for (size_t i = 0; i < ns; i++) x[i] = X.row(ord[P.s + i * m / ns])[k]; std::sort(x.begin(), x.end());
          for (float v : cut) { const double left = (double)(std::lower_bound(x.begin(), x.end(), v) - x.begin()) / ns * m, right = m - left; if (left < least || right < least) continue;         // "side < v" is skipped by a test side >= t with t >= v, the rest by side <= t with t < v
            const double g = left * (double)(G.end() - std::lower_bound(G.begin(), G.end(), v)) + right * (double)(std::lower_bound(E.begin(), E.end(), v) - E.begin()); if (g > best) { best = g; bs = k; bv = v; } } } }
      if (bs < 0) { leaf[c] = 1; continue; } const size_t mid = std::stable_partition(ord.begin() + P.s, ord.begin() + P.e, [&](uint32_t i) { return X.row(i)[bs] < bv; }) - ord.begin(); if (mid == P.s || mid == P.e) { leaf[c] = 1; continue; } Part &A = nxt[2 * c], &B = nxt[2 * c + 1]; A.s = P.s; A.e = B.s = mid; B.e = P.e;
      for (uint32_t q : P.q) { bool a = true, b = true; for (auto& l : L[q]) if (l.side == bs) { if (l.ge && l.t >= bv) a = false; if (!l.ge && l.t < bv) b = false; } if (a) A.q.push_back(q); if (b) B.q.push_back(q); } }
    for (size_t c = 0; c < cur.size(); c++) if (leaf[c]) done.push_back(cur[c]); cur.clear(); for (auto& p : nxt) if (p.e > p.s) cur.push_back(std::move(p)); }
  std::vector<uint32_t> b; for (auto& p : done) b.push_back((uint32_t)p.s); std::sort(b.begin(), b.end()); b.push_back((uint32_t)X.n); return b;
}
inline void mask_floats(const float* x, int m, float t, bool ge, u64* out) {      // bit i = (x[i] >= t) or (x[i] <= t)
  int i = 0; for (int w = 0; w < (m + 63) / 64; w++) out[w] = 0;
#if defined(__AVX512F__)
  __m512 T = _mm512_set1_ps(t); for (; i < m; i += 16) { __mmask16 k = i + 16 <= m ? 0xffff : (__mmask16)((1u << (m - i)) - 1); __m512 v = _mm512_maskz_loadu_ps(k, x + i); k = ge ? _mm512_mask_cmp_ps_mask(k, v, T, _CMP_GE_OQ) : _mm512_mask_cmp_ps_mask(k, v, T, _CMP_LE_OQ); out[i >> 6] |= (u64)k << (i & 63); }
#elif defined(__AVX2__)
  __m256 T = _mm256_set1_ps(t); for (; i + 8 <= m; i += 8) { __m256 v = _mm256_loadu_ps(x + i); int k = _mm256_movemask_ps(ge ? _mm256_cmp_ps(v, T, _CMP_GE_OQ) : _mm256_cmp_ps(v, T, _CMP_LE_OQ)); out[i >> 6] |= (u64)(unsigned)k << (i & 63); }
#endif
  for (; i < m; i++) if (ge ? x[i] >= t : x[i] <= t) out[i >> 6] |= (u64)1 << (i & 63);
}
struct ExactTree {
  int d = 0, leaf = 64, fan = 64; size_t n = 0; bool dual = false; std::vector<uint32_t> order; bool no_dir = false;
  struct Lev { size_t items, blocks; int K; AlignedVec<float> soa; std::vector<float> box; };  // leaf: K = 2d bounds, inner: Lmin, Hmax (and Lmax, Hmin)
  std::vector<Lev*> lv; PageSource* src = nullptr; bool leaf_on_disk = false; const PackedPages* pk = nullptr;       // pk: the leaves are packed pages that hold different numbers of boxes
  size_t first(size_t v) const { return pk ? pk->start[std::min(v, pk->pages())] : std::min(v * leaf, n); }           // first box of leaf v
  ~ExactTree() { for (auto* l : lv) delete l; }
  void build(const Boxes& X, std::vector<uint32_t> ord, int leaf_, int fan_, bool dual_) {
    d = X.d; n = X.n; leaf = leaf_; fan = fan_; dual = dual_; order = std::move(ord);
    Lev* L = new Lev{n, (n + leaf - 1) / leaf, 2 * d, {}, {}}; lv.push_back(L); L->soa.alloc(L->blocks * L->K * leaf); L->box.assign(L->blocks * 4 * d, 0);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L->blocks; v++) { float* b = &L->box[v * 4 * d]; CornerBox::init(b, d); float* S = L->soa.p + v * L->K * leaf; for (size_t i = v * leaf; i < std::min(n, (v + 1) * (size_t)leaf); i++) { const float* r = X.row(order[i]); CornerBox::add_row(b, r, d); for (int k = 0; k < 2 * d; k++) S[k * leaf + (i - v * leaf)] = r[k]; } }
    grow();
  }
  void build_packed(const Boxes& X, std::vector<uint32_t> ord, int fan_, bool dual_, PackedPages& P) {      // pages are filled along the order, then get their boxes and a directory
    d = X.d; n = X.n; fan = fan_; dual = dual_; order = std::move(ord); { AlignedVec<float> rows; rows.alloc(n * 2 * d);
#pragma omp parallel for schedule(static)
      for (size_t i = 0; i < n; i++) std::memcpy(rows.p + i * 2 * d, X.row(order[i]), 8 * d);
      P.build(rows.p, n, d, whole_dims(X)); }
    pk = &P; Lev* L = new Lev{n, P.pages(), 2 * d, {}, {}}; lv.push_back(L); L->box.assign(L->blocks * 4 * d, 0);
#pragma omp parallel for schedule(static)
    for (size_t v = 0; v < L->blocks; v++) { float* b = &L->box[v * 4 * d]; CornerBox::init(b, d); for (size_t i = P.start[v]; i < P.start[v + 1]; i++) CornerBox::add_row(b, X.row(order[i]), d); }
    grow();
  }
  void grow() {
    while (lv.back()->blocks > 1) {
      Lev* C = lv.back(); Lev* N = new Lev{C->blocks, (C->blocks + fan - 1) / fan, dual ? 4 * d : 2 * d, {}, {}}; N->soa.alloc(N->blocks * N->K * fan); N->box.assign(N->blocks * 4 * d, 0);
      for (size_t v = 0; v < N->blocks; v++) { float* b = &N->box[v * 4 * d]; CornerBox::init(b, d); float* S = N->soa.p + v * N->K * fan; for (size_t i = v * fan; i < std::min(N->items, (v + 1) * (size_t)fan); i++) { const float* c = &C->box[i * 4 * d]; CornerBox::add_box(b, c, d); int o = (int)(i - v * fan);
          for (int j = 0; j < d; j++) { S[j * fan + o] = c[j]; S[(d + j) * fan + o] = c[3 * d + j]; if (dual) { S[(2 * d + j) * fan + o] = c[2 * d + j]; S[(3 * d + j) * fan + o] = c[d + j]; } } } }
      lv.push_back(N);
    }
  }
  size_t bytes(bool with_leaves) const { size_t s = pk ? 4 * pk->start.size() + (with_leaves ? pk->data.n : 0) : 0; for (size_t i = with_leaves ? 0 : 1; i < lv.size(); i++) s += lv[i]->soa.n * 4; return s; }
  void leaf_scan(const float* S, size_t v, const Test* T, int nt, Answer& out, Stats& s) const {
    int cnt = (int)(std::min(n, (v + 1) * (size_t)leaf) - v * leaf), W = (cnt + 63) / 64; u64 c[8], t[8]; for (int w = 0; w < W; w++) c[w] = ~(u64)0; if (cnt & 63) c[W - 1] = ((u64)1 << (cnt & 63)) - 1; s.blocks++;
    for (int i = 0; i < nt; i++) { mask_floats(S + (T[i].corner * d + T[i].dim) * leaf, cnt, T[i].t, T[i].ge, t); s.lines += (cnt + 15) / 16; u64 a = 0; for (int w = 0; w < W; w++) a |= (c[w] &= t[w]); if (!a) return; }
    for (int w = 0; w < W; w++) { u64 h = c[w]; s.sure += __builtin_popcountll(h); if (h) out.mask((uint32_t)(v * leaf + w * 64), h); }
  }
  void packed_scan(const char* page, size_t v, const Test* T, int nt, Answer& out, Stats& s) const {
    Scratch& Z = scratch(); PackedPages::Reader& R = Z.rd; R.open(page, d, pk->whole.data()); const uint32_t a = pk->start[v]; s.blocks++; Z.keep.assign(R.r + 8, 1); for (int t = 0; t < nt; t++) { R.filter(T[t], Z.keep.data(), Z.codes, Z.raws); if (!PackedPages::any(Z.keep.data(), R.r)) return; } for (int i = 0; i < R.r; i++) if (Z.keep[i]) { out.push(a + i); s.sure++; } }
  void visit(int level, size_t v, const Test* T, int nt, Answer& out, Stats& s) const {
    if (level == 0) { Scratch& Z = scratch(); s.pages++; Z.pg.push_back((uint32_t)v); Z.pgt.push_back((int)Z.pgT.size()); Z.pgT.insert(Z.pgT.end(), T, T + nt); return; }
    const Lev& L = *lv[level]; s.nodes++; int cnt = (int)(std::min(L.items, (v + 1) * (size_t)fan) - v * fan), W = (cnt + 63) / 64; const float* S = L.soa.p + v * L.K * fan; u64 c[8], t[8]; for (int w = 0; w < W; w++) c[w] = ~(u64)0; if (cnt & 63) c[W - 1] = ((u64)1 << (cnt & 63)) - 1;
    for (int i = 0; i < nt; i++) { int k = !dual ? (T[i].ge ? d : 0) : (T[i].corner == 0 ? (T[i].ge ? 3 * d : 0) : (T[i].ge ? d : 2 * d)); mask_floats(S + (k + T[i].dim) * fan, cnt, T[i].t, T[i].ge, t); u64 a = 0; for (int w = 0; w < W; w++) a |= (c[w] &= t[w]); if (!a) return; }
    Test R[MAXT];
    for (int w = 0; w < W; w++) { u64 h = c[w]; while (h) { int i = __builtin_ctzll(h); h &= h - 1; size_t kid = v * fan + w * 64 + i; int k = classify(&lv[level - 1]->box[kid * 4 * d], d, T, nt, R, !dual); if (k < 0) continue;
        if (k == 0) { size_t a = kid, b = kid + 1; for (int q = level - 1; q >= 1; q--) { a *= fan; b *= fan; } out.range(first(a), first(b)); s.full++; continue; }
        visit(level - 1, kid, R, k, out, s); } }
  }
  // o: leaf pages with undecided boxes, a: pages with answers, both ascending; only with one leaf per page
  void touched(const Query& q, int rpp, std::vector<uint32_t>& o, std::vector<uint32_t>& a) const { Answer& A = own_answer(); Stats st; search(q, A, st); o.assign(scratch().pg.begin(), scratch().pg.end()); A.pages([&](uint32_t x, uint32_t h) { return pk ? pk->page_of(x, h) : x / (uint32_t)rpp; }, a); }
  BitIndex::Profile profile(const Query& q, int rpp) const { std::vector<uint32_t> o, a; touched(q, rpp, o, a); return BitIndex::profile_of(o, a); }
  void search(const Query& q, Answer& out, Stats& s) const {
    Scratch& Z = scratch(); auto &iobuf = Z.iobuf; auto &pg = Z.pg; auto &pgt = Z.pgt; auto &pgT = Z.pgT;
    Test T[MAXT], R[MAXT]; int nt = make_tests(q, T); out.room(n); out.clear(); pg.clear(); pgt.clear(); pgT.clear();
    if (no_dir) { int k = classify(lv.back()->box.data(), d, T, nt, R, false); if (k < 0) return; for (size_t v = 0; v < lv[0]->blocks; v++) leaf_scan(lv[0]->soa.p + v * lv[0]->K * leaf, v, R, k, out, s); return; }
    int top = (int)lv.size() - 1, k = classify(lv[top]->box.data(), d, T, nt, R, !dual); if (k < 0) return; if (k == 0) { out.range(0, n); return; }
    visit(top, 0, R, k, out, s); pgt.push_back((int)pgT.size());
    if (!leaf_on_disk && pk) for (size_t i = 0; i < pg.size(); i++) packed_scan(pk->data.p + (size_t)pg[i] * 4096, pg[i], pgT.data() + pgt[i], pgt[i + 1] - pgt[i], out, s);
    else if (!leaf_on_disk) for (size_t i = 0; i < pg.size(); i++) {
      if (i + 1 < pg.size()) for (int q = pgt[i + 1]; q < pgt[i + 2]; q++) { const char* a = (const char*)(lv[0]->soa.p + ((size_t)pg[i + 1] * lv[0]->K + pgT[q].corner * d + pgT[q].dim) * leaf); for (int b = 0; b < leaf * 4; b += 64) __builtin_prefetch(a + b, 0, 2); }
      leaf_scan(lv[0]->soa.p + (size_t)pg[i] * lv[0]->K * leaf, pg[i], pgT.data() + pgt[i], pgt[i + 1] - pgt[i], out, s); }
    else if (!pg.empty()) { iobuf.resize((pg.size() + 1) * 4096 + 64); char* buf = (char*)(((uintptr_t)iobuf.data() + 4095) & ~(uintptr_t)4095); src->read(pg.data(), pg.size(), buf); for (size_t i = 0; i < pg.size(); i++) if (pk) packed_scan(buf + i * 4096, pg[i], pgT.data() + pgt[i], pgt[i + 1] - pgt[i], out, s); else leaf_scan((const float*)(buf + i * 4096), pg[i], pgT.data() + pgt[i], pgt[i + 1] - pgt[i], out, s); }
  }
};
}  // namespace bb
