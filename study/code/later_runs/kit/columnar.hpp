// Shared parts of the scan, zone-map, grid and interval-index baselines: per-column statistics,
// range conditions derived from the query window, bitmask column scans and segment scans.
// Column numbering: 2*j = lows of dimension j, 2*j+1 = highs of dimension j.
#pragma once
#include "core.hpp"
#include "kernels.hpp"
#include "pagestore.hpp"

namespace boxb {
namespace col {

inline float cell(const BoxSet& b, size_t i, int c) { return c & 1 ? b.h(i)[c >> 1] : b.l(i)[c >> 1]; }

// At most `want` distinct row numbers, ascending, one per equal stride at a random position.
inline std::vector<uint32_t> sample_rows(size_t n, size_t want, uint64_t seed) {
  std::vector<uint32_t> r;
  if (n <= want) { r.resize(n); std::iota(r.begin(), r.end(), 0u); return r; }
  std::mt19937_64 g(seed); r.reserve(want);
  for (size_t i = 0; i < want; i++) {
    size_t a = (size_t)((double)n * i / want), b = std::min(n, (size_t)((double)n * (i + 1) / want));
    r.push_back((uint32_t)(a + g() % std::max<size_t>(1, b - a)));
  }
  return r;
}
inline std::vector<Query> thin(const std::vector<Query>& q, size_t want) {
  if (q.size() <= want) return q;
  std::vector<Query> r; for (size_t i = 0; i < want; i++) r.push_back(q[i * q.size() / want]);
  return r;
}

// Exact min/max and 65 sample quantiles of a set of columns: O(#columns) numbers kept in RAM.
struct ColStats {
  static constexpr int K = 65;
  std::vector<float> mn, mx, q;
  void init(int cols) { mn.assign(cols, FINF); mx.assign(cols, -FINF); q.assign((size_t)cols * K, 0.f); }
  void see(int c, float v) { if (v < mn[c]) mn[c] = v; if (v > mx[c]) mx[c] = v; }
  void quantiles(int c, std::vector<float>& s) {
    if (s.empty()) return;
    std::sort(s.begin(), s.end());
    for (int k = 0; k < K; k++) q[(size_t)c * K + k] = s[(s.size() - 1) * k / (K - 1)];
  }
  void build(const BoxSet& b, uint64_t seed) {
    init(2 * b.d);
    for (size_t i = 0; i < b.n; i++) for (int j = 0; j < b.d; j++) { see(2 * j, b.l(i)[j]); see(2 * j + 1, b.h(i)[j]); }
    auto rows = sample_rows(b.n, 16384, seed); std::vector<float> s(rows.size());
    for (int c = 0; c < 2 * b.d; c++) { for (size_t i = 0; i < rows.size(); i++) s[i] = cell(b, rows[i], c); quantiles(c, s); }
  }
  double below(int c, float x, bool incl) const {      // fraction < x (or <= x)
    const float* a = q.data() + (size_t)c * K;
    int k = (int)((incl ? std::upper_bound(a, a + K, x) : std::lower_bound(a, a + K, x)) - a);
    if (k == 0) return 0;
    if (k == K) return 1;
    return (k - 1 + ((double)x - a[k - 1]) / ((double)a[k] - a[k - 1])) / (K - 1);
  }
  double sel(int c, float lo, float hi) const { return std::max(1e-6, below(c, hi, true) - below(c, lo, false)); }
  size_t bytes() const { return (mn.size() + mx.size() + q.size()) * sizeof(float); }
};

// One range condition lo <= column value <= hi. [lo,hi] is the tight (necessary) range and lies in
// [blo,bhi], the base range; all conditions of a query together are equivalent to its predicate.
struct Cond { int c; float lo, hi, blo, bhi; double sel; };

// False = provably empty. Conditions that every stored value fulfils are left out.
inline bool make_conds(const Window& w, const ColStats& st, std::vector<Cond>& out) {
  out.clear();
  for (size_t i = 0; i < w.dims.size(); i++) {
    const Win1 &b = w.base[i], &t = w.tight[i];
    for (int s = 0; s < 2; s++) {
      Cond k{2 * w.dims[i] + s, s ? t.Hlo : t.Llo, s ? t.Hhi : t.Lhi, s ? b.Hlo : b.Llo, s ? b.Hhi : b.Lhi, 1.0};
      float mn = st.mn[k.c], mx = st.mx[k.c];
      if (k.lo > mx || k.hi < mn) return false;
      if (k.blo <= mn && k.bhi >= mx) continue;
      k.sel = st.sel(k.c, k.lo, k.hi); out.push_back(k);
    }
  }
  std::sort(out.begin(), out.end(), [](const Cond& a, const Cond& b) { return a.sel < b.sel; });
  return true;
}

inline void and_rng(const float* a, size_t m, float lo, float hi, uint64_t* w) {
  if (lo == -FINF) and1<LE>(a, m, hi, w);
  else if (hi == FINF) and1<GE>(a, m, lo, w);
  else and2<GE, LE>(a, a, m, lo, hi, w);
}
inline void set_range(uint64_t* w, size_t a, size_t b) {      // bits [a,b), a < b
  size_t i = a / 64, j = (b - 1) / 64; uint64_t f = ~0ULL << (a % 64), l = ~0ULL >> (63 - (b - 1) % 64);
  if (i == j) { w[i] |= f & l; return; }
  w[i] |= f; for (size_t k = i + 1; k < j; k++) w[k] = ~0ULL;
  w[j] |= l;
}

// Columns of 4-byte values, each a run of consecutive pages; "chunk" = the rows of one page.
struct ColFile {
  PageStore* st = nullptr; uint32_t first = 0; size_t n = 0, cap = 1, nch = 0; int cols = 0;
  void create(PageStore& s, int cols_, size_t n_, int level) {
    st = &s; n = n_; cols = cols_; cap = s.page_size() / 4 / 64 * 64; nch = (n + cap - 1) / cap; first = (uint32_t)s.count();
    for (size_t i = 0; i < nch * cols; i++) s.alloc(level);
  }
  static size_t pages(size_t P, size_t cols, size_t n) { size_t c = P / 4 / 64 * 64; return cols * ((n + c - 1) / c); }
  uint32_t page(int c, size_t ch) const { return first + (uint32_t)((size_t)c * nch + ch); }
  template <class T> void put(int c, size_t i, T v) { memcpy(st->page(page(c, i / cap)) + i % cap * 4, &v, 4); }
  size_t rows(size_t ch) const { return std::min(cap, n - ch * cap); }
};

// Packed lengths of the pages of a ColFile (pagestore.hpp). kind 0: values of boxes, columns 2j and 2j + 1, then the identifiers, which take no place; 1: bounds of groups, columns 4j .. 4j + 3; 2: codes of one byte.
// Pieces lie one after the other in their column and may cross the end of a page, as in our own columns; 12 bytes of memory say where a piece begins, its form and its smallest value.
inline void pack_columns(PageStore& st, const ColFile& f, int kind, int d) {
  if (!store_rule().pack) return;
  const size_t w = kind == 2 ? 1 : 4; std::vector<int64_t> z;
  for (int c = 0; c < f.cols; c++) {
    if (kind == 0 && c == 2 * d) { for (size_t ch = 0; ch < f.nch; ch++) st.set_len(f.page(c, ch), 0, true); continue; }
    const int j = kind == 1 ? c / 4 : c / 2, o = kind == 1 ? (c % 4 >= 2 ? c - 2 : -1) : (c & 1 ? c - 1 : -1); bool same = o >= 0;
    for (size_t ch = 0; ch < f.nch && same; ch++) same = !memcmp(st.page(f.page(c, ch)), st.page(f.page(o, ch)), f.rows(ch) * w);
    for (size_t ch = 0; ch < f.nch; ch++) {
      const uint32_t id = f.page(c, ch); if (same) { st.twin(id, f.page(o, ch)); continue; }
      const size_t m = f.rows(ch); z.resize(m); const uint8_t* p = st.page(id);
      if (kind == 2) for (size_t i = 0; i < m; i++) z[i] = p[i]; else { const float* v = (const float*)p; const bool wh = store_rule().whole[j]; for (size_t i = 0; i < m; i++) z[i] = std::isinf(v[i]) ? (v[i] > 0 ? (int64_t)1 << 31 : -((int64_t)1 << 31)) : PageStore::image(v[i], wh); }
      st.set_len(id, PageStore::column_bytes(z, w), true); st.in_memory(12);
    }
  }
}

// Bitmask over the rows of a ColFile; only the words of the active chunks are valid.
struct RowMask {
  std::vector<uint64_t> w; std::vector<uint32_t> act, ids; size_t wpc = 1;
  void init(const ColFile& f) { wpc = f.cap / 64; w.assign(f.nch * wpc, 0); }
  uint64_t* at(size_t ch) { return w.data() + ch * wpc; }
  void all(const ColFile& f) {
    act.resize(f.nch); std::iota(act.begin(), act.end(), 0u);
    for (size_t c = 0; c < f.nch; c++) mask_ones(at(c), f.rows(c));
  }
  void add_range(const ColFile& f, size_t a, size_t b) {       // ranges must come in ascending order
    while (a < b) {
      size_t ch = a / f.cap, e = std::min(b, (ch + 1) * f.cap);
      if (act.empty() || act.back() != ch) { act.push_back((uint32_t)ch); std::fill(at(ch), at(ch) + wpc, 0ULL); }
      set_range(at(ch), a - ch * f.cap, e - ch * f.cap); a = e;
    }
  }
  // Read column c for the active chunks; g(values, rows, mask words); drop chunks that become empty.
  template <class G> void scan(const ColFile& f, int c, Counters& ct, G&& g) {
    ids.resize(act.size()); uint32_t b = f.page(c, 0); size_t k = 0;
    for (size_t i = 0; i < act.size(); i++) ids[i] = b + act[i];
    f.st->read(ids.data(), ids.size(), ct, [&](uint32_t id, const uint8_t* p) {
      uint32_t ch = id - b; size_t m = f.rows(ch); uint64_t* x = at(ch);
      g(p, m, x); if (mask_any(x, m)) act[k++] = ch;
    });
    act.resize(k);
  }
  void range(const ColFile& f, int c, float lo, float hi, Counters& ct) {
    scan(f, c, ct, [&](const uint8_t* p, size_t m, uint64_t* x) { and_rng((const float*)p, m, lo, hi, x); });
  }
};

// Entries (box + id) as SoA pages: lo_0[cap] hi_0[cap] lo_1[cap] ... id[cap].
struct PaxShape {
  int d = 1; size_t cap = 1, head = 0;
  void init(size_t P, int d_, size_t head_) {
    d = d_; head = head_; cap = (P - head) / (8 * (size_t)d + 4);
    if (P < head + 8 * (size_t)d + 4) throw std::runtime_error("page too small for one box");
  }
  const float* column(const uint8_t* p, int c) const { return (const float*)(p + head) + (size_t)c * cap; }
  const uint32_t* id(const uint8_t* p) const { return (const uint32_t*)(p + head) + 2 * (size_t)d * cap; }
  void put(uint8_t* p, size_t s, const float* l, const float* h, uint32_t id) const {
    float* f = (float*)(p + head) + s;
    for (int j = 0; j < d; j++) { f[2 * (size_t)j * cap] = l[j]; f[(2 * (size_t)j + 1) * cap] = h[j]; }
    memcpy(f + 2 * (size_t)d * cap, &id, 4);
  }
  // Test slots [s,e) against the conditions whose bit in `skip` is not set; emit the ids.
  void test(const uint8_t* p, size_t s, size_t e, const std::vector<Cond>& cs, const uint32_t* bit, uint32_t skip, ResultSink& out, Counters& ct) const {
    uint64_t w[(65536 / 12 + 63) / 64]; size_t m = e - s; const uint32_t* v = id(p) + s; bool full = true;
    ct.tested += m;
    for (size_t i = 0; i < cs.size(); i++) {
      if (bit && (bit[i] & skip)) continue;
      if (full) { mask_ones(w, m); full = false; }
      and_rng(column(p, cs[i].c) + s, m, cs[i].lo, cs[i].hi, w);
      if (!mask_any(w, m)) return;
    }
    if (full) { out.ids.insert(out.ids.end(), v, v + m); ct.results += m; return; }
    mask_each(w, m, [&](size_t k) { out.add(v[k]); ct.results++; });
  }
};

// Sequence of entries plus a paged directory of offsets into it. Entries lie in SoA pages holding all
// columns, or (cols = true) in one page run per column, so that only tested columns are read.
struct Seg { uint32_t b, e, skip; };
struct SegFile {
  PageStore* st = nullptr; PaxShape px; uint32_t dir0 = 0, data0 = 0; size_t dcap = 1;
  bool cols = false; ColFile cf; RowMask rm; std::vector<uint32_t> ids;
  // off[0..cells]: offsets, off[cells] = number of entries
  void create(PageStore& s, int d, const std::vector<uint32_t>& off, bool cols_ = false) {
    st = &s; size_t P = s.page_size(); px.init(P, d, 0); dcap = P / 4; cols = cols_;
    size_t nd = (off.size() + dcap - 1) / dcap, np = cols ? ColFile::pages(P, 2 * (size_t)d + 1, off.back()) : ((size_t)off.back() + px.cap - 1) / px.cap;
    s.reserve(nd + np); dir0 = 0; data0 = (uint32_t)nd;
    for (size_t i = 0; i < nd; i++) { uint32_t g = s.alloc(LV_DIR); memcpy(s.page(g), off.data() + i * dcap, std::min(dcap, off.size() - i * dcap) * 4); }
    if (cols) { cf.create(s, 2 * d + 1, off.back(), 0); rm.init(cf); }
    else for (size_t i = 0; i < np; i++) s.alloc(0);
  }
  void put(uint32_t pos, const float* l, const float* h, uint32_t id) {
    if (cols) { for (int j = 0; j < px.d; j++) { cf.put(2 * j, pos, l[j]); cf.put(2 * j + 1, pos, h[j]); } cf.put(2 * px.d, pos, id); return; }
    px.put(st->page(data0 + pos / (uint32_t)px.cap), pos % px.cap, l, h, id);
  }
  // val[i] = off[idx[i]]; idx non-decreasing
  void fetch(const std::vector<uint32_t>& idx, std::vector<uint32_t>& val, Counters& ct) {
    val.resize(idx.size()); ids.clear();
    for (uint32_t x : idx) { uint32_t g = dir0 + x / (uint32_t)dcap; if (ids.empty() || ids.back() != g) ids.push_back(g); }
    size_t i = 0;
    st->read(ids.data(), ids.size(), ct, [&](uint32_t g, const uint8_t* p) {
      uint32_t base = (uint32_t)((g - dir0) * dcap); const uint32_t* v = (const uint32_t*)p;
      for (; i < idx.size() && idx[i] - base < dcap; i++) val[i] = v[idx[i] - base];
    });
  }
  static void add(std::vector<Seg>& s, uint32_t b, uint32_t e, uint32_t skip) {
    if (b >= e) return;
    if (!s.empty() && s.back().e == b && s.back().skip == skip) s.back().e = e; else s.push_back({b, e, skip});
  }
  // Column layout: a condition is dropped if no segment needs it, else tested on all rows.
  void run_cols(const std::vector<Seg>& segs, std::vector<Cond> cs, const uint32_t* bit, ResultSink& out, Counters& ct) {
    uint32_t all = ~0u; size_t rows = 0; rm.act.clear();
    for (const Seg& s : segs) { all &= s.skip; rows += s.e - s.b; rm.add_range(cf, s.b, s.e); }
    if (!rows) return;
    ct.tested += rows;
    for (size_t i = 0; i < cs.size(); i++) if (bit[i]) cs[i].sel = bit[i] & all ? 2.0 : std::min(1.0, cs[i].sel * (double)cf.n / (double)rows);
    std::sort(cs.begin(), cs.end(), [](const Cond& a, const Cond& b) { return a.sel < b.sel; });
    for (auto& k : cs) { if (k.sel > 1.5) break; rm.range(cf, k.c, k.lo, k.hi, ct); if (rm.act.empty()) return; }
    size_t before = out.ids.size();
    rm.scan(cf, 2 * px.d, ct, [&](const uint8_t* p, size_t m, uint64_t* x) { const uint32_t* v = (const uint32_t*)p; mask_each(x, m, [&](size_t i) { out.add(v[i]); }); });
    ct.results += out.ids.size() - before;
  }
  void run(const std::vector<Seg>& segs, const std::vector<Cond>& cs, const uint32_t* bit, ResultSink& out, Counters& ct) {
    if (cols) return run_cols(segs, cs, bit, out, ct);
    ids.clear(); uint32_t cap = (uint32_t)px.cap;
    for (const Seg& s : segs) for (uint32_t g = data0 + s.b / cap, l = data0 + (s.e - 1) / cap; g <= l; g++)
      if (ids.empty() || ids.back() != g) ids.push_back(g);
    size_t i = 0;
    st->read(ids.data(), ids.size(), ct, [&](uint32_t g, const uint8_t* p) {
      uint32_t a = (g - data0) * cap, z = a + cap;
      while (i < segs.size() && segs[i].e <= a) i++;
      for (size_t k = i; k < segs.size() && segs[k].b < z; k++)
        px.test(p, std::max(segs[k].b, a) - a, std::min(segs[k].e, z) - a, cs, bit, segs[k].skip, out, ct);
    });
  }
};

// Monotone map from floats to cells 0..M-1: piecewise linear between at most 1024 knots.
// Linear (one piece) or equi-depth (knots = sample quantiles).
struct Mapper {
  std::vector<float> e; std::vector<double> q, s; std::vector<int64_t> base; int64_t M = 1; double z = 0;
  void knots(std::vector<float>& v, bool depth) {             // v: sample values incl. the extremes
    e.clear(); q.clear(); if (v.empty()) v.push_back(0);
    std::sort(v.begin(), v.end()); z = v.back(); size_t K = depth ? std::min<size_t>(1024, v.size()) : 1;
    for (size_t k = 0; k < K; k++) {
      size_t i = k * v.size() / K; float x = v[i];
      if (e.empty() || x > e.back()) { e.push_back(x); q.push_back(e.size() == 1 ? 0.0 : (double)i / v.size()); }
    }
    size_t f = 1; while (f < e.size()) f *= 2;
    e.resize(f, FINF); q.resize(f, 1.0);
  }
  void resize(int64_t m) {
    M = std::max<int64_t>(1, m); size_t K = e.size(); base.assign(K + 1, M); s.assign(K, 0);
    for (size_t k = 0; k < K; k++) if (e[k] < FINF) base[k] = std::min<int64_t>(M - 1, (int64_t)(q[k] * M));
    for (size_t k = 0; k < K; k++) {
      double to = k + 1 < K && e[k + 1] < FINF ? e[k + 1] : z, len = to - e[k];
      if (e[k] < FINF && len > 0) s[k] = (double)(base[k + 1] - base[k]) / len;
    }
  }
  int64_t operator()(float x) const {
    size_t k = 0;
    for (size_t h = e.size() / 2; h; h /= 2) k += (e[k + h] <= x) * h;
    if (k && !(e[k] < FINF)) k = (size_t)(std::lower_bound(e.begin(), e.end(), FINF) - e.begin()) - 1;
    int64_t w = base[k + 1] - base[k] - 1; double t = ((double)x - e[k]) * s[k];
    return base[k] + (w <= 0 || !(t > 0) ? 0 : t >= (double)w ? w : (int64_t)t);
  }
  size_t bytes() const { return e.size() * 28 + 8; }
};

// How well each dimension alone prunes: mean fraction of blocks (of a row sample sorted by the low,
// high or centre) that the sample queries still touch. order = dimensions, best first.
struct DimRank {
  std::vector<double> cost; std::vector<int> key, order;      // key: 0 low, 1 high, 2 centre
  static double keyval(const BoxSet& b, size_t i, int j, int k) { return k == 0 ? b.l(i)[j] : k == 1 ? b.h(i)[j] : ((double)b.l(i)[j] + b.h(i)[j]) * 0.5; }
  void build(const BoxSet& b, const std::vector<Query>& sample, const Extents& ext, uint64_t seed) {
    int d = b.d; cost.assign(d, 1.0); key.assign(d, 2); order.resize(d); std::iota(order.begin(), order.end(), 0);
    auto qs = thin(sample, 256); auto rows = sample_rows(b.n, 16384, seed + 1);
    if (qs.empty() || rows.empty()) return;
    std::vector<std::vector<Win1>> need(d); Window w;
    for (auto& q : qs) { make_window(q, ext, w); for (size_t i = 0; i < w.dims.size(); i++) need[w.dims[i]].push_back(w.empty ? Win1{FINF, -FINF, FINF, -FINF} : w.base[i]); }
    size_t G = std::max<size_t>(1, std::min<size_t>(64, rows.size() / 16)); std::vector<std::pair<double, uint32_t>> o(rows.size());
    for (int j = 0; j < d; j++) {
      if (need[j].empty()) continue;
      double best = 1e300;
      for (int k : {2, 0, 1}) {
        for (size_t i = 0; i < rows.size(); i++) o[i] = {keyval(b, rows[i], j, k), rows[i]};
        std::sort(o.begin(), o.end());
        double hit = 0; size_t nb = 0;
        for (size_t a = 0; a < o.size(); a += G, nb++) {
          float z[4] = {FINF, -FINF, FINF, -FINF};
          for (size_t i = a; i < std::min(o.size(), a + G); i++) {
            float l = b.l(o[i].second)[j], h = b.h(o[i].second)[j];
            z[0] = std::min(z[0], l); z[1] = std::max(z[1], l); z[2] = std::min(z[2], h); z[3] = std::max(z[3], h);
          }
          for (auto& x : need[j]) hit += z[0] <= x.Lhi && z[1] >= x.Llo && z[2] <= x.Hhi && z[3] >= x.Hlo;
        }
        double c = (hit / nb + (double)(qs.size() - need[j].size())) / qs.size();
        if (c < best - 1e-9) { best = c; key[j] = k; }
      }
      cost[j] = best;
    }
    std::stable_sort(order.begin(), order.end(), [&](int x, int y) { return cost[x] < cost[y]; });
  }
};

}  // namespace col
}  // namespace boxb
