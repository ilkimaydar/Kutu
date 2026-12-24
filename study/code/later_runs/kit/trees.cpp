// Packed R-tree family on the shared paged tree engine.
//
//  str, hilbert, tgs   packed R-trees with exact float32 entries (references in packers.hpp)
//  atree    A-tree style: inner entries hold b-bit bounds relative to the exact MBR of the node, leaves
//           are exact. Y. Sakurai, M. Yoshikawa, S. Uemura, H. Kojima. The A-tree: An Index Structure for
//           High-Dimensional Spaces Using Relative Approximation. VLDB 2000, pp. 516-526.
//           https://www.vldb.org/conf/2000/P516.pdf  (checked in search excerpts of vldb.org and dblp)
//  crtree   CR-tree style: quantized relative MBRs in inner nodes AND leaves; objects that the
//           codes leave undecided are read from exact pages. K. Kim, S. K. Cha, K. Kwon. Optimizing
//           Multidimensional Index Trees for Main Memory Access. SIGMOD 2001, pp. 139-150.
//           https://doi.org/10.1145/375663.375679  (checked in search excerpts of dblp)
//  iqtree   in the spirit of the IQ-tree: flat directory of exact MBRs, data pages with a precision
//           chosen per page by a cost model, exact pages for refinement. S. Berchtold, C. Boehm,
//           H. V. Jagadish, H.-P. Kriegel, J. Sander. Independent Quantization: An Index Compression
//           Technique for High-Dimensional Data Spaces. ICDE 2000, pp. 577-588
//           (checked in search excerpts of dblp; DOI not checked).
// Deviations
//  - The original A-tree is dynamic; here the packing (STR, Hilbert, TGS) is a tuned parameter, which
//    makes it stronger on static data. Pointers are 4 bytes in all trees.
//  - crtree and iqtree also accept objects whose code cells lie wholly inside the window, without
//    reading the exact page (not in the papers; it only helps these methods).
//  - iqtree: designed for points and nearest neighbours; here boxes and window queries. Partition by
//    the greedy query-driven splitter; precision by dynamic programming over the split tree with
//    the cost (expected reads of the data page + expected exact pages) from the sample queries.
//    The directory is columnar, so that only constrained dimensions are read.
#include "columnar.hpp"
#include "pagedtree.hpp"

namespace boxb {
namespace {

enum Kind { K_STR, K_HIL, K_TGS, K_ATREE, K_CR };
class PackedTree : public Index {
 public:
  Kind k; PagedTree t;
  explicit PackedTree(Kind k_) : k(k_) {}
  std::string name() const override { static const char* s[] = {"str", "hilbert", "tgs", "atree", "crtree"}; return s[k]; }
  bool supports(int, size_t) const override { return true; }
  std::vector<Params> grid(int d, size_t) const override {
    std::vector<Params> g; double D = d;
    if (k == K_STR || k == K_HIL) { for (double x : {0., 1., 2., 3., 4., 6., 8., 12.}) if (x < D) g.push_back({{"g", x}}); return g; }
    if (k == K_TGS) { for (double a : {0., 0.5, 0.9}) for (double K : {8., 16.}) g.push_back({{"alpha", a}, {"K", K}}); return g; }
    double p = 2;
    for (double b : {8., 6., 5., 4., 3.}) g.push_back({{"b", b}, {"pack", p}, {"alpha", 0.5}});
    for (double b : {8., 6., 4.}) g.push_back({{"b", b}, {"pack", p}, {"alpha", 0.}});
    g.push_back({{"b", 8.}, {"pack", 0.}, {"g", std::min(3., D)}}); g.push_back({{"b", 4.}, {"pack", 0.}, {"g", std::min(3., D)}});
    g.push_back({{"b", 8.}, {"pack", 1.}, {"g", std::min(4., D)}}); g.push_back({{"b", 4.}, {"pack", 1.}, {"g", std::min(4., D)}});
    return g;
  }
  void build(const BoxSet& b, const std::vector<Query>& sample, const BuildConfig& c) override {
    int bits = k >= K_ATREE ? (int)c.params.get("b", 8) : 0, lb = k == K_CR ? bits : 0;
    size_t f = PagedTree::cap(c.page_size, b.d, bits), C = PagedTree::cap(c.page_size, b.d, lb);
    if (f < 2) { bits = 0; f = PagedTree::cap(c.page_size, b.d, 0); }
    if (C < 1) { lb = 0; C = PagedTree::cap(c.page_size, b.d, 0); }
    if (store_rule().pack && k == K_CR) { if (!bits || !lb) throw std::runtime_error("packed CR-tree needs codes"); f = (c.page_size - 8 - 8 * (size_t)b.d) * 8 / (2 * (size_t)b.d * bits); C = std::min((size_t)c.params.get("C", (double)f), PagedTree::cap(16 * c.page_size, b.d, bits)); }
    if (f < 2 || C < 1) throw std::runtime_error("page too small");
    int pack = k == K_STR ? 0 : k == K_HIL ? 1 : k == K_TGS ? 2 : (int)c.params.get("pack", 2);
    auto sc = dim_scores(b, sample, c.seed); t.set_rank(sc); Shape s; int g = (int)c.params.get("g", 0);
    {
      Packer p(b, s.ord); p.dims = dims_by_score(sc);
      if (g <= 0 || g > b.d) g = b.d;
      if (g == b.d && pack < 2) std::sort(p.dims.begin(), p.dims.end());
      if (pack < 2) p.dims.resize(g);
      if (b.n > C) {
        if (pack == 0) p.str(C, f); else if (pack == 1) p.hilbert();
        else { Extents e; e.compute(b); Splitter sp(p, sample, e, c.params.get("alpha", 0.5), (int)c.params.get("K", b.d > 8 ? 8 : 16), c.seed); sp.run(C, f); }
      }
    }
    s.pack(b.n, C, f); t.build(b, s, bits, [&](size_t) { return lb; }, c);
  }
  void query(const Query& q, ResultSink& out, Counters& c) override { t.query(q, out, c); }
  size_t bytes() const override { return t.st.bytes(); }
  size_t pinned_bytes() const override { return t.st.pinned_bytes(); }
};

class IQTree : public Index {
 public:
  PagedTree t; col::ColFile dir; col::RowMask rm; uint32_t dataOff = 0; size_t nl = 0; col::ColStats cs; std::vector<col::Cond> cd;
  std::string name() const override { return "iqtree"; }
  std::vector<Params> grid(int, size_t) const override {
    std::vector<Params> g; for (double a : {0.5, 0., 0.9}) for (double r : {1., 0.5, 2., 0.2}) g.push_back({{"alpha", a}, {"refine", r}}); return g;
  }
  static constexpr int B0[9] = {0, 8, 7, 6, 5, 4, 3, 2, 1};
  struct Leaf { uint32_t a, z; int bits; };
  struct Part {
    Splitter& sp; const BoxSet& b; const std::vector<uint32_t>& ord; size_t P; double refine, dirc, lam; std::vector<Leaf> out;
    static constexpr int NB = 9; const int* B; size_t capb[NB];
    // Cost of [a,z) as one page at the finest precision that fits.
    double page_cost(size_t N, const std::vector<uint32_t>& live, const float* l, const float* h, int& bits) {
      int i = 0; while (i < NB && capb[i] < N) i++;
      if (i == NB) return 1e300;
      bits = B[i]; double m = 0, und = 0; size_t st = std::max<size_t>(1, sp.Q.size() / 16), k = 0;
      for (size_t q = 0; q < sp.Q.size(); q += st, k++) {
        m += sp.mprob(sp.Q[q], l, h); double u = 0, pass = 1;
        if (bits) for (auto& y : sp.Q[q].w) { double w = std::max(1e-30, (double)h[y.first] - l[y.first]), e = std::max(0.0, std::min(w, (double)y.second.Lhi - y.second.Hlo)), cell = w / (1 << bits);
          u += 2 * cell / (w + e + cell); pass *= std::min(1.0, (e + 2 * cell) / w + 0.1); }
        und += std::min(1.0, u) * pass;
      }
      m *= (double)sp.Q.size() / k; und /= k;
      double hit = (live.size() + lam * m) / (1 + lam), Ce = std::max<double>(1, P / (8.0 * b.d)), x = und * N;
      return hit * (1 + refine * std::min(x, N / Ce)) + dirc;
    }
    double rec(size_t a, size_t z, std::vector<uint32_t> live) {
      std::vector<float> l, h; sp.mbr(a, z, l, h); live = sp.narrow(live, l.data(), h.data());
      size_t N = z - a, C0 = capb[0]; int bits = 0; double c1 = page_cost(N, live, l.data(), h.data(), bits);
      if (N <= C0 || (c1 < 1e299 && bits == 0)) { out.push_back({(uint32_t)a, (uint32_t)z, bits}); return c1; }
      size_t u = N <= C0 * 64 ? C0 : C0 * std::max<size_t>(1, N / C0 / 32);
      size_t c = sp.split(a, z, u, live), mark = out.size(); double c2 = rec(a, c, live) + rec(c, z, live);
      if (c1 <= c2) { out.resize(mark); out.push_back({(uint32_t)a, (uint32_t)z, bits}); return c1; }
      return c2;
    }
  };
  void build(const BoxSet& b, const std::vector<Query>& sample, const BuildConfig& c) override {
    if (PagedTree::cap(c.page_size, b.d, 0) < 1) throw std::runtime_error("page too small");
    auto sc = dim_scores(b, sample, c.seed); t.set_rank(sc); cs.build(b, c.seed); int d = b.d; Shape s; std::vector<Leaf> lv;
    PageStore& st = t.st; t.d = d; t.none = b.n == 0; st.init(c.page_size); t.ext.compute(b); if (!b.n) { st.finalize(c); return; }
    {
      Packer p(b, s.ord); p.dims = dims_by_score(sc); Extents e; e.compute(b);
      Splitter sp(p, sample, e, c.params.get("alpha", 0.5), d > 8 ? 8 : 16, c.seed);
      double nq = (double)sp.Q.size(), k = 0; for (auto& q : sp.Q) k += (double)q.w.size();
      Part pt{sp, b, s.ord, c.page_size, c.params.get("refine", 1), 0.25 * k * 8 / (double)c.page_size, 0.5, {}, B0, {}};
      for (int i = 0; i < Part::NB; i++) pt.capb[i] = PagedTree::cap(c.page_size, d, pt.B[i]);
      (void)nq; std::vector<uint32_t> live(sp.Q.size()); std::iota(live.begin(), live.end(), 0u);
      pt.rec(0, b.n, live); lv.swap(pt.out);
    }
    nl = lv.size(); dir.create(st, 2 * d, nl, LV_DIR); uint32_t base = (uint32_t)st.count(); dataOff = base;
    size_t P = c.page_size; t.Ce = P / (8 * (size_t)d); std::vector<uint32_t> eo, ptr; std::vector<float> L, H; uint32_t pos = 0;
    st.reserve(base + nl); for (size_t i = 0; i < nl; i++) st.alloc(0);
    for (size_t i = 0; i < nl; i++) {
      size_t m = lv[i].z - lv[i].a; L.resize(m * d); H.resize(m * d); ptr.resize(m); std::vector<float> a(d, FINF), z(d, -FINF);
      for (size_t k = 0; k < m; k++) { uint32_t o = s.ord[lv[i].a + k]; ptr[k] = o; for (int j = 0; j < d; j++) { float x = b.l(o)[j], y = b.h(o)[j]; L[k * d + j] = x; H[k * d + j] = y; a[j] = std::min(a[j], x); z[j] = std::max(z[j], y); } }
      t.write_page(base + (uint32_t)i, m, lv[i].bits, pos, L.data(), H.data(), ptr.data());
      if (lv[i].bits) { pos += (uint32_t)m; eo.insert(eo.end(), ptr.begin(), ptr.end()); }
      for (int j = 0; j < d; j++) { dir.put(2 * j, i, a[j]); dir.put(2 * j + 1, i, z[j]); }
    }
    t.exact0 = (uint32_t)st.count(); st.reserve(st.count() + (eo.size() + t.Ce - 1) / t.Ce);
    for (size_t i = 0; i < eo.size(); i += t.Ce) {
      float* f = (float*)st.page(st.alloc(LV_EXACT)); size_t m = std::min(t.Ce, eo.size() - i);
      for (size_t k = 0; k < m; k++) for (int j = 0; j < d; j++) { f[2 * j * t.Ce + k] = b.l(eo[i + k])[j]; f[(2 * j + 1) * t.Ce + k] = b.h(eo[i + k])[j]; }
    }
    t.tmp.resize(P + 128); t.mask.resize(P / 256 + 2); t.sure.resize(P / 256 + 2); rm.init(dir); st.finalize(c);
  }
  void query(const Query& q, ResultSink& out, Counters& c) override {
    if (!t.prepare(q)) return;
    if (!col::make_conds(t.win, cs, cd)) return;
    rm.all(dir);
    for (int o : t.od) {
      int j = t.win.dims[o]; const Win1& w = t.win.tight[o];
      if (w.Lhi < cs.mx[2 * j]) { rm.range(dir, 2 * j, -FINF, w.Lhi, c); if (rm.act.empty()) return; }
      if (w.Hlo > cs.mn[2 * j + 1]) { rm.range(dir, 2 * j + 1, w.Hlo, FINF, c); if (rm.act.empty()) return; }
    }
    t.cur.clear();
    for (uint32_t ch : rm.act) mask_each(rm.at(ch), dir.rows(ch), [&](size_t i) { t.cur.push_back(dataOff + (uint32_t)(ch * dir.cap + i)); });
    t.leaves(q, out, c);
  }
  size_t bytes() const override { return t.st.bytes() + cs.bytes(); }
  size_t pinned_bytes() const override { return t.st.pinned_bytes(); }
};
}  // namespace

std::unique_ptr<Index> make_str() { return std::make_unique<PackedTree>(K_STR); }
std::unique_ptr<Index> make_hilbert() { return std::make_unique<PackedTree>(K_HIL); }
std::unique_ptr<Index> make_tgs() { return std::make_unique<PackedTree>(K_TGS); }
std::unique_ptr<Index> make_atree() { return std::make_unique<PackedTree>(K_ATREE); }
std::unique_ptr<Index> make_crtree() { return std::make_unique<PackedTree>(K_CR); }
std::unique_ptr<Index> make_iqtree() { return std::make_unique<IQTree>(); }
}  // namespace boxb
