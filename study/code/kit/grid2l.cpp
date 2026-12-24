// Two-layer grid: boxes are replicated to every tile they overlap; inside a tile they are divided
// into classes by the dimensions in which they start before the tile. A query visits, per tile, only
// the classes that cannot have been seen in an earlier tile, so no duplicate is ever produced.
//
// Reference
//  D. Tsitsigkos, P. Bouros, K. Lampropoulos, N. Mamoulis, M. Terrovitis. Two-layer Space-oriented
//    Partitioning for Non-point Data. IEEE Trans. on Knowledge and Data Engineering 36(3), 2024.
//    https://arxiv.org/abs/2307.09256  (title, authors, venue checked in the arXiv search excerpt; volume, number
//    from an excerpt of github.com/dTsitsigkos/two-layer; year and page numbers unverified)
//  Earlier version: A Two-layer Partitioning for Non-point Spatial Data. ICDE 2021, pp. 1787-1798.
//    https://www.cs.uoi.gr/~nikos/2layerICDE21.pdf  (checked in search-index excerpts of the author's page and dblp)
// Deviations
//  - g in {1,2,3} grid dimensions picked by sample cost, hence 2^g classes (paper: 2 and 4 classes,
//    A-D); the other dimensions are filtered inside the tiles.
//  - Besides INTERSECTS: CONTAINED_BY and EQUALS visit only the class of boxes that start in the tile;
//    CONTAINS visits all classes of the single tile holding the query's low corner. A dimension
//    that is not constrained visits all tiles, class "starts here" only.
//  - Comparisons implied by the tile position are skipped as in the manuscript; its further sorted
//    decomposition of classes (2-layer+) is not implemented, SIMD tests are used instead.
//  - Entries are stored in (tile, class) order in shared SoA pages; the directory is an array of
//    offsets in pages. The grid can be uniform (paper) or equi-depth ("eq" = 1) per dimension.
//  - The grid is coarsened by 1/4, in the dimension with most replication, until there are at most
//    rep * n entries (rep <= 4).
#include "columnar.hpp"

namespace boxb {
using namespace col;
namespace {

class Grid2L : public Index {
 public:
  std::string name() const override { return "grid2l"; }
  bool supports(int d, size_t) const override { return d <= 4; }
  std::vector<Params> grid(int d, size_t) const override {
    std::vector<Params> r; int m = std::min(d, 2);
    auto add = [&](int g, double occ, double rep, int eq) { r.push_back({{"g", (double)g}, {"occ", occ}, {"rep", rep}, {"eq", (double)eq}}); };
    for (int eq : {1, 0}) { add(m, 32, 2, eq); add(m, 8, 4, eq); add(m, 128, 1.4, eq); }   // occ: rows per tile; rep: most entries per row
    if (d >= 3) { add(3, 32, 2, 1); add(3, 8, 4, 1); add(3, 128, 1.4, 1); add(3, 32, 2, 0); }
    if (d >= 2) { add(1, 32, 2, 1); add(1, 128, 1.4, 1); }
    return r;
  }
  void build(const BoxSet& b, const std::vector<Query>& sample, const BuildConfig& cfg) override {
    size_t n = n_ = b.n; int d = b.d; st_.reset(new PageStore); st_->init(cfg.page_size); ext_.compute(b); cs_.build(b, cfg.seed);
    if (!n) { st_->finalize(cfg); return; }
    DimRank rk; rk.build(b, sample, ext_, cfg.seed);
    g_ = std::max(1, std::min({3, d, (int)cfg.params.get("g", std::min(d, 2))})); bool eq = cfg.params.get("eq", 1) != 0;
    double T = std::min(67108864.0, std::max(1.0, (double)n / std::max(1.0, cfg.params.get("occ", 32))));
    auto rows = sample_rows(n, 65536, cfg.seed + 5); std::vector<float> v; int64_t M[3] = {1, 1, 1};
    for (int a = 0; a < g_; a++) {
      int j = gd_[a] = rk.order[a]; v.clear();
      for (uint32_t r : rows) { v.push_back(b.l(r)[j]); v.push_back(b.h(r)[j]); }
      v.push_back(cs_.mn[2 * j]); v.push_back(cs_.mx[2 * j + 1]);
      mp_[a].knots(v, eq); M[a] = std::max<int64_t>(1, (int64_t)std::floor(std::pow(T, 1.0 / g_) + 1e-9)); mp_[a].resize(M[a]);
    }
    double rep = std::min(4.0, std::max(1.0, cfg.params.get("rep", 2)));
    for (bool full = n <= rows.size();;) {                     // coarsen on the sample, then check on all rows
      double tot = 0, span[3] = {0, 0, 0}; size_t N = full ? n : rows.size();
      for (size_t i = 0; i < N; i++) {
        size_t r = full ? i : rows[i]; double p = 1;
        for (int a = 0; a < g_; a++) { double s = (double)(mp_[a](b.h(r)[gd_[a]]) - mp_[a](b.l(r)[gd_[a]]) + 1); p *= s; span[a] += s; }
        tot += p;
      }
      if (tot <= rep * (double)N) { if (full) break; full = true; continue; }
      int w = 0; for (int a = 1; a < g_; a++) if (span[a] > span[w]) w = a;
      M[w] = std::max<int64_t>(1, M[w] * 3 / 4); mp_[w].resize(M[w]);
    }
    uint32_t C = 1u << g_; size_t tiles = 1; for (int a = 0; a < g_; a++) tiles *= (size_t)M[a];
    std::vector<uint32_t> off(tiles * C + 1, 0);
    each(b, [&](size_t, size_t cell) { off[cell + 1]++; });
    for (size_t i = 1; i < off.size(); i++) off[i] += off[i - 1];
    sf_.create(*st_, d, off);
    each(b, [&](size_t i, size_t cell) { sf_.put(off[cell]++, b.l(i), b.h(i), (uint32_t)i); });
    st_->finalize(cfg);
  }
  void query(const Query& q, ResultSink& out, Counters& ct) override {
    if (!n_) return;
    make_window(q, ext_, w_); if (w_.empty || !make_conds(w_, cs_, k_)) return;
    bit_.assign(k_.size(), 0); int64_t u[3] = {0, 0, 0}, v[3] = {0, 0, 0}, t[3]; enum { START, INTER, STAB } mode[3] = {START, START, START}; bool con[3] = {false, false, false};
    for (int a = 0; a < g_; a++) {
      v[a] = mp_[a].M - 1;
      for (size_t i = 0; i < k_.size(); i++) if (k_[i].c / 2 == gd_[a]) bit_[i] = 1u << (2 * a + (k_[i].c & 1));
      size_t i = (size_t)(std::lower_bound(w_.dims.begin(), w_.dims.end(), (uint16_t)gd_[a]) - w_.dims.begin());
      if (i == w_.dims.size() || w_.dims[i] != gd_[a]) continue;
      const Win1& x = w_.tight[i]; con[a] = true;
      if (q.pred == INTERSECTS) { mode[a] = INTER; u[a] = mp_[a](x.Hlo); v[a] = mp_[a](x.Lhi); }
      else if (q.pred == CONTAINS) { mode[a] = STAB; u[a] = v[a] = mp_[a](x.Lhi); }
      else { u[a] = mp_[a](x.Llo); v[a] = mp_[a](x.Lhi); }
    }
    uint32_t C = 1u << g_; idx_.clear(); skip_.clear();
    for (int a = 0; a < 3; a++) t[a] = u[a];
    for (;;) {
      uint32_t ok = 0, s0 = 0; size_t cell = 0;                // ok: classes "starts before" still allowed
      for (int a = 0; a < g_; a++) {
        cell = cell * (size_t)mp_[a].M + (size_t)t[a];
        if (mode[a] == STAB || (mode[a] == INTER && t[a] == u[a])) ok |= 1u << a;
        if (mode[a] == INTER) { if (t[a] < v[a]) s0 |= 1u << (2 * a); if (t[a] > u[a]) s0 |= 2u << (2 * a); }
        if (mode[a] == START && con[a] && t[a] > u[a]) s0 |= 1u << (2 * a);
      }
      for (uint32_t c = 0; c < C; c++) {
        if (c & ~ok) continue;
        uint32_t s = s0; for (int a = 0; a < g_; a++) if (c >> a & 1) s |= 1u << (2 * a);
        idx_.push_back((uint32_t)(cell * C + c)); idx_.push_back((uint32_t)(cell * C + c + 1)); skip_.push_back(s);
      }
      int a = g_ - 1; while (a >= 0 && t[a] == v[a]) { t[a] = u[a]; a--; }
      if (a < 0) break;
      t[a]++;
    }
    sf_.fetch(idx_, val_, ct); segs_.clear();
    uint32_t used = 0; for (uint32_t x : bit_) used |= x;      // flags without a condition do not split runs
    for (size_t i = 0; i < skip_.size(); i++) SegFile::add(segs_, val_[2 * i], val_[2 * i + 1], skip_[i] & used);
    sf_.run(segs_, k_, bit_.data(), out, ct);
  }
  size_t bytes() const override { if (!st_) return 0; size_t s = st_->bytes() + cs_.bytes(); if (n_) for (int a = 0; a < g_; a++) s += mp_[a].bytes(); return s; }
  size_t pinned_bytes() const override { return st_ ? st_->pinned_bytes() : 0; }
 private:
  template <class F> void each(const BoxSet& b, F&& f) const {  // all (row, tile * classes + class)
    for (size_t i = 0; i < b.n; i++) {
      int64_t s[3] = {0, 0, 0}, e[3] = {0, 0, 0}, m[3] = {1, 1, 1};
      for (int a = 0; a < g_; a++) { int k = 3 - g_ + a; s[k] = mp_[a](b.l(i)[gd_[a]]); e[k] = mp_[a](b.h(i)[gd_[a]]); m[k] = mp_[a].M; }
      for (int64_t x = s[0]; x <= e[0]; x++) for (int64_t y = s[1]; y <= e[1]; y++) for (int64_t z = s[2]; z <= e[2]; z++) {
        unsigned c = (unsigned)(x > s[0]) | (unsigned)(y > s[1]) << 1 | (unsigned)(z > s[2]) << 2;
        f(i, ((size_t)((x * m[1] + y) * m[2] + z) << g_) + (c >> (3 - g_)));
      }
    }
  }
  std::unique_ptr<PageStore> st_; SegFile sf_; ColStats cs_; Extents ext_; Window w_; std::vector<Cond> k_; Mapper mp_[3];
  std::vector<uint32_t> bit_, idx_, val_, skip_; std::vector<Seg> segs_; size_t n_ = 0; int g_ = 1, gd_[3] = {0, 0, 0};
};

}  // namespace
std::unique_ptr<Index> make_grid2l() { return std::unique_ptr<Index>(new Grid2L); }
}  // namespace boxb
