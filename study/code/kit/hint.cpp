// HINT^m: hierarchical interval index on one dimension. Level l divides the domain into 2^l
// partitions; an interval goes to the at most two partitions per level that cover it exactly, as an
// original (it starts in the partition) or a replica, each split into "ends inside" / "ends after".
//
// Reference
//  G. Christodoulou, P. Bouros, N. Mamoulis. HINT: A Hierarchical Index for Intervals in Main Memory.
//    SIGMOD 2022, pp. 1257-1270. https://arxiv.org/abs/2104.10939  (checked in search-index excerpts of arXiv, the
//    authors' pages and the reference list of the VLDB Journal follow-up)
// Deviations
//  - Boxes: the dimension is picked by sample cost; full boxes are stored inline with every entry
//    and the other dimensions are filtered with SIMD.
//  - As in the manuscript, each level keeps one table per subdivision (O_in, O_aft, R_in, R_aft) with
//    offsets, and comparisons are skipped by position (compfirst / complast). Entries inside a
//    partition are not sorted, and empty partitions are not linked; both only matter for
//    comparisons, which are vectorized here.
//  - "pax" = 1 packs whole entries into SoA pages; "pax" = 0 keeps one page run per column, so a query
//    reads only the columns it tests (better when d is large and k small).
//  - Tables and offsets lie in pages. "eq" = 1 maps values to cells by equi-depth instead of linearly.
//  - Besides overlap: CONTAINED_BY reads originals only; CONTAINS reads the partitions holding the
//    query's low end (each interval has exactly one there); EQUALS reads the one partition where such
//    an interval has its original; an unconstrained dimension reads all originals.
//  - m is lowered until there are at most rep * n entries (rep <= 4), since every entry is a full box.
#include "columnar.hpp"

namespace boxb {
using namespace col;
namespace {

class Hint : public Index {
 public:
  std::string name() const override { return "hint"; }
  std::vector<Params> grid(int d, size_t) const override {
    std::vector<Params> r;
    const double occ[4] = {32, 8, 128, 512}, rep[4] = {2, 4, 1.5, 1.2};   // occ: rows per cell; rep: most entries per row
    auto add = [&](int k, int i, int eq, int pax) { if (k < d) r.push_back({{"rank", (double)k}, {"occ", occ[i]}, {"rep", rep[i]}, {"eq", (double)eq}, {"pax", (double)pax}}); };
    int p = d <= 4;                                            // the layout likely to win gets most of the settings
    for (int i = 0; i < 4; i++) add(0, i, 1, p);
    for (int i = 0; i < 3; i++) add(0, i, 0, p);
    add(1, 0, 1, p); add(1, 1, 1, p); add(1, 0, 0, p); add(0, 0, 1, !p); add(0, 2, 1, !p);
    return r;
  }
  void build(const BoxSet& b, const std::vector<Query>& sample, const BuildConfig& cfg) override {
    size_t n = n_ = b.n; int d = b.d; st_.reset(new PageStore); st_->init(cfg.page_size); ext_.compute(b); cs_.build(b, cfg.seed);
    if (!n) { st_->finalize(cfg); return; }
    DimRank rk; rk.build(b, sample, ext_, cfg.seed);
    int j = j_ = rk.order[std::max(0, std::min(d - 1, (int)cfg.params.get("rank", 0)))];
    auto rows = sample_rows(n, 65536, cfg.seed + 5); std::vector<float> v;
    for (uint32_t r : rows) { v.push_back(b.l(r)[j]); v.push_back(b.h(r)[j]); }
    v.push_back(cs_.mn[2 * j]); v.push_back(cs_.mx[2 * j + 1]);
    mp_.knots(v, cfg.params.get("eq", 1) != 0);
    double cells = (double)n / std::max(1.0, cfg.params.get("occ", 32)); m_ = 0; while (m_ < 24 && (double)(1LL << m_) < cells) m_++;
    std::vector<uint32_t> off; size_t most = (size_t)(std::min(4.0, std::max(1.0, cfg.params.get("rep", 2))) * (double)n);
    for (;; m_--) {                                            // m = 0 stores every box once
      mp_.resize(1LL << m_); off.assign(((size_t)8 << m_) - 4 + 1, 0); size_t tot = 0;
      for (size_t i = 0; i < n; i++) { place(mp_(b.l(i)[j]), mp_(b.h(i)[j]), [&](size_t c) { off[c + 1]++; tot++; }); if (tot > most) break; }
      if (tot <= most) break;
    }
    for (size_t i = 1; i < off.size(); i++) off[i] += off[i - 1];
    sf_.create(*st_, d, off, cfg.params.get("pax", d <= 4) == 0);
    for (size_t i = 0; i < n; i++) place(mp_(b.l(i)[j]), mp_(b.h(i)[j]), [&](size_t c) { sf_.put(off[c]++, b.l(i), b.h(i), (uint32_t)i); });
    st_->finalize(cfg);
  }
  void query(const Query& q, ResultSink& out, Counters& ct) override {
    if (!n_) return;
    make_window(q, ext_, w_); if (w_.empty || !make_conds(w_, cs_, k_)) return;
    bit_.assign(k_.size(), 0); for (size_t i = 0; i < k_.size(); i++) if (k_[i].c / 2 == j_) bit_[i] = k_[i].c & 1 ? SHI : SLO;
    idx_.clear(); skip_.clear();
    size_t i = (size_t)(std::lower_bound(w_.dims.begin(), w_.dims.end(), (uint16_t)j_) - w_.dims.begin());
    if (i == w_.dims.size() || w_.dims[i] != j_) {
      for (int l = 0; l <= m_; l++) { run(l, OIN, 0, (1LL << l) - 1, 0); run(l, OAFT, 0, (1LL << l) - 1, 0); }
    } else {
      const Win1& x = w_.tight[i];
      switch (q.pred) {
        case INTERSECTS: {
          int64_t a = mp_(x.Hlo), z = mp_(x.Lhi); bool cf[32], cl[32], f1 = true, l1 = true;
          for (int l = m_; l >= 0; l--) {                      // comparisons still needed at level l
            cf[l] = f1; cl[l] = l1; int64_t f = a >> (m_ - l), e = z >> (m_ - l);
            if (!(f & 1)) f1 = false;
            if (e & 1) l1 = false;
          }
          for (int l = 0; l <= m_; l++) {
            int64_t f = a >> (m_ - l), e = z >> (m_ - l); uint32_t lo = cl[l] ? 0u : SLO, hi = cf[l] ? 0u : SHI;
            for (int s : {OIN, OAFT}) {
              uint32_t h = s == OIN ? hi : SHI;                // ends after its first partition: hi >= ql holds
              if (f == e) { run(l, s, f, f, lo | h); continue; }
              run(l, s, f, f, SLO | h); run(l, s, f + 1, e - 1, SLO | SHI); run(l, s, e, e, lo | SHI);
            }
            run(l, RIN, f, f, SLO | hi); run(l, RAFT, f, f, SLO | SHI);
          }
          break;
        }
        case CONTAINED_BY: {
          int64_t a = mp_(x.Llo), z = mp_(x.Hhi);
          if (a > z) return;
          for (int l = 0; l <= m_; l++) {
            int64_t f = a >> (m_ - l), e = z >> (m_ - l);
            if (f == e) { run(l, OIN, f, f, 0); continue; }
            run(l, OIN, f, f, SHI); run(l, OIN, f + 1, e - 1, SLO | SHI); run(l, OIN, e, e, SLO);
            run(l, OAFT, f, f, 0); run(l, OAFT, f + 1, e - 1, SLO);
          }
          break;
        }
        case CONTAINS: {
          int64_t a = mp_(x.Lhi), z = mp_(x.Hlo);
          for (int l = 0; l <= m_; l++) {
            int64_t f = a >> (m_ - l), e = z >> (m_ - l); bool in = f == e;
            if (in) run(l, OIN, f, f, 0);
            run(l, OAFT, f, f, in ? SHI : 0);
            if (in) run(l, RIN, f, f, SLO);
            run(l, RAFT, f, f, SLO | (in ? SHI : 0));
          }
          break;
        }
        default: {
          size_t at = 0; bool have = false; place(mp_(x.Llo), mp_(x.Hlo), [&](size_t c) { if (sub(c) <= OAFT) { at = c; have = true; } });
          if (!have) return;
          idx_.push_back((uint32_t)at); idx_.push_back((uint32_t)at + 1); skip_.push_back(0);
        }
      }
    }
    sf_.fetch(idx_, val_, ct); segs_.clear();
    uint32_t used = 0; for (uint32_t x : bit_) used |= x;
    for (size_t k = 0; k < skip_.size(); k++) SegFile::add(segs_, val_[2 * k], val_[2 * k + 1], skip_[k] & used);
    sf_.run(segs_, k_, bit_.data(), out, ct);
  }
  size_t bytes() const override { return st_ ? st_->bytes() + cs_.bytes() + (n_ ? mp_.bytes() : 0) : 0; }
  size_t pinned_bytes() const override { return st_ ? st_->pinned_bytes() : 0; }
 private:
  enum { OIN = 0, OAFT = 1, RIN = 2, RAFT = 3 };
  static constexpr uint32_t SLO = 1, SHI = 2;                  // the low / high test on dimension j_ is implied
  static size_t slot(int l, int s, int64_t p) { return ((size_t)4 << l) - 4 + ((size_t)s << l) + (size_t)p; }
  static int sub(size_t c) { int l = 63 - __builtin_clzll((unsigned long long)c / 4 + 1); return (int)((c + 4 - ((size_t)4 << l)) >> l); }
  void run(int l, int s, int64_t p, int64_t e, uint32_t skip) {
    if (p > e) return;
    idx_.push_back((uint32_t)slot(l, s, p)); idx_.push_back((uint32_t)slot(l, s, e) + 1); skip_.push_back(skip);
  }
  // Partitions of the interval of cells [s,e]; one of them, the one that holds s, is the original.
  template <class F> void place(int64_t s, int64_t e, F&& f) const {
    if (s > e) return;
    int64_t a = s, b = e;
    for (int l = m_; l >= 0 && a <= b; l--) {
      int sh = m_ - l; int64_t A = a, B = b;
      auto put = [&](int64_t p) { f(slot(l, (p == s >> sh ? 0 : 2) + (p == e >> sh ? 0 : 1), p)); };
      if (A & 1) { put(A); a++; }
      if (!(B & 1) && a <= b) { put(B); b--; }
      if (l == 0 && a <= b) put(a);
      a >>= 1; b >>= 1;
    }
  }
  std::unique_ptr<PageStore> st_; SegFile sf_; ColStats cs_; Extents ext_; Window w_; std::vector<Cond> k_; Mapper mp_;
  std::vector<uint32_t> bit_, idx_, val_, skip_; std::vector<Seg> segs_; size_t n_ = 0; int m_ = 0, j_ = 0;
};

}  // namespace
std::unique_ptr<Index> make_hint() { return std::unique_ptr<Index>(new Hint); }
}  // namespace boxb
