// Zone maps: rows are reordered, cut into blocks, and every block keeps min/max of every column.
//
// zonemap   order = 0: sorted by the best single dimension; order = 1: Z-order over the g best ones.
// qdtree    blocks are the leaves of a query-driven decision tree built greedily from the sample.
//
// References
//  G. Moerkotte. Small Materialized Aggregates: A Light Weight Index Structure for Data Warehousing.
//    VLDB 1998, pp. 476-487. https://www.vldb.org/conf/1998/p476.pdf  (checked in search-index excerpts of vldb.org, dblp)
//  Z. Yang, B. Chandramouli, C. Wang, J. Gehrke, Y. Li, U. F. Minhas, P.-A. Larson, D. Kossmann,
//    R. Acharya. Qd-tree: Learning Data Layouts for Big Data Analytics. SIGMOD 2020, pp. 193-208.
//    https://arxiv.org/abs/2004.10898  (checked in search-index excerpts of arXiv and dblp)
// Deviations
//  - Only min and max aggregates are kept, of the low and of the high of every dimension (4 columns
//    per dimension). A query reads only the zone columns its predicate needs. The extent catalog
//    adds nothing at block level: those bounds follow from the ones tested.
//  - Qd-tree: greedy construction only (no reinforcement learning), unary cuts "column < v" only (no
//    categorical or advanced cuts), chosen on a row sample; a node is cut while both sides keep the
//    minimum size and some sample query gains. Leaves larger than a block are cut further in
//    Z-order, which the manuscript does not do; it matters where the sample queries give no cut.
//    Queries use the min/max of the final blocks, not the tree, to skip.
// Added on 2026-12-24 for the revision (the writing step), only if StoreRule::pack is set: pages packed without loss (pagestore.hpp); with pax = 1 a block is a tight page, filled with as many rows as fit; and, as in the
// paper of Moerkotte, a block whose bounds lie wholly inside the query is counted without being read (for both methods).
// Layouts (parameter "pax"): 0 = global column pages, blocks of B rows, late materialization, only
// the constrained columns are read; 1 = one block per page with all columns and ids (B unused).
#include "columnar.hpp"

namespace boxb {
using namespace col;
namespace {

// Greedy qd-tree on a row sample. Leaves are numbered left to right.
struct QdTree {
  struct Node { int c = -1; float v = 0; uint32_t l = 0, r = 0; };   // c < 0: leaf number l
  struct Rng { int c; float lo, hi; };
  std::vector<Node> nodes; uint32_t leaves = 0;
  uint32_t route(const BoxSet& b, size_t i) const {
    uint32_t x = 0; while (nodes[x].c >= 0) x = cell(b, i, nodes[x].c) < nodes[x].v ? nodes[x].l : nodes[x].r;
    return nodes[x].l;
  }
  void build(const BoxSet& b, const std::vector<Query>& sample, const Extents& ext, size_t minrows, uint64_t seed) {
    auto qs = thin(sample, 512); std::vector<std::vector<Rng>> R; Window w;
    for (auto& q : qs) {
      make_window(q, ext, w); if (w.empty) continue;
      R.emplace_back();
      for (size_t i = 0; i < w.dims.size(); i++) { R.back().push_back({2 * w.dims[i], w.tight[i].Llo, w.tight[i].Lhi}); R.back().push_back({2 * w.dims[i] + 1, w.tight[i].Hlo, w.tight[i].Hhi}); }
    }
    auto rows = sample_rows(b.n, std::min<size_t>(200000, std::max<size_t>(20000, 32 * (b.n / minrows + 1))), seed + 3);
    size_t N = rows.size(), mins = std::max<size_t>(N == b.n ? 1 : 16, minrows * N / std::max<size_t>(1, b.n));
    int C = 2 * b.d; std::vector<std::vector<float>> S(C);
    for (auto& r : R) for (auto& x : r) if (S[x.c].empty()) { S[x.c].resize(N); for (size_t i = 0; i < N; i++) S[x.c][i] = cell(b, rows[i], x.c); }
    std::vector<uint32_t> idx(N); std::iota(idx.begin(), idx.end(), 0u);
    struct Job { uint32_t node; size_t a, z; std::vector<uint32_t> q; };
    std::vector<Job> stack; nodes.assign(1, Node{}); leaves = 0;
    { Job j{0, 0, N, {}}; j.q.resize(R.size()); std::iota(j.q.begin(), j.q.end(), 0u); stack.push_back(std::move(j)); }
    std::vector<std::vector<float>> lo(C), hi(C); std::vector<float> cut; std::vector<size_t> cnt; std::vector<int> cols;
    while (!stack.empty()) {
      Job j = std::move(stack.back()); stack.pop_back(); size_t m = j.z - j.a;
      double best = 0; int bc = -1; float bv = 0;
      if (m >= 2 * mins) {
        cols.clear();
        for (uint32_t q : j.q) for (auto& x : R[q]) { if (lo[x.c].empty()) cols.push_back(x.c); lo[x.c].push_back(x.lo); hi[x.c].push_back(x.hi); }
        for (int c : cols) {
          auto &L = lo[c], &H = hi[c]; std::sort(L.begin(), L.end()); std::sort(H.begin(), H.end());
          cut.clear();                                         // a query skips "< v" if lo >= v, ">= v" if hi < v
          for (float x : L) if (x > -FINF && x < FINF) cut.push_back(x);
          for (float x : H) if (x > -FINF && x < FINF) cut.push_back(std::nextafterf(x, FINF));
          std::sort(cut.begin(), cut.end()); cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
          if (cut.size() > 64) { for (size_t i = 0; i < 64; i++) cut[i] = cut[i * cut.size() / 64]; cut.resize(64); }
          cnt.assign(cut.size() + 1, 0); const float* s = S[c].data(); size_t K = cut.size();
          if (K) {
            for (size_t i = j.a; i < j.z; i++) { float v = s[idx[i]]; const float* p = cut.data(); size_t n = K; while (n > 1) { size_t h = n / 2; p += (p[h - 1] <= v) * h; n -= h; } cnt[(size_t)(p - cut.data()) + (*p <= v)]++; }
          }
          size_t left = 0;
          for (size_t i = 0; i < K; i++) {
            left += cnt[i]; if (left < mins || m - left < mins) continue;
            double g = (double)left * (double)(L.end() - std::lower_bound(L.begin(), L.end(), cut[i])) +
                       (double)(m - left) * (double)(std::lower_bound(H.begin(), H.end(), cut[i]) - H.begin());
            if (g > best) { best = g; bc = c; bv = cut[i]; }
          }
          L.clear(); H.clear();
        }
      }
      if (bc < 0) { nodes[j.node].l = leaves++; continue; }
      const float* s = S[bc].data();
      size_t mid = (size_t)(std::partition(idx.begin() + (long)j.a, idx.begin() + (long)j.z, [&](uint32_t i) { return s[i] < bv; }) - idx.begin());
      uint32_t l = (uint32_t)nodes.size(); nodes.resize(l + 2); nodes[j.node] = {bc, bv, l, l + 1};
      Job A{l, j.a, mid, {}}, B{l + 1, mid, j.z, {}};
      for (uint32_t q : j.q) {
        bool a = true, z = true;
        for (auto& x : R[q]) if (x.c == bc) { a = a && x.lo < bv; z = z && x.hi >= bv; }
        if (a) A.q.push_back(q);
        if (z) B.q.push_back(q);
      }
      stack.push_back(std::move(B)); stack.push_back(std::move(A));
    }
  }
};

class ZoneMap : public Index {
 public:
  explicit ZoneMap(bool qd) : qd_(qd) {}
  std::string name() const override { return qd_ ? "qdtree" : "zonemap"; }
  std::vector<Params> grid(int d, size_t) const override {
    std::vector<Params> g;
    if (qd_) {
      if (d > 4) g.push_back({{"pax", 0}, {"B", 512}, {"leaf", 1}});
      for (double m : {2, 1, 4}) g.push_back({{"pax", 1}, {"leaf", m}});
      for (double B : {256, 1024, 64}) g.push_back({{"pax", 0}, {"B", B}, {"leaf", 1}});
      g.push_back({{"pax", 0}, {"B", 128}, {"leaf", 4}});
      return g;
    }
    if (d > 4) g.push_back({{"order", 1}, {"g", (double)std::min(d, 6)}, {"pax", 0}, {"B", 256}});
    g.push_back({{"order", 1}, {"g", (double)std::min(d, 3)}, {"pax", 1}});
    g.push_back({{"order", 0}, {"pax", 1}});
    if (d >= 3) g.push_back({{"order", 1}, {"g", 2}, {"pax", 1}});
    if (d >= 4) g.push_back({{"order", 1}, {"g", 4}, {"pax", 1}});
    if (d >= 6) g.push_back({{"order", 1}, {"g", 6}, {"pax", 1}});
    g.push_back({{"order", 0}, {"pax", 0}, {"B", 256}});
    if (d >= 2) g.push_back({{"order", 1}, {"g", 2}, {"pax", 0}, {"B", 256}});
    if (d >= 3) g.push_back({{"order", 1}, {"g", 3}, {"pax", 0}, {"B", 256}});
    if (d >= 4) g.push_back({{"order", 1}, {"g", 4}, {"pax", 0}, {"B", 256}});
    g.push_back({{"order", 1}, {"g", (double)std::min(d, 3)}, {"pax", 0}, {"B", 64}});
    g.push_back({{"order", 1}, {"g", (double)std::min(d, 3)}, {"pax", 0}, {"B", 1024}});
    return g;
  }
  void build(const BoxSet& b, const std::vector<Query>& sample, const BuildConfig& cfg) override {
    pk_ = store_rule().pack; pax_ = cfg.params.get("pax", 1) != 0; size_t P = cfg.page_size * (pk_ && pax_ ? 16 : 1), n = n_ = b.n; int d = d_ = b.d;
    st_.reset(new PageStore); st_->init(P); ext_.compute(b); cs_.build(b, cfg.seed); nb_ = 0;
    pax_ = cfg.params.get("pax", 1) != 0; px_.init(P, d, 4);
    B_ = pax_ ? (pk_ ? std::max<size_t>(1, std::min(px_.cap, (size_t)store_rule().per_page)) : px_.cap) : std::max<size_t>(1, (size_t)cfg.params.get("B", 256));
    if (!n) { st_->finalize(cfg); return; }
    DimRank rk; rk.build(b, sample, ext_, cfg.seed);
    int g = std::max(1, std::min(d, (int)cfg.params.get("g", 3))); bool z = qd_ || cfg.params.get("order", 1) != 0;
    std::vector<uint32_t> perm(n), cutat;                      // cutat: first rows of the qd-tree leaves
    ordered_.assign(d, 0);
    if (!z) {
      int j = rk.order[0]; ordered_[j] = 1; std::vector<std::pair<float, uint32_t>> o(n);
      for (size_t i = 0; i < n; i++) o[i] = {(float)DimRank::keyval(b, i, j, rk.key[j]), (uint32_t)i};
      std::sort(o.begin(), o.end()); for (size_t i = 0; i < n; i++) perm[i] = o[i].second;
    } else {
      QdTree t; int bits = std::min(16, (qd_ ? 44 : 63) / g); std::vector<Mapper> mp(g);
      if (qd_) {
        t.build(b, sample, ext_, B_ * std::max<size_t>(1, (size_t)cfg.params.get("leaf", 1)), cfg.seed);
        for (auto& x : t.nodes) if (x.c >= 0) ordered_[x.c / 2] = 1;
      }
      auto rows = sample_rows(n, 65536, cfg.seed + 5); std::vector<float> v;
      for (int a = 0; a < g; a++) {
        int j = rk.order[a]; ordered_[j] = 1; v.clear();
        for (uint32_t r : rows) v.push_back((float)DimRank::keyval(b, r, j, 2));
        mp[a].knots(v, true); mp[a].resize(1LL << bits);
      }
      std::vector<std::pair<uint64_t, uint32_t>> o(n);
      for (size_t i = 0; i < n; i++) {
        uint64_t c[64], k = 0; for (int a = 0; a < g; a++) c[a] = (uint64_t)mp[a]((float)DimRank::keyval(b, i, rk.order[a], 2));
        for (int s = bits - 1; s >= 0; s--) for (int a = 0; a < g; a++) k = k << 1 | (c[a] >> s & 1);
        if (qd_) k |= (uint64_t)t.route(b, i) << 44;
        o[i] = {k, (uint32_t)i};
      }
      std::sort(o.begin(), o.end());
      for (size_t i = 0; i < n; i++) { perm[i] = o[i].second; if (qd_ && i && o[i].first >> 44 != o[i - 1].first >> 44) cutat.push_back((uint32_t)i); }
    }
    std::vector<uint32_t> start;                               // block borders, start[nb] = n
    cutat.push_back((uint32_t)n); size_t a = 0;
    if (pk_ && pax_) { std::vector<float> rows(n * 2 * d); for (size_t i = 0; i < n; i++) { std::copy(b.l(perm[i]), b.l(perm[i]) + d, &rows[i * 2 * d]); std::copy(b.h(perm[i]), b.h(perm[i]) + d, &rows[i * 2 * d + d]); }
      std::vector<uint32_t> parts{0}; parts.insert(parts.end(), cutat.begin(), cutat.end()); start = store_rule().tight(rows, n, d, parts, px_.cap); start.pop_back(); }
    else for (uint32_t e : cutat) { size_t c = (e - a + B_ - 1) / B_; for (size_t i = 0; i < c; i++) start.push_back((uint32_t)(qd_ ? a + (e - a) * i / c : a + i * B_)); a = e; }
    start.push_back((uint32_t)n); nb_ = start.size() - 1;
    scap_ = P / 8; size_t ns = !pax_ && qd_ ? (nb_ + scap_ - 1) / scap_ : 0;
    st_->reserve(ColFile::pages(P, 4 * (size_t)d, nb_) + ns + (pax_ ? nb_ : ColFile::pages(P, 2 * (size_t)d + 1, n)));
    zf_.create(*st_, 4 * d, nb_, LV_DIR); zm_.init(zf_); start0_ = (uint32_t)st_->count();
    for (size_t i = 0; i < ns; i++) st_->alloc(LV_DIR);
    if (ns) for (size_t i = 0; i < nb_; i++) memcpy(st_->page(start0_ + (uint32_t)(i / scap_)) + i % scap_ * 8, &start[i], 8);
    if (pax_) { page0_ = (uint32_t)st_->count(); for (size_t i = 0; i < nb_; i++) st_->alloc(0); }
    else { df_.create(*st_, 2 * d + 1, n, 0); dm_.init(df_); }
    std::vector<float> zn(4 * (size_t)d); zs_.init(4 * d);     // zone column 4j+{0,1,2,3}: min lo, max lo, min hi, max hi
    size_t step = nb_ / 8192 + 1; std::vector<float> smp(4 * (size_t)d * (nb_ / step + 1)); size_t sn = 0;
    for (size_t k = 0; k < nb_; k++) {
      for (int j = 0; j < d; j++) { zn[4 * j] = zn[4 * j + 2] = FINF; zn[4 * j + 1] = zn[4 * j + 3] = -FINF; }
      uint8_t* pg = pax_ ? st_->page(page0_ + (uint32_t)k) : nullptr;
      if (pax_) { uint32_t c = start[k + 1] - start[k]; memcpy(pg, &c, 4); }
      for (size_t i = start[k]; i < start[k + 1]; i++) {
        const float *l = b.l(perm[i]), *h = b.h(perm[i]);
        for (int j = 0; j < d; j++) {
          float* t = &zn[4 * j]; t[0] = std::min(t[0], l[j]); t[1] = std::max(t[1], l[j]); t[2] = std::min(t[2], h[j]); t[3] = std::max(t[3], h[j]);
        }
        if (pax_) px_.put(pg, i - start[k], l, h, perm[i]);
        else { for (int j = 0; j < d; j++) { df_.put(2 * j, i, l[j]); df_.put(2 * j + 1, i, h[j]); } df_.put(2 * d, i, perm[i]); }
      }
      for (int c = 0; c < 4 * d; c++) { zf_.put(c, k, zn[c]); zs_.see(c, zn[c]); }
      if (k % step == 0) { memcpy(&smp[4 * (size_t)d * sn], zn.data(), 16 * (size_t)d); sn++; }
    }
    std::vector<float> col(sn);
    for (int c = 0; c < 4 * d; c++) { for (size_t i = 0; i < sn; i++) col[i] = smp[4 * (size_t)d * i + c]; zs_.quantiles(c, col); }
    if (pk_) { pack_columns(*st_, zf_, 1, d); if (pax_) { for (size_t i = 0; i < nb_; i++) st_->set_len(page0_ + (uint32_t)i, 4096, false); st_->in_memory(4 * nb_); } else { pack_columns(*st_, df_, 0, d); for (size_t i = 0; i < ns; i++) st_->set_len(start0_ + (uint32_t)i, 2 * std::min(scap_, nb_ - i * scap_), true); } start_ = start; }
    st_->finalize(cfg);
  }
  void query(const Query& q, ResultSink& out, Counters& ct) override {
    if (!n_) return;
    make_window(q, ext_, w_); if (w_.empty || !make_conds(w_, cs_, k_)) return;
    zk_.clear();
    for (auto& k : k_) {                                       // lo <= x <= hi for some row: min <= hi and max >= lo
      int c = 2 * k.c;
      if (k.bhi < zs_.mx[c]) zk_.push_back({c, -FINF, k.bhi, 0, 0, zs_.sel(c, -FINF, k.bhi)});
      if (k.blo > zs_.mn[c + 1]) zk_.push_back({c + 1, k.blo, FINF, 0, 0, zs_.sel(c + 1, k.blo, FINF)});
    }
    std::sort(zk_.begin(), zk_.end(), [](const Cond& a, const Cond& b) { return a.sel < b.sel; });
    zm_.all(zf_);
    for (auto& k : zk_) { zm_.range(zf_, k.c, k.lo, k.hi, ct); if (zm_.act.empty()) return; }
    blk_.clear();
    for (uint32_t ch : zm_.act) { uint32_t b = (uint32_t)(ch * zf_.cap); mask_each(zm_.at(ch), zf_.rows(ch), [&](size_t i) { blk_.push_back(b + (uint32_t)i); }); }
    if (pk_ && !blk_.empty()) {                                // blocks in which every row qualifies: min >= lo and max <= hi for every condition; their rows are counted from the borders
      bool some = true;
      for (auto& k : k_) { if (some && k.blo > -FINF && k.blo > zs_.mn[2 * k.c]) { zm_.range(zf_, 2 * k.c, k.blo, FINF, ct); some = !zm_.act.empty(); } if (some && k.bhi < FINF && k.bhi < zs_.mx[2 * k.c + 1]) { zm_.range(zf_, 2 * k.c + 1, -FINF, k.bhi, ct); some = !zm_.act.empty(); } }
      if (some) { std::vector<char> in(nb_, 0); for (uint32_t ch : zm_.act) { uint32_t b = (uint32_t)(ch * zf_.cap); mask_each(zm_.at(ch), zf_.rows(ch), [&](size_t i) { in[b + i] = 1; }); }
        size_t m = 0; for (uint32_t x : blk_) { if (!in[x]) { blk_[m++] = x; continue; } const size_t a = start_[x], e = start_[x + 1]; ct.results += e - a;
          if (pax_) { const uint32_t* v = px_.id(st_->peek(page0_ + x)); out.ids.insert(out.ids.end(), v, v + (e - a)); } else for (size_t i = a; i < e;) { const size_t ch = i / df_.cap, z = std::min(e, (ch + 1) * df_.cap); const uint32_t* v = (const uint32_t*)st_->peek(df_.page(2 * d_, ch)); out.ids.insert(out.ids.end(), v + i % df_.cap, v + i % df_.cap + (z - i)); i = z; } }
        blk_.resize(m); }
      if (blk_.empty()) return;
    }
    // Inside the surviving blocks the ordering dimensions are less selective than overall.
    double f = (double)blk_.size() / (double)nb_;
    for (auto& k : k_) if (ordered_[k.c / 2]) k.sel = std::min(1.0, k.sel / f);
    std::sort(k_.begin(), k_.end(), [](const Cond& a, const Cond& b) { return a.sel < b.sel; });
    if (pax_) {
      for (auto& x : blk_) x += page0_;
      st_->read(blk_.data(), blk_.size(), ct, [&](uint32_t, const uint8_t* p) { uint32_t c; memcpy(&c, p, 4); px_.test(p, 0, c, k_, nullptr, 0, out, ct); });
      return;
    }
    dm_.act.clear(); size_t rows = 0;
    if (!qd_) for (uint32_t x : blk_) { size_t a = x * B_, e = std::min(n_, a + B_); rows += e - a; dm_.add_range(df_, a, e); }
    else {
      ids_.clear(); for (uint32_t x : blk_) { uint32_t g = start0_ + x / (uint32_t)scap_; if (ids_.empty() || ids_.back() != g) ids_.push_back(g); }
      size_t i = 0;
      st_->read(ids_.data(), ids_.size(), ct, [&](uint32_t g, const uint8_t* p) {
        uint32_t a = (g - start0_) * (uint32_t)scap_, r[2];
        for (; i < blk_.size() && blk_[i] - a < scap_; i++) { memcpy(r, p + (blk_[i] - a) * 8, 8); rows += r[1] - r[0]; dm_.add_range(df_, r[0], r[1]); }
      });
    }
    ct.tested += rows;
    for (auto& k : k_) { dm_.range(df_, k.c, k.lo, k.hi, ct); if (dm_.act.empty()) return; }
    size_t before = out.ids.size();
    dm_.scan(df_, 2 * d_, ct, [&](const uint8_t* p, size_t m, uint64_t* x) { const uint32_t* v = (const uint32_t*)p; mask_each(x, m, [&](size_t i) { out.add(v[i]); }); });
    ct.results += out.ids.size() - before;
  }
  size_t bytes() const override { return st_ ? st_->bytes() + cs_.bytes() + zs_.bytes() : 0; }
  size_t pinned_bytes() const override { return st_ ? st_->pinned_bytes() : 0; }
 private:
  bool qd_, pax_ = true, pk_ = false; std::vector<uint32_t> start_; int d_ = 0; size_t n_ = 0, nb_ = 0, B_ = 1, scap_ = 1; uint32_t start0_ = 0, page0_ = 0;
  std::unique_ptr<PageStore> st_; ColFile zf_, df_; RowMask zm_, dm_; PaxShape px_; ColStats cs_, zs_; Extents ext_; Window w_;
  std::vector<Cond> k_, zk_; std::vector<uint32_t> blk_, ids_; std::vector<char> ordered_;
};

}  // namespace
std::unique_ptr<Index> make_zonemap() { return std::unique_ptr<Index>(new ZoneMap(false)); }
std::unique_ptr<Index> make_qdtree() { return std::unique_ptr<Index>(new ZoneMap(true)); }
}  // namespace boxb
