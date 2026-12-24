// Sequential scans over a columnar box table.
//
// colscan   plain float32 columns lo_j, hi_j, scanned with SIMD predicates and late materialization.
// colscan8  the same table plus one byte per value: approximations are scanned first and the exact
//           columns are read only for rows that the bytes cannot decide.
//
// References
//  R. Weber, H.-J. Schek, S. Blott. A Quantitative Analysis and Performance Study for
//    Similarity-Search Methods in High-Dimensional Spaces. VLDB 1998, pp. 194-205 (the VA-file).
//    https://dblp.org/rec/conf/vldb/WeberSB98  (checked in search-index excerpts of dblp and vldb.org)
//  T. Willhalm, N. Popovici, Y. Boshmaf, H. Plattner, A. Zeier, J. Schaffner. SIMD-Scan: Ultra Fast
//    in-Memory Table Scan using on-Chip Vector Processing Units. PVLDB 2(1):385-394, 2009.
//    https://dblp.org/rec/journals/pvldb/WillhalmPBPZS09  (checked in search-index excerpts of dblp)
// Deviations
//  - Boxes instead of points: every dimension has a low and a high column.
//  - The VA-file keeps a row-wise vector of b_j bits per dimension and serves nearest-neighbour
//    search; here codes are 8 bit, column-wise, and serve the four box predicates.
//  - Cell borders are sample quantiles; a frequent value gets a cell of its own; every cell stores
//    the smallest and largest value really in it, so a cell is "sure" as often as possible.
//  - Exact values are read per column, only for rows whose code in that column is a border code.
//  - SIMD-Scan unpacks b-bit dictionary codes; byte codes need no unpacking.
//  - The row number is the object id, so ids take no space.
#include "columnar.hpp"

namespace boxb {
using namespace col;
namespace {

void emit(const RowMask& m, size_t cap, const ColFile& f, ResultSink& out, Counters& c) {
  size_t before = out.ids.size();
  for (uint32_t ch : m.act) { uint32_t b = (uint32_t)(ch * cap); mask_each(m.w.data() + ch * m.wpc, f.rows(ch), [&](size_t i) { out.add(b + (uint32_t)i); }); }
  c.results += out.ids.size() - before;
}
void emit_all(size_t n, ResultSink& out, Counters& c) {
  size_t b = out.ids.size(); out.ids.resize(b + n); std::iota(out.ids.begin() + (long)b, out.ids.end(), 0u); c.results += n;
}

class ColScan : public Index {
 public:
  std::string name() const override { return "colscan"; }
  void build(const BoxSet& b, const std::vector<Query>&, const BuildConfig& cfg) override {
    st_.reset(new PageStore); st_->init(cfg.page_size); n_ = b.n; ext_.compute(b); cs_.build(b, cfg.seed);
    st_->reserve(ColFile::pages(cfg.page_size, 2 * (size_t)b.d, n_)); f_.create(*st_, 2 * b.d, n_, 0); m_.init(f_);
    for (size_t ch = 0; ch < f_.nch; ch++) for (int c = 0; c < 2 * b.d; c++) {
      float* p = (float*)st_->page(f_.page(c, ch)); const float* s = (c & 1 ? b.hi.data() : b.lo.data()) + ch * f_.cap * b.d + c / 2;
      for (size_t i = 0, m = f_.rows(ch); i < m; i++) p[i] = s[i * b.d];
    }
    st_->finalize(cfg);
  }
  void query(const Query& q, ResultSink& out, Counters& c) override {
    if (!n_) return;
    make_window(q, ext_, w_); if (w_.empty || !make_conds(w_, cs_, k_)) return;
    c.tested += n_;
    if (k_.empty()) return emit_all(n_, out, c);
    m_.all(f_);
    for (auto& k : k_) { m_.range(f_, k.c, k.lo, k.hi, c); if (m_.act.empty()) return; }
    emit(m_, f_.cap, f_, out, c);
  }
  size_t bytes() const override { return st_ ? st_->bytes() + cs_.bytes() : 0; }
  size_t pinned_bytes() const override { return st_ ? st_->pinned_bytes() : 0; }
 private:
  std::unique_ptr<PageStore> st_; ColFile f_; RowMask m_; ColStats cs_; Extents ext_; Window w_; std::vector<Cond> k_; size_t n_ = 0;
};

// w &= code in [p0,p1]; b = surviving rows with a code outside the sure range [s0,s1].
inline void code_kernel(const uint8_t* c, size_t m, int p0, int p1, int s0, int s1, uint64_t* w, uint64_t* b) {
  bool none = s0 > s1;
  uint8_t pl = (uint8_t)p0, pd = (uint8_t)(p1 - p0), sl = (uint8_t)(none ? 0 : s0), sd = (uint8_t)(none ? 0 : s1 - s0);
  for (size_t base = 0; base < m; base += 64) {
    uint64_t cur = w[base / 64]; b[base / 64] = 0; if (!cur) continue;
    size_t e = std::min<size_t>(64, m - base), i = 0; uint64_t r = 0, u = 0;
#if defined(__AVX2__)
    __m256i vpl = _mm256_set1_epi8((char)pl), vpd = _mm256_set1_epi8((char)pd), vsl = _mm256_set1_epi8((char)sl), vsd = _mm256_set1_epi8((char)sd);
    for (; i + 32 <= e; i += 32) {
      __m256i v = _mm256_loadu_si256((const __m256i*)(c + base + i)), x = _mm256_sub_epi8(v, vpl), y = _mm256_sub_epi8(v, vsl);
      r |= (uint64_t)(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_min_epu8(x, vpd), x)) << i;
      u |= (uint64_t)(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_min_epu8(y, vsd), y)) << i;
    }
#endif
    for (; i < e; i++) { r |= (uint64_t)((uint8_t)(c[base + i] - pl) <= pd) << i; u |= (uint64_t)((uint8_t)(c[base + i] - sl) <= sd) << i; }
    if (none) u = 0;
    w[base / 64] = cur & r; b[base / 64] = cur & r & ~u;
  }
}

class ColScan8 : public Index {
 public:
  std::string name() const override { return "colscan8"; }
  void build(const BoxSet& b, const std::vector<Query>&, const BuildConfig& cfg) override {
    size_t P = cfg.page_size, n = n_ = b.n; int C = 2 * b.d;
    st_.reset(new PageStore); st_->init(P); ext_.compute(b); cs_.build(b, cfg.seed);
    a_.n = n; a_.st = st_.get(); a_.cols = C; a_.cap = P / 64 * 64; a_.nch = (n + a_.cap - 1) / a_.cap; a_.first = 0;
    st_->reserve(a_.nch * C + ColFile::pages(P, C, n));
    for (size_t i = 0; i < a_.nch * C; i++) st_->alloc(0);
    x_.create(*st_, C, n, LV_EXACT); m_.init(a_); seen_.assign(mask_words(n), 0); cand_.assign(C, {});
    mn_.assign((size_t)C * 256, FINF); mx_.assign((size_t)C * 256, -FINF); nc_.assign(C, 1);
    auto rows = sample_rows(n, 65536, cfg.seed + 7); std::vector<float> s(rows.size()), e;
    for (int c = 0; c < C && n; c++) {
      for (size_t i = 0; i < rows.size(); i++) s[i] = cell(b, rows[i], c);
      std::sort(s.begin(), s.end()); e.clear(); bool twice = false;
      for (int k = 0; k < 256; k++) {                          // borders: a new value costs one of 256 slots
        float v = s[s.size() * k / 256];
        if (e.empty() || v > e.back()) { e.push_back(v); twice = false; }
        else if (!twice && e.back() >= v && e.size() < 256 && k) {
          if (e.back() == v) e.push_back(std::nextafterf(v, FINF));
          twice = true;
        }
      }
      size_t used = e.size(); nc_[c] = (int)used; e.resize(256, FINF);
      float *mn = &mn_[(size_t)c * 256], *mx = &mx_[(size_t)c * 256]; const float* src = (c & 1 ? b.hi.data() : b.lo.data()) + c / 2;
      for (size_t ch = 0; ch < a_.nch; ch++) {
        uint8_t* p = st_->page(a_.page(c, ch)); const float* r = src + ch * a_.cap * b.d;
        for (size_t i = 0, m = a_.rows(ch); i < m; i++) {
          float v = r[i * b.d]; unsigned k = 0; for (unsigned h = 128; h; h >>= 1) k += (e[k + h] <= v) * h;
          p[i] = (uint8_t)k; mn[k] = v < mn[k] ? v : mn[k]; mx[k] = v > mx[k] ? v : mx[k];
        }
      }
      for (size_t k = 0; k < used; k++) if (mn[k] > mx[k]) mn[k] = mx[k] = e[k];
      for (size_t ch = 0; ch < x_.nch; ch++) {
        float* p = (float*)st_->page(x_.page(c, ch)); const float* r = src + ch * x_.cap * b.d;
        for (size_t i = 0, m = x_.rows(ch); i < m; i++) p[i] = r[i * b.d];
      }
    }
    pack_columns(*st_, a_, 2, b.d); pack_columns(*st_, x_, 0, b.d);
    st_->finalize(cfg);
  }
  void query(const Query& q, ResultSink& out, Counters& ct) override {
    if (!n_) return;
    make_window(q, ext_, w_); if (w_.empty || !make_conds(w_, cs_, k_)) return;
    ct.tested += n_;
    if (k_.empty()) return emit_all(n_, out, ct);
    m_.all(a_); used_.clear(); bnd_.resize(m_.wpc);
    for (size_t t = 0; t < k_.size(); t++) {
      const Cond& k = k_[t]; const float *mn = &mn_[(size_t)k.c * 256], *mx = &mx_[(size_t)k.c * 256]; int N = nc_[k.c];
      int p0 = (int)(std::lower_bound(mx, mx + N, k.lo) - mx), p1 = (int)(std::upper_bound(mn, mn + N, k.hi) - mn) - 1;
      int s0 = (int)(std::lower_bound(mn, mn + N, k.blo) - mn), s1 = (int)(std::upper_bound(mx, mx + N, k.bhi) - mx) - 1;
      if (p0 > p1) { m_.act.clear(); break; }
      if (s0 <= 0 && s1 >= N - 1 && p0 <= 0 && p1 >= N - 1) continue;
      auto& L = cand_[t]; L.clear(); used_.push_back(t); bool border = s0 > p0 || s1 < p1;
      m_.scan(a_, k.c, ct, [&](const uint8_t* p, size_t m, uint64_t* x) {
        code_kernel(p, m, p0, p1, s0, s1, x, bnd_.data());
        if (border) { uint32_t r = (uint32_t)((size_t)(x - m_.w.data()) * 64); mask_each(bnd_.data(), m, [&](size_t i) { L.push_back(r + (uint32_t)i); }); }
      });
      if (m_.act.empty()) break;
    }
    if (m_.act.empty()) return;
    // Exact step, column by column; rows of chunks that died have stale words, so clear those first.
    live_.assign((a_.nch + 63) / 64, 0); for (uint32_t c : m_.act) live_[c / 64] |= 1ULL << (c % 64);
    uint64_t* w = m_.w.data(); size_t acap = a_.cap;
    auto alive = [&](uint32_t r) { size_t c = r / acap; return (live_[c / 64] >> (c % 64) & 1) && (w[r / 64] >> (r % 64) & 1); };
    for (size_t t : used_) {
      auto& L = cand_[t]; size_t k = 0;
      for (uint32_t r : L) if (alive(r)) { L[k++] = r; uint64_t bit = 1ULL << (r % 64); ct.candidates += !(seen_[r / 64] & bit); seen_[r / 64] |= bit; }
      L.resize(k);
    }
    for (size_t t : used_) for (uint32_t r : cand_[t]) seen_[r / 64] = 0;
    for (size_t t : used_) {
      auto& L = cand_[t]; ids_.clear(); size_t k = 0; const Cond& cd = k_[t]; uint32_t b0 = x_.page(cd.c, 0), cap = (uint32_t)x_.cap;
      for (uint32_t r : L) if (w[r / 64] >> (r % 64) & 1) { L[k++] = r; if (ids_.empty() || ids_.back() != b0 + r / cap) ids_.push_back(b0 + r / cap); }
      L.resize(k); k = 0;
      st_->read(ids_.data(), ids_.size(), ct, [&](uint32_t id, const uint8_t* p) {
        uint32_t a = (id - b0) * cap; const float* v = (const float*)p;
        for (; k < L.size() && L[k] - a < cap; k++) { float x = v[L[k] - a]; if (!(x >= cd.blo && x <= cd.bhi)) w[L[k] / 64] &= ~(1ULL << (L[k] % 64)); }
      });
    }
    emit(m_, acap, a_, out, ct);
  }
  size_t bytes() const override { return st_ ? st_->bytes() + cs_.bytes() + (mn_.size() + mx_.size()) * 4 : 0; }
  size_t pinned_bytes() const override { return st_ ? st_->pinned_bytes() : 0; }
 private:
  std::unique_ptr<PageStore> st_; ColFile a_, x_; RowMask m_; ColStats cs_; Extents ext_; Window w_; std::vector<Cond> k_; size_t n_ = 0;
  std::vector<float> mn_, mx_; std::vector<int> nc_;           // smallest/largest value per code: O(d)
  std::vector<std::vector<uint32_t>> cand_; std::vector<uint64_t> seen_, bnd_, live_; std::vector<size_t> used_; std::vector<uint32_t> ids_;
};

}  // namespace
std::unique_ptr<Index> make_colscan() { return std::unique_ptr<Index>(new ColScan); }
std::unique_ptr<Index> make_colscan8() { return std::unique_ptr<Index>(new ColScan8); }
}  // namespace boxb
