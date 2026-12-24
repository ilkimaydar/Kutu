// api.cpp - C interface of the index for Python. The orders of the boxes, the rules for the bits and the steps of a build are those of the command line tool of the
// experiments (bbcli.cpp, included here without its main function); the search is that of boxbits.hpp.
#define main kutu_tool_main
#include "bbcli.cpp"
#undef main

namespace {
struct Kutu { BitIndex I; PackedPages pages; std::vector<std::vector<uint32_t>> found; double info[8] = {0}; };
std::string last_error;
std::vector<Query> take_queries(int64_t nq, int d, const uint8_t* pred, const uint8_t* has, const float* a, const float* b) {
  std::vector<Query> Q((size_t)nq); for (int64_t i = 0; i < nq; i++) { Query& q = Q[i]; q.pred = pred[i]; q.has.assign(has + i * d, has + (i + 1) * d); q.a.assign(a + i * d, a + (i + 1) * d); q.b.assign(b + i * d, b + (i + 1) * d); } return Q; }

// the order of the manuscript: boxes are split where the cost at the price of one bit is lowest; the price comes from our codes on the Hilbert order (bbcli.cpp, priced_order and order_key)
std::vector<uint32_t> own_order(const Boxes& X, const std::vector<Query>& TR, const std::vector<float>& dom, double S, AllocOpt ao) {
  const int d = X.d; double price; { BitIndex H; H.set_rows(X, hilbert_order(X)); H.shape(false); H.code_priced(0, H.weights(0, TR, dom, ao), BitIndex::PAIRS, 0, S, MOST, Ways{true, true}); price = H.last_price; char t[40]; std::snprintf(t, 40, "%.6g", price); price = std::stod(t); }
  const size_t step = std::max<size_t>(1, X.n / 20000); std::vector<double> rate(2 * d, 0), size(d, 0), big(d, 0), unit(d, 1); size_t cnt = 0; auto wh = whole_dims(X);
  for (size_t i = 0; i < X.n; i += step, cnt++) { const float* r = X.row(i); for (int j = 0; j < d; j++) { size[j] += (double)r[d + j] - r[j]; big[j] = std::max(big[j], std::fabs((double)r[j])); } }
  for (int j = 0; j < d; j++) { size[j] = dom[j] > 0 ? size[j] / cnt / dom[j] : 0; if (!wh[j]) unit[j] = std::max(1e-30, big[j] * 1.19e-7); }
  for (auto& q : TR) { std::vector<double> pass(d, 1); for (int j = 0; j < d; j++) if (q.has[j] & 3) { const double w = (q.has[j] & 3) == 3 && dom[j] > 0 ? ((double)q.b[j] - q.a[j]) / dom[j] : 0.5; pass[j] = std::min(1.0, std::max(1e-6, w + size[j])); }
    Test T[MAXT]; int nt = make_tests(q, T); for (int i = 0; i < nt; i++) { double x = 1; for (int j = 0; j < d; j++) if (j != T[i].dim) x *= pass[j]; if (dom[T[i].dim] > 0) rate[T[i].corner * d + T[i].dim] += x / dom[T[i].dim] / TR.size(); } }
  PriceOrder po; po.most = MOST; return build_priced_order(X, rate, unit, price, po); }
}  // namespace

extern "C" {
const char* kutu_error() { return last_error.c_str(); }

// boxes: n rows of 2 d floats, low sides first. order: P (ours), H (Hilbert curve), R (split by box centres). rule: auto (ours), eqv, col2, rot2, auto without a log = every side equally likely
void* kutu_build(int64_t n, int64_t d_, const float* rows, int64_t nq, const uint8_t* pred, const uint8_t* has, const float* a, const float* b, double S, const char* order, const char* rule) {
  try {
    const int d = (int)d_; Boxes X; X.n = (size_t)n; X.d = d; X.v.assign(rows, rows + (size_t)n * 2 * d); std::vector<Query> TR = take_queries(nq, d, pred, has, a, b); const size_t mt = 2048, q = TR.size(); if (q > mt) { for (size_t i = 0; i < mt; i++) TR[i] = TR[i * q / mt]; TR.resize(mt); }
    alone_rule() = true; std::vector<float> dom = domain(X); AllocOpt ao; ao.sm = 0.02; ao.eps = 0.2; ao.prior = 0.02; const std::string T = order, k = rule; std::unique_ptr<Kutu> K(new Kutu); BitIndex& I = K->I; auto t0 = Clk::now();
    std::vector<uint32_t> ord; if (T == "P" && TR.size()) ord = own_order(X, TR, dom, S, ao); else if (T == "R") { auto ext = training_extents(X, TR, dom); if (ext.size() > 64) { std::vector<std::vector<float>> e; for (size_t i = 0; i < 64; i++) e.push_back(ext[i * ext.size() / 64]); ext = e; } OrderOpt oo; oo.leaf = BN; oo.fan = BN; ord = build_order(X, ext, dom, oo); } else ord = hilbert_order(X);
    I.set_rows(X, std::move(ord)); X.v.clear(); X.v.shrink_to_fit(); I.shape(false); const double t1 = secs(t0, Clk::now()); for (int L = (int)I.lv.size() - 1; L > 0; L--) I.code_equal(L, 8); const double at = T == "P" ? S : S < 12 * d ? 8.0 * d : 16.0 * d; BitIndex::Tuned t;
    if (k == "eqv" || TR.empty()) I.code_deal(S, MOST, [&](size_t, int) { return 1.0; });
    else if (k == "rot2") I.code_priced(0, I.column_weights(I.column_shares(TR, dom, 0), dom, 0), BitIndex::PAIRS, 0, S, MOST, Ways{true, false});
    else if (k == "col2") { t = I.tune(TR, dom, BitIndex::PAIRS, Ways{true, false}, true, at, 0.05, MOST, 2048); I.code_priced(0, I.column_weights(I.column_shares(TR, dom, t.rule), dom, t.prior), BitIndex::PAIRS, 0, S, MOST, Ways{true, false}); }
    else if (k == "auto") { t = I.tune(TR, dom, BitIndex::PAIRS, Ways{true, true}, false, at, 0.05, MOST, 2048); AllocOpt o = ao; o.sm = t.sm; o.eps = t.eps; o.prior = t.prior; o.back = t.rule; I.code_priced(0, I.weights(0, TR, dom, o), BitIndex::PAIRS, 0, S, MOST, Ways{true, true}); }
    else throw std::runtime_error("unknown rule " + k);
    K->pages.build(I.rows.p, I.n, d, I.whole); I.packed = &K->pages; double* z = K->info; z[0] = I.code_bits(); z[1] = (double)I.bytes() + 4.0 * K->pages.start.size(); z[2] = (double)K->pages.pages(); z[3] = 8.0 * K->pages.data.n / I.n; z[4] = t1; z[5] = secs(t0, Clk::now()); z[6] = (double)TR.size(); z[7] = I.last_price; K->pages.data.alloc(0); return K.release();
  } catch (const std::exception& e) { last_error = e.what(); return nullptr; }
}
void kutu_info(void* h, double* out) { std::memcpy(out, ((Kutu*)h)->info, sizeof(((Kutu*)h)->info)); }

// answers of nq queries; counts: boxes, undecided boxes, pages of 4,096 bytes with an undecided box, for every query. The numbers of the boxes wait in the index until kutu_take
int64_t kutu_search(void* h, int64_t nq, const uint8_t* pred, const uint8_t* has, const float* a, const float* b, int64_t* counts, int keep) {
  try {
    Kutu& K = *(Kutu*)h; const std::vector<Query> Q = take_queries(nq, K.I.d, pred, has, a, b); K.found.assign(keep ? Q.size() : 0, {}); int64_t total = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : total)
    for (int64_t i = 0; i < nq; i++) { Stats s; Answer& an = own_answer(); K.I.search(Q[i], an, s); counts[3 * i] = (int64_t)an.size(); counts[3 * i + 1] = (int64_t)s.open; counts[3 * i + 2] = (int64_t)s.pages; total += (int64_t)an.size();
      if (keep) { auto& f = K.found[i]; f.reserve(an.size()); for (uint32_t p : an) f.push_back(K.I.order[p]); std::sort(f.begin(), f.end()); } }
    return total;
  } catch (const std::exception& e) { last_error = e.what(); return -1; }
}
void kutu_take(void* h, uint32_t* out) { Kutu& K = *(Kutu*)h; for (auto& f : K.found) { std::copy(f.begin(), f.end(), out); out += f.size(); } K.found.clear(); }
void kutu_free(void* h) { delete (Kutu*)h; }
}
