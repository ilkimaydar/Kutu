// Bulk-loading orders for paged trees: STR, Hilbert, top-down greedy split (TGS).
//
// References (authors, venue, year, pages checked in search excerpts of dblp, authors' and vldb.org
// pages on 2026-12-23; DOI links from general knowledge, not opened)
//  STR      S. T. Leutenegger, M. A. Lopez, J. Edgington. STR: A Simple and Efficient Algorithm for
//           R-Tree Packing. ICDE 1997, pp. 497-506.  https://doi.org/10.1109/ICDE.1997.582015
//  Hilbert  I. Kamel, C. Faloutsos. On Packing R-trees. CIKM 1993, pp. 490-499. https://doi.org/10.1145/170088.170403
//           Curve index: J. Skilling. Programming the Hilbert Curve. AIP Conf. Proc. 707, 2004 (unverified).
//  TGS      Y. J. Garcia, M. A. Lopez, S. T. Leutenegger. A Greedy Algorithm for Bulk Loading R-trees.
//           ACM GIS 1998, pp. 163-164.  https://doi.org/10.1145/288692.288723
// Deviations
//  - STR is applied top-down over subtree capacities, so all levels are tiled, not only the leaves;
//    parameter g > 0 tiles only the g dimensions that prune best on the sample queries.
//  - TGS: binary splits at multiples of the subtree capacity, all queried dimensions, by low and by
//    high corner; at most K cut positions; MBRs of the two sides are estimated on a row sample
//    of the node. Cost = (expected query hits) x (objects) summed over both sides, where hits come
//    from the sample queries under a uniform window placement (Minkowski sum), mixed with the
//    share `alpha` of sample queries that really hit the side (as a query-driven layout would do).
#pragma once
#include "core.hpp"

namespace boxb {

// Pruning value of a dimension on the sample queries: sum over queries of -log(selectivity).
inline std::vector<double> dim_scores(const BoxSet& b, const std::vector<Query>& qs, uint64_t seed) {
  std::vector<double> s(b.d, 0.0); if (!b.n) return s;
  std::mt19937_64 g(seed); size_t m = std::min<size_t>(b.n, 1024); std::vector<size_t> rows(m);
  for (size_t i = 0; i < m; i++) rows[i] = m == b.n ? i : g() % b.n;
  size_t step = std::max<size_t>(1, qs.size() / 256);
  for (size_t a = 0; a < qs.size(); a += step) for (uint16_t j : qs[a].dims) {
    size_t c = 0; float ql = qs[a].lo[j], qh = qs[a].hi[j];
    for (size_t i : rows) { float l = b.l(i)[j], h = b.h(i)[j];
      switch (qs[a].pred) { case INTERSECTS: c += l <= qh && h >= ql; break; case CONTAINED_BY: c += l >= ql && h <= qh; break;
        case CONTAINS: c += l <= ql && h >= qh; break; default: c += l <= ql && h >= qh; } }
    s[j] += -std::log(std::max<double>((double)c, 0.5) / (double)m);
  }
  return s;
}
inline std::vector<int> dims_by_score(const std::vector<double>& s) {
  std::vector<int> o(s.size()); std::iota(o.begin(), o.end(), 0);
  std::stable_sort(o.begin(), o.end(), [&](int x, int y) { return s[x] > s[y]; }); return o;
}

struct Packer {
  const BoxSet& b; std::vector<uint32_t>& ord; std::vector<int> dims;  // dims used, best first
  std::vector<std::pair<float, uint32_t>> tmp;
  Packer(const BoxSet& b_, std::vector<uint32_t>& o) : b(b_), ord(o) { ord.resize(b.n); std::iota(ord.begin(), ord.end(), 0u); tmp.resize(b.n); }
  // key: 0 low, 1 high, 2 centre
  float key(uint32_t i, int j, int k) const { return k == 0 ? b.l(i)[j] : k == 1 ? b.h(i)[j] : 0.5f * b.l(i)[j] + 0.5f * b.h(i)[j]; }
  void sort_range(size_t a, size_t z, int j, int k) {
    for (size_t i = a; i < z; i++) tmp[i] = {key(ord[i], j, k), ord[i]};
    std::sort(tmp.begin() + a, tmp.begin() + z); for (size_t i = a; i < z; i++) ord[i] = tmp[i].second;
  }
  void select(size_t a, size_t c, size_t z, int j, int k) {
    for (size_t i = a; i < z; i++) tmp[i] = {key(ord[i], j, k), ord[i]};
    std::nth_element(tmp.begin() + a, tmp.begin() + c, tmp.begin() + z); for (size_t i = a; i < z; i++) ord[i] = tmp[i].second;
  }
  // ---- STR ----
  void tile(size_t a, size_t z, size_t S, size_t t) {
    size_t N = z - a; if (N <= S || t >= dims.size()) return;
    double P = std::ceil((double)N / S); size_t left = dims.size() - t;
    size_t sl = std::max<size_t>(1, (size_t)std::ceil(std::pow(P, 1.0 / left) - 1e-9));
    if (sl <= 1) { tile(a, z, S, t + 1); return; }
    size_t per = (size_t)std::ceil(P / sl) * S;
    sort_range(a, z, dims[t], 2);
    if (t + 1 < dims.size()) for (size_t x = a; x < z; x += per) tile(x, std::min(z, x + per), S, t + 1);
  }
  void str(size_t C, size_t f) {
    std::vector<size_t> caps{C}; while (caps.back() < b.n) caps.push_back(caps.back() * f);
    for (size_t l = caps.size() - 1; l-- > 0;)
      for (size_t a = 0; a < b.n; a += caps[l + 1]) tile(a, std::min(b.n, a + caps[l + 1]), caps[l], 0);
  }
  // ---- Hilbert ----
  void hilbert() {
    int g = (int)dims.size(), bits = std::max(1, std::min(16, 128 / g)); if (g * bits > 128) g = 128 / bits;
    std::vector<float> mn(g, FINF), mx(g, -FINF);
    for (size_t i = 0; i < b.n; i++) for (int t = 0; t < g; t++) { float v = key((uint32_t)i, dims[t], 2); mn[t] = std::min(mn[t], v); mx[t] = std::max(mx[t], v); }
    struct K { uint64_t a, b; uint32_t id; bool operator<(const K& o) const { return a != o.a ? a < o.a : b != o.b ? b < o.b : id < o.id; } };
    std::vector<K> ks(b.n); std::vector<uint32_t> X(g);
    for (size_t i = 0; i < b.n; i++) {
      for (int t = 0; t < g; t++) { double w = (double)mx[t] - mn[t], v = w > 0 ? ((double)key((uint32_t)i, dims[t], 2) - mn[t]) / w : 0;
        X[t] = (uint32_t)std::min<double>((1u << bits) - 1, v * (1u << bits)); }
      uint32_t M = 1u << (bits - 1);                       // Skilling: axes to transposed Hilbert index
      for (uint32_t Q = M; Q > 1; Q >>= 1) { uint32_t P = Q - 1;
        for (int t = 0; t < g; t++) if (X[t] & Q) X[0] ^= P; else { uint32_t y = (X[0] ^ X[t]) & P; X[0] ^= y; X[t] ^= y; } }
      for (int t = 1; t < g; t++) X[t] ^= X[t - 1];
      uint32_t y = 0; for (uint32_t Q = M; Q > 1; Q >>= 1) if (X[g - 1] & Q) y ^= Q - 1;
      for (int t = 0; t < g; t++) X[t] ^= y;
      unsigned __int128 k = 0; for (int bt = bits - 1; bt >= 0; bt--) for (int t = 0; t < g; t++) k = k << 1 | (X[t] >> bt & 1);
      ks[i] = {(uint64_t)(k >> 64), (uint64_t)k, (uint32_t)i};
    }
    std::sort(ks.begin(), ks.end()); for (size_t i = 0; i < b.n; i++) ord[i] = ks[i].id;
  }
};

// Query-driven greedy splitter used by TGS packing and by the IQ-tree style partition.
struct Splitter {
  struct SQ { Pred p; std::vector<std::pair<int, Win1>> w; };   // position in `dims`, tight window
  Packer& P; const BoxSet& b; double alpha; int K; std::mt19937_64 rng;
  int D; std::vector<int> dims; std::vector<float> dmn, dmx;       // queried dimensions, data range
  std::vector<SQ> Q; std::vector<std::vector<float>> ext;          // window extents, [query][dim pos]
  std::vector<float> s, pre, suf; std::vector<std::pair<float, uint32_t>> so;
  Splitter(Packer& p, const std::vector<Query>& qs, const Extents& e, double alpha_, int K_, uint64_t seed) : P(p), b(p.b), alpha(alpha_), K(K_), rng(seed) {
    std::vector<int> pos(b.d, -1); std::vector<char> used(b.d, 0);
    for (auto& q : qs) for (int j : q.dims) used[j] = 1;
    bool any = std::count(used.begin(), used.end(), 1) > 0;
    for (int j : P.dims) if (!any || used[j]) { pos[j] = (int)dims.size(); dims.push_back(j); }
    D = (int)dims.size(); dmn.assign(D, FINF); dmx.assign(D, -FINF);
    for (size_t i = 0; i < b.n; i++) for (int t = 0; t < D; t++) { dmn[t] = std::min(dmn[t], b.l(i)[dims[t]]); dmx[t] = std::max(dmx[t], b.h(i)[dims[t]]); }
    size_t step = std::max<size_t>(1, (qs.size() + 255) / 256); Window w;
    for (size_t a = 0; a < qs.size(); a += step) {
      make_window(qs[a], e, w); if (w.empty) continue;
      SQ x; x.p = qs[a].pred; for (size_t i = 0; i < w.dims.size(); i++) if (pos[w.dims[i]] >= 0) x.w.push_back({pos[w.dims[i]], w.tight[i]});
      Q.push_back(x);
    }
    if (Q.empty()) {                                        // no sample: cubes of 10% side, intersects
      SQ x; x.p = INTERSECTS;
      for (int t = 0; t < D; t++) { float c = dmn[t] / 2 + dmx[t] / 2, r = (dmx[t] - dmn[t]) * 0.05f; x.w.push_back({t, {-FINF, c + r, c - r, FINF}}); }
      Q.push_back(x); alpha = 0;
    }
  }
  // Probability that a window like query x, shifted uniformly over the data range, meets MBR [l,h].
  double mprob(const SQ& x, const float* l, const float* h) const {
    double p = 1;
    for (auto& y : x.w) {
      double R = std::max(1e-30, (double)dmx[y.first] - dmn[y.first]), w = (double)h[y.first] - l[y.first];
      double e = (double)y.second.Lhi - y.second.Hlo;       // query extent; negative for contains
      if (!(e < R)) e = R;
      p *= std::min(1.0, std::max(1e-9, (w + e) / R));
    }
    return p;
  }
  static bool hit(const SQ& x, const float* l, const float* h) { for (auto& y : x.w) if (!(l[y.first] <= y.second.Lhi && h[y.first] >= y.second.Hlo)) return false; return true; }
  // Expected hits (in units of sample queries) of an MBR given over the queried dimensions.
  double hits(const std::vector<uint32_t>& live, const float* l, const float* h, size_t mq = 32) const {
    double m = 0, c = 0; size_t st = std::max<size_t>(1, Q.size() / mq), k = 0;
    for (size_t i = 0; i < Q.size(); i += st, k++) m += mprob(Q[i], l, h);
    m *= (double)Q.size() / k;
    if (alpha > 0) for (uint32_t i : live) c += hit(Q[i], l, h);
    return (1 - alpha) * m + alpha * c;
  }
  void mbr(size_t a, size_t z, std::vector<float>& l, std::vector<float>& h) const {
    l.assign(D, FINF); h.assign(D, -FINF);
    for (size_t i = a; i < z; i++) { const float *x = b.l(P.ord[i]), *y = b.h(P.ord[i]); for (int t = 0; t < D; t++) { l[t] = std::min(l[t], x[dims[t]]); h[t] = std::max(h[t], y[dims[t]]); } }
  }
  std::vector<uint32_t> narrow(const std::vector<uint32_t>& live, const float* l, const float* h) const { std::vector<uint32_t> r; for (uint32_t i : live) if (hit(Q[i], l, h)) r.push_back(i); return r; }
  // Splits [a,z) at a multiple of S and returns the cut; the live queries of the parent guide it.
  size_t split(size_t a, size_t z, size_t S, const std::vector<uint32_t>& live) {
    size_t N = z - a, u = (N + S - 1) / S; int cuts = (int)std::min<size_t>(u - 1, (size_t)K);
    size_t m = std::min<size_t>(N, N > 65536 ? 2048 : N > 4096 ? 512 : 256);
    std::vector<uint32_t> smp(m);
    for (size_t i = 0; i < m; i++) { size_t x = (size_t)((double)N * i / m); if (m < N) x = std::min(N - 1, x + rng() % (N / m)); smp[i] = P.ord[a + x]; }
    s.resize(m * 2 * D);                                    // sample matrix: lows then highs
    for (size_t i = 0; i < m; i++) { const float *x = b.l(smp[i]), *y = b.h(smp[i]); float* r = &s[i * 2 * D]; for (int t = 0; t < D; t++) { r[t] = x[dims[t]]; r[D + t] = y[dims[t]]; } }
    std::vector<size_t> at(cuts); for (int c = 0; c < cuts; c++) at[c] = S * (cuts == (int)(u - 1) ? (size_t)c + 1 : std::max<size_t>(1, u * (c + 1) / (cuts + 1)));
    pre.resize((size_t)(cuts + 1) * 2 * D); suf.resize(pre.size()); so.resize(m);
    double best = 1e300; int bj = 0, bk = 0; size_t bc = at[cuts / 2];
    for (int t = 0; t < D; t++) for (int k = 0; k < 2; k++) {
      for (size_t i = 0; i < m; i++) so[i] = {s[i * 2 * D + k * D + t], (uint32_t)i};
      std::sort(so.begin(), so.end());
      if (so.front().first == so.back().first) continue;
      for (int c = 0; c <= cuts; c++) {                     // MBR of every bin of the sorted sample
        size_t x = c ? (size_t)((double)at[c - 1] / N * m) : 0, y = c < cuts ? (size_t)((double)at[c] / N * m) : m; if (y == x && y < m) y++; if (x == m) x--;
        float* r = &pre[(size_t)c * 2 * D]; for (int j = 0; j < D; j++) { r[j] = FINF; r[D + j] = -FINF; }
        for (size_t i = x; i < y; i++) { const float* v = &s[(size_t)so[i].second * 2 * D]; for (int j = 0; j < D; j++) { r[j] = v[j] < r[j] ? v[j] : r[j]; r[D + j] = v[D + j] > r[D + j] ? v[D + j] : r[D + j]; } }
      }
      suf = pre;
      for (int c = 1; c <= cuts; c++) for (int j = 0; j < D; j++) { float *p = &pre[(size_t)c * 2 * D], *o = p - 2 * D; p[j] = std::min(p[j], o[j]); p[D + j] = std::max(p[D + j], o[D + j]); }
      for (int c = cuts - 1; c >= 0; c--) for (int j = 0; j < D; j++) { float *p = &suf[(size_t)c * 2 * D], *o = p + 2 * D; p[j] = std::min(p[j], o[j]); p[D + j] = std::max(p[D + j], o[D + j]); }
      size_t mq = D > 8 ? 12 : 32;
      for (int c = 0; c < cuts; c++) {
        const float *L = &pre[(size_t)c * 2 * D], *R = &suf[(size_t)(c + 1) * 2 * D];
        double v = hits(live, L, L + D, mq) * at[c] + hits(live, R, R + D, mq) * (N - at[c]);
        if (v < best * (1 - 1e-9)) { best = v; bj = t; bk = k; bc = at[c]; }
      }
    }
    P.select(a, a + bc, z, dims[bj], bk);
    return a + bc;
  }
  void tgs(size_t a, size_t z, const std::vector<size_t>& caps, int l, const std::vector<uint32_t>& live) {
    while (l >= 0 && z - a <= caps[l]) l--;
    if (l < 0) return;
    size_t c = split(a, z, caps[l], live); std::vector<float> lo, hi;
    for (int side = 0; side < 2; side++) {
      size_t x = side ? c : a, y = side ? z : c; int nl = l; while (nl >= 0 && y - x <= caps[nl]) nl--;
      if (nl < 0) continue;
      if (alpha > 0 && !live.empty()) { mbr(x, y, lo, hi); tgs(x, y, caps, l, narrow(live, lo.data(), hi.data())); } else tgs(x, y, caps, l, live);
    }
  }
  void run(size_t C, size_t f) {
    if (!D || b.n <= C) return;
    std::vector<size_t> caps{C}; while (caps.back() * f < b.n) caps.push_back(caps.back() * f);
    std::vector<uint32_t> live(alpha > 0 ? Q.size() : 0); std::iota(live.begin(), live.end(), 0u);
    tgs(0, b.n, caps, (int)caps.size() - 1, live);
  }
};

}  // namespace boxb
