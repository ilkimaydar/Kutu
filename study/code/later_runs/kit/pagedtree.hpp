// Paged tree engine shared by all R-tree style methods: exact or quantized inner entries, exact or
// quantized leaves with exact refinement pages. The structure (order of the objects, node borders
// per level) comes from a packer or from an exported Boost R*-tree.
//
// Page formats (float32 coordinates, 4-byte pointers and ids, as in the manuscript's page model)
//   exact page      u16 count | u8 0 | u8 0 | lo_0[m] hi_0[m] lo_1[m] ... | ptr or id [m]
//   quantized page  u16 count | u8 bits | u8 0 | u32 first exact position | node MBR lo[d] hi[d]
//                   | codes lo_0[m] hi_0[m] ... (each column padded to a byte) | ptr or id [m]
// Codes are relative to the exact MBR of the node and rounded outward (Grid1).
// Added on 2026-12-24 for the revision (the writing step), only if StoreRule::pack is set: every column of codes is packed like the columns of our pages, the children of a node and the boxes of a leaf are named by the place
// of the first one, the exact boxes lie in tight pages, and a subtree whose cells lie wholly inside the query is counted without being read.
#pragma once
#include "kernels.hpp"
#include "packers.hpp"
#include "pagestore.hpp"

namespace boxb {

struct Shape {                         // starts[l] = first child of every node of level l, plus end
  std::vector<uint32_t> ord;           // object order
  std::vector<std::vector<uint32_t>> starts;
  void pack(size_t n, size_t C, size_t f) {
    starts.clear(); size_t m = n, c = C;
    do { std::vector<uint32_t> s; for (size_t i = 0; i < m; i += c) s.push_back((uint32_t)i); if (s.empty()) s.push_back(0); m = s.size(); s.push_back((uint32_t)(starts.empty() ? n : starts.back().size() - 1)); starts.push_back(s); c = f; } while (m > 1);
  }
};

class PagedTree {
 public:
  PageStore st; int d = 0, top = 0; size_t Ce = 1; uint32_t exact0 = 0; Extents ext;
  std::vector<int> rank; bool none = true, pk = false; std::vector<uint32_t> estart; std::vector<uint8_t> tmp2;
  std::vector<uint32_t> cur, nxt, cp, ci, pg; std::vector<uint8_t> tmp; std::vector<uint64_t> mask, sure;
  Window win; std::vector<int> od;

  static size_t cap(size_t P, int d, int b) {
    if (b == 0) return (P - 4) / (8 * (size_t)d + 4);
    size_t h = 8 + 8 * (size_t)d; if (P <= h) return 0;
    size_t m = (P - h) * 8 / (2 * (size_t)d * b + 32);
    while (m && 2 * (size_t)d * packed_bytes(m, b) + 4 * m > P - h) m--;
    return std::min<size_t>(m, 65535);
  }
  void write_page(uint32_t id, size_t m, int b, uint32_t pos, const float* L, const float* H, const uint32_t* ptr) {
    uint8_t* p = st.page(id); uint16_t c = (uint16_t)m; memcpy(p, &c, 2); p[2] = (uint8_t)b;
    if (!b) {
      float* f = (float*)(p + 4);
      for (size_t i = 0; i < m; i++) for (int j = 0; j < d; j++) { f[2 * j * m + i] = L[i * d + j]; f[(2 * j + 1) * m + i] = H[i * d + j]; }
      memcpy(f + 2 * d * m, ptr, 4 * m); return;
    }
    memcpy(p + 4, &pos, 4); float *a = (float*)(p + 8), *z = a + d;
    for (int j = 0; j < d; j++) { a[j] = FINF; z[j] = -FINF; for (size_t i = 0; i < m; i++) { a[j] = std::min(a[j], L[i * d + j]); z[j] = std::max(z[j], H[i * d + j]); } }
    uint8_t* q = p + 8 + 8 * d; size_t w = packed_bytes(m, b);
    for (int j = 0; j < d; j++) { Grid1 g(a[j], z[j], b); for (size_t i = 0; i < m; i++) { put_code(q + 2 * j * w, i, b, (uint32_t)g.encode(L[i * d + j])); put_code(q + (2 * j + 1) * w, i, b, (uint32_t)g.encode(H[i * d + j])); } }
    memcpy(q + 2 * d * w, ptr, 4 * m);
  }
  // bytes of a node page with quantized entries when its columns are packed: count, bits and first child or first box (8 bytes), the MBR (a side that equals the other one once), 3 bytes of form for every column that is stored
  size_t node_bytes(const uint8_t* p) const {
    const size_t m = *(const uint16_t*)p; const int b = p[2]; if (!b) return 4 + m * 8 * d; const float* a = (const float*)(p + 8); size_t s = 8; const uint8_t* q = p + 8 + 8 * d; const size_t w = packed_bytes(m, b); std::vector<uint8_t> t(2 * m + 256); std::vector<int64_t> l(m), h(m), D(m);
    for (int j = 0; j < d; j++) { s += a[j] == a[d + j] ? 4 : 8; if (a[j] == a[d + j]) continue; unpack8(q + 2 * j * w, m, b, t.data()); for (size_t i = 0; i < m; i++) l[i] = t[i]; unpack8(q + (2 * j + 1) * w, m, b, t.data()); for (size_t i = 0; i < m; i++) { h[i] = t[i]; D[i] = h[i] - l[i]; }
      s += 6 + PageStore::column_bytes(l, 1) + std::min(PageStore::column_bytes(h, 1), PageStore::column_bytes(D, 1)); }
    return s; }
  // all boxes below a node, named without a read (their places follow from the place of the node)
  void take(uint32_t id, int level, ResultSink& out, Counters& c) const { const uint8_t* p = st.peek(id); const size_t m = *(const uint16_t*)p; const int b = p[2]; const uint32_t* v = (const uint32_t*)(b ? p + 8 + 8 * d + 2 * d * packed_bytes(m, b) : p + 4 + 8 * (size_t)d * m);
    if (level == 0) { for (size_t i = 0; i < m; i++) { uint32_t x; memcpy(&x, (const uint8_t*)v + 4 * i, 4); out.add(x); } c.results += m; return; } for (size_t i = 0; i < m; i++) { uint32_t x; memcpy(&x, (const uint8_t*)v + 4 * i, 4); take(x, level - 1, out, c); } }
  void set_rank(const std::vector<double>& score) { auto o = dims_by_score(score); rank.resize(o.size()); for (size_t i = 0; i < o.size(); i++) rank[o[i]] = (int)i; }

  // ib = bits of inner entries; lb(leaf) = bits of a leaf; 0 = exact.
  template <class LB> void build(const BoxSet& b, const Shape& s, int ib, LB&& lb, const BuildConfig& cfg) {
    pk = store_rule().pack; const size_t P = cfg.page_size * (pk ? 16 : 1); d = b.d; st.init(P); ext.compute(b); none = b.n == 0; if (none) { st.finalize(cfg); return; }
    top = (int)s.starts.size() - 1; Ce = P / (8 * (size_t)d);
    std::vector<uint32_t> base(top + 1); size_t tot = 0;
    for (int l = top; l >= 0; l--) { base[l] = (uint32_t)tot; tot += s.starts[l].size() - 1; }
    st.reserve(tot); for (int l = top; l >= 0; l--) for (size_t i = 0; i + 1 < s.starts[l].size(); i++) st.alloc(std::min(l, 12));
    exact0 = (uint32_t)tot; std::vector<float> L, H, ML, MH, NL, NH; std::vector<uint32_t> ptr, eo; uint32_t pos = 0;
    for (int l = 0; l <= top; l++) {
      size_t nn = s.starts[l].size() - 1; NL.assign(nn * d, FINF); NH.assign(nn * d, -FINF);
      for (size_t i = 0; i < nn; i++) {
        uint32_t a = s.starts[l][i], z = s.starts[l][i + 1]; size_t m = z - a; L.resize(m * d); H.resize(m * d); ptr.resize(m);
        for (size_t k = 0; k < m; k++) {
          const float *x = l ? &ML[(a + k) * d] : b.l(s.ord[a + k]), *y = l ? &MH[(a + k) * d] : b.h(s.ord[a + k]);
          std::copy(x, x + d, &L[k * d]); std::copy(y, y + d, &H[k * d]); ptr[k] = l ? base[l - 1] + a + (uint32_t)k : s.ord[a + k];
          for (int j = 0; j < d; j++) { NL[i * d + j] = std::min(NL[i * d + j], x[j]); NH[i * d + j] = std::max(NH[i * d + j], y[j]); }
        }
        int bits = l ? ib : lb(i);
        write_page(base[l] + (uint32_t)i, m, bits, pos, L.data(), H.data(), ptr.data());
        if (!l && bits) { pos += (uint32_t)m; eo.insert(eo.end(), ptr.begin(), ptr.end()); }
      }
      ML.swap(NL); MH.swap(NH);
    }
    if (pk) { std::vector<float> rows(eo.size() * 2 * d); for (size_t i = 0; i < eo.size(); i++) { std::copy(b.l(eo[i]), b.l(eo[i]) + d, &rows[i * 2 * d]); std::copy(b.h(eo[i]), b.h(eo[i]) + d, &rows[i * 2 * d + d]); }
      estart = store_rule().tight(rows, eo.size(), d, {0u, (uint32_t)eo.size()}, Ce); st.reserve(tot + estart.size()); double lb0 = 0; for (size_t i = 0; i < tot; i++) { const size_t x = node_bytes(st.page((uint32_t)i)); st.set_len((uint32_t)i, x, false); if (i >= base[0] && i < base[0] + s.starts[0].size() - 1) lb0 += (double)x; } store_rule().leaf_bytes = lb0 / (double)b.n; st.in_memory(4 * (tot + estart.size()));
      for (size_t g = 0; g + 1 < estart.size(); g++) { const uint32_t id = st.alloc(LV_EXACT); float* f = (float*)st.page(id); for (size_t k = 0; k < estart[g + 1] - estart[g]; k++) for (int j = 0; j < d; j++) { f[2 * j * Ce + k] = b.l(eo[estart[g] + k])[j]; f[(2 * j + 1) * Ce + k] = b.h(eo[estart[g] + k])[j]; } st.set_len(id, 4096, false); } }
    else st.reserve(tot + (eo.size() + Ce - 1) / Ce);
    for (size_t i = 0; i < (pk ? 0 : eo.size()); i += Ce) {
      float* f = (float*)st.page(st.alloc(LV_EXACT)); size_t m = std::min(Ce, eo.size() - i);
      for (size_t k = 0; k < m; k++) for (int j = 0; j < d; j++) { f[2 * j * Ce + k] = b.l(eo[i + k])[j]; f[(2 * j + 1) * Ce + k] = b.h(eo[i + k])[j]; }
    }
    tmp.resize(P + 128); mask.resize(P / 256 + 2); sure.resize(P / 256 + 2);
    st.finalize(cfg);
  }
  bool prepare(const Query& q) {
    if (none) return false;
    make_window(q, ext, win); if (win.empty) return false;
    od.resize(win.dims.size()); std::iota(od.begin(), od.end(), 0);
    std::sort(od.begin(), od.end(), [&](int x, int y) { return rank[win.dims[x]] < rank[win.dims[y]]; });
    return true;
  }
  void inner(const uint8_t* p, const Query* cq = nullptr, int level = 0, ResultSink* co = nullptr, Counters* cc = nullptr) {
    size_t m = *(const uint16_t*)p; int b = p[2]; mask_ones(mask.data(), m); const uint32_t* ptr; const bool grade = cq && b && (cq->pred == INTERSECTS || cq->pred == CONTAINED_BY); if (grade) mask_ones(sure.data(), m);
    if (!b) {
      const float* f = (const float*)(p + 4); ptr = (const uint32_t*)(f + 2 * d * m);
      for (int o : od) { int j = win.dims[o]; and2<LE, GE>(f + 2 * j * m, f + (2 * j + 1) * m, m, win.tight[o].Lhi, win.tight[o].Hlo, mask.data()); if (!mask_any(mask.data(), m)) return; }
    } else {
      const float* a = (const float*)(p + 8); const uint8_t* q = p + 8 + 8 * d; size_t w = packed_bytes(m, b); ptr = (const uint32_t*)(q + 2 * d * w);
      for (int o : od) {
        int j = win.dims[o], c0, c1; Grid1 g(a[j], a[d + j], b);
        g.possible(-FINF, win.tight[o].Lhi, c0, c1); if (c0 > c1) return;
        if (c1 < g.cells - 1) { unpack8(q + 2 * j * w, m, b, tmp.data()); and_range8(tmp.data(), m, 0, c1, mask.data()); }
        g.possible(win.tight[o].Hlo, FINF, c0, c1); if (c0 > c1) return;
        if (c0 > 0) { unpack8(q + (2 * j + 1) * w, m, b, tmp.data()); and_range8(tmp.data(), m, c0, 255, mask.data()); }
        if (grade) { g.sure(cq->lo[j], FINF, c0, c1); unpack8(q + 2 * j * w, m, b, tmp.data()); and_range8(tmp.data(), m, c0, c1, sure.data()); g.sure(-FINF, cq->hi[j], c0, c1); unpack8(q + (2 * j + 1) * w, m, b, tmp.data()); and_range8(tmp.data(), m, c0, c1, sure.data()); }
        if (!mask_any(mask.data(), m)) return;
      }
    }
    mask_each(mask.data(), m, [&](size_t i) { uint32_t v; memcpy(&v, (const uint8_t*)ptr + 4 * i, 4); if (grade && (sure[i / 64] >> (i % 64) & 1)) take(v, level - 1, *co, *cc); else nxt.push_back(v); });
  }
  void leaf(const Query& q, const uint8_t* p, ResultSink& out, Counters& c) {
    size_t m = *(const uint16_t*)p; int b = p[2]; mask_ones(mask.data(), m); c.tested += m;
    if (!b) {
      const float* f = (const float*)(p + 4); const uint32_t* id = (const uint32_t*)(f + 2 * d * m);
      for (int o : od) { int j = win.dims[o]; and_pred(q.pred, f + 2 * j * m, f + (2 * j + 1) * m, m, q.lo[j], q.hi[j], mask.data()); if (!mask_any(mask.data(), m)) return; }
      mask_each(mask.data(), m, [&](size_t i) { out.add(id[i]); c.results++; }); return;
    }
    const float* a = (const float*)(p + 8); const uint8_t* x = p + 8 + 8 * d; size_t w = packed_bytes(m, b); const uint8_t* idp = x + 2 * d * w;
    mask_ones(sure.data(), m);
    for (int o : od) {
      int j = win.dims[o], c0, c1; Grid1 g(a[j], a[d + j], b); const Win1 &t = win.tight[o], &s = win.base[o];
      for (int k = 0; k < 2; k++) {
        unpack8(x + (2 * j + k) * w, m, b, tmp.data());
        g.possible(k ? t.Hlo : t.Llo, k ? t.Hhi : t.Lhi, c0, c1); if (c0 > c1) return; and_range8(tmp.data(), m, c0, c1, mask.data());
        g.sure(k ? s.Hlo : s.Llo, k ? s.Hhi : s.Lhi, c0, c1); and_range8(tmp.data(), m, c0, c1, sure.data());
      }
      if (!mask_any(mask.data(), m)) return;
    }
    uint32_t pos; memcpy(&pos, p + 4, 4);
    mask_each(mask.data(), m, [&](size_t i) {
      uint32_t id; memcpy(&id, idp + 4 * i, 4);
      if (sure[i / 64] >> (i % 64) & 1) { out.add(id); c.results++; } else { cp.push_back(pos + (uint32_t)i); ci.push_back(id); }
    });
  }
  // Scan the leaves whose page ids (ascending) are in `cur`, then refine undecided objects.
  void leaves(const Query& q, ResultSink& out, Counters& c) {
    cp.clear(); ci.clear();
    st.read(cur.data(), cur.size(), c, [&](uint32_t, const uint8_t* p) { leaf(q, p, out, c); });
    if (cp.empty()) return;
    c.candidates += cp.size(); pg.clear();
    for (uint32_t x : cp) { uint32_t g = exact0 + (pk ? (uint32_t)(std::upper_bound(estart.begin(), estart.end(), x) - estart.begin() - 1) : x / (uint32_t)Ce); if (pg.empty() || pg.back() != g) pg.push_back(g); }
    size_t i = 0;
    st.read(pg.data(), pg.size(), c, [&](uint32_t g, const uint8_t* p) {
      const float* f = (const float*)p; size_t b0 = pk ? estart[g - exact0] : (size_t)(g - exact0) * Ce, e0 = pk ? estart[g - exact0 + 1] : b0 + Ce;
      for (; i < cp.size() && cp[i] < e0; i++) {
        size_t k = cp[i] - b0; bool ok = true;
        for (int o : od) { int j = win.dims[o]; float l = f[2 * j * Ce + k], h = f[(2 * j + 1) * Ce + k]; const Win1& s = win.base[o]; if (!(l >= s.Llo && l <= s.Lhi && h >= s.Hlo && h <= s.Hhi)) { ok = false; break; } }
        if (ok) { out.add(ci[i]); c.results++; }
      }
    });
  }
  void query(const Query& q, ResultSink& out, Counters& c) {
    if (!prepare(q)) return;
    cur.assign(1, 0);
    for (int l = top; l > 0 && !cur.empty(); l--) { nxt.clear(); st.read(cur.data(), cur.size(), c, [&](uint32_t, const uint8_t* p) { if (pk) inner(p, &q, l, &out, &c); else inner(p); }); cur.swap(nxt); }
    if (!cur.empty()) leaves(q, out, c);
  }
};

}  // namespace boxb
