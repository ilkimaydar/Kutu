// bbtest.cpp - tests of boxbits.hpp against a brute-force oracle: random boxes with duplicates, constant dimensions, zero extents,
// huge and tiny values; all four predicates; partially specified and one-sided queries; every coding policy; RAM and paged search.
#include "boxbits.hpp"
#include <memory>
#include <set>
using namespace bb;
struct RamPages : PageSource { std::vector<char> v; void read(const uint32_t* p, size_t n, char* buf) override { for (size_t i = 0; i < n; i++) std::memcpy(buf + i * 4096, v.data() + (size_t)p[i] * 4096, 4096); } };
static u64 checks = 0, fails = 0;
static void compare_answers(const char* what, const Answer& pos, const std::vector<uint32_t>& ord, const std::vector<uint32_t>& truth, int seed, int qi) {
  std::vector<uint32_t> a; for (uint32_t p : pos) a.push_back(ord[p]); std::sort(a.begin(), a.end()); checks++;
  if (a != truth) { fails++; if (fails < 20) std::printf("FAIL %s seed %d query %d: %zu answers, truth %zu\n", what, seed, qi, a.size(), truth.size()); }
}
int main(int argc, char** argv) {
  int rounds = argc > 1 ? std::atoi(argv[1]) : 60; u64 opens = 0, sures = 0; double floorsum = 0, sidesum = 0; int sortedsum = 0;
  // 1. compare() and add_planes() against integers
  { std::mt19937_64 g(5); for (int it = 0; it < 4000; it++) { int b = g() % 9, c = g() % 7, sh = g() % 5; Plane A[16]{}, D[16]{}, S[40]{}, lt, gt; int x[BN], y[BN]; for (int i = 0; i < BN; i++) { x[i] = b ? g() % (1 << b) : 0; y[i] = c ? g() % (1 << c) : 0; for (int j = 0; j < b; j++) A[j].w[i >> 6] |= (u64)(x[i] >> j & 1) << (i & 63); for (int j = 0; j < c; j++) D[j].w[i >> 6] |= (u64)(y[i] >> j & 1) << (i & 63); }
      int nb = add_planes(A, b, D, c, sh, S); int64_t C1 = (int64_t)(g() % 700) - 50, C2 = (int64_t)(g() % 700) - 50; compare(S, nb, C1, C2, lt, gt); for (int i = 0; i < BN; i++) { int64_t s = x[i] + ((int64_t)y[i] << sh); bool l = lt.w[i >> 6] >> (i & 63) & 1, r = gt.w[i >> 6] >> (i & 63) & 1; checks++; if (l != (s < C1) || r != (s > C2)) { fails++; if (fails < 20) std::printf("FAIL compare b %d c %d sh %d\n", b, c, sh); } } } }
  // 1b. a side that rises inside the block: ranges, comparisons and decoded planes against the plain codes, for every number of bits and for short blocks
  { std::mt19937_64 g(6); for (int it = 0; it < 3000; it++) { int b = 1 + g() % 15, m = g() % 3 == 0 ? 1 + g() % BN : BN; int64_t k[BN]; int64_t span = g() % 2 ? (int64_t)1 << b : 1 + g() % ((int64_t)1 << b); for (int i = 0; i < m; i++) k[i] = g() % span; std::sort(k, k + m); Plane P[GRID + 4]; for (auto& p : P) p = Plane{}; SortedSide::write(P, b, k, m); SortedSide S(P, b, m); for (int j = sorted_planes(b); j < GRID + 4; j++) for (int w = 0; w < WD; w++) if (P[j].w[w]) { fails++; std::printf("FAIL sorted side writes beyond its planes, b %d\n", b); }
      Plane dec[GRID]; S.decode(dec); checks++; for (int i = 0; i < m; i++) { int64_t x = 0; for (int j = 0; j < b; j++) x |= (int64_t)(dec[j].w[i >> 6] >> (i & 63) & 1) << j; if (x != k[i]) { fails++; if (fails < 20) std::printf("FAIL sorted decode b %d m %d i %d: %lld for %lld\n", b, m, i, (long long)x, (long long)k[i]); break; } }
      for (int t = 0; t < 6; t++) { int64_t c = t < 3 ? k[g() % m] : (int64_t)(g() % ((2 << b) + 4)) - 2; Plane lt, gt; S.compare_with(c, lt, gt); checks++; for (int i = 0; i < m; i++) if ((lt.w[i >> 6] >> (i & 63) & 1) != (u64)(k[i] < c) || (gt.w[i >> 6] >> (i & 63) & 1) != (u64)(k[i] > c)) { fails++; if (fails < 20) std::printf("FAIL sorted compare b %d m %d\n", b, m); break; } } } }
  // 1c. pages packed without loss: every value comes back, pages in the order of the boxes
  { std::mt19937_64 g(8); for (int it = 0; it < 60; it++) { int d = 1 + g() % 9; size_t n = 1 + g() % 9000; std::vector<float> R(n * 2 * d); std::vector<uint8_t> wh(d); for (int p = 0; p < d; p++) { int st = g() % 7; wh[p] = st < 2; for (size_t i = 0; i < n; i++) { float l = st == 0 ? (float)(g() % 70000) - 30000 : st == 1 ? (float)(g() % 5) : st == 2 ? 0.1f * (g() % 40) : st == 3 ? -0.0f : st == 4 ? std::ldexp((float)(g() % 1000) - 500, (int)(g() % 60) - 30) : 40 + (float)(g() % 100000) / 100000, e = st < 2 ? (float)(g() % 9) : st == 2 ? 0 : st == 5 ? 0.25f : (float)(g() % 77) / 8; R[i * 2 * d + p] = l; R[i * 2 * d + d + p] = l + e; } }
      PackedPages P; P.build(R.data(), n, d, wh, it % 3 == 2 ? 1 + g() % 40 : 0); PackedPages::Reader rd; uint32_t h = 0; bool ok = P.start.front() == 0 && P.start.back() == n && P.data.n == P.pages() * 4096; for (size_t v = 0; v < P.pages(); v++) { ok &= P.start[v] < P.start[v + 1]; rd.open(P.data.p + v * 4096, d, wh.data()); ok &= rd.r == (int)(P.start[v + 1] - P.start[v]); for (int i = 0; i < rd.r; i++) { ok &= (h = P.page_of(P.start[v] + i, g() % 4 ? h : (uint32_t)(g() % P.pages()))) == v; for (int q = 0; q < 2 * d; q++) ok &= rd.value(i, q / d, q % d) == R[(P.start[v] + i) * 2 * d + q]; } }
      checks++; if (!ok) { fails++; std::printf("FAIL packed pages, round %d d %d n %zu\n", it, d, n); } } }
  // 2. whole index
  for (int seed = 0; seed < rounds; seed++) {
    std::mt19937_64 g(seed * 977 + 3); auto U = [&](double a, double b) { return a + (b - a) * std::uniform_real_distribution<double>(0, 1)(g); };
    int d = 1 + g() % 7; size_t n = seed % 5 == 0 ? 1 + g() % 40 : 200 + g() % 5000; if (seed % 11 == 0) n = 512 * (1 + g() % 4); double scale = seed % 7 == 0 ? 1e-6 : seed % 7 == 1 ? 1e7 : 1.0, shift = seed % 3 == 0 ? -1000.0 : 0.0;
    Boxes X; X.d = d; X.n = n; X.v.resize(n * 2 * d); std::vector<int> style(d); for (auto& s : style) s = g() % 9; if (seed % 2) { scale = seed % 7 == 1 ? 1000 : 1; shift = 0; }
    for (size_t i = 0; i < n; i++) for (int j = 0; j < d; j++) { double l, e; switch (style[j]) { case 0: l = U(0, 1); e = U(0, 0.05); break; case 1: l = std::floor(U(0, 8)) / 8; e = 0; break; case 2: l = 0; e = U(0, 1); break; case 3: l = U(0, 1); l = l * l * l; e = std::exp(U(-9, 0)); break; case 4: l = 0.5; e = 0.25; break; case 6: l = std::floor(U(0, 12)); e = g() % 4 == 0 ? std::floor(U(0, 12 - l)) : 0; break; case 7: l = std::floor(U(-3000, 3000)); e = std::floor(U(0, 40)); break; case 8: l = std::floor(std::exp(U(0, 11))); e = g() % 2; break; default: l = U(0, 1) < 0.5 ? 0 : U(0, 1); e = l == 0 ? 1 : 0.01; }
        X.v[i * 2 * d + j] = (float)(shift + scale * l); X.v[i * 2 * d + d + j] = std::max(X.v[i * 2 * d + j], (float)(shift + scale * (l + e))); }
    if (seed % 4 == 1) for (size_t i = 1; i < n; i += 3) std::memcpy(&X.v[i * 2 * d], &X.v[(i - 1) * 2 * d], 8 * d);
    auto make_q = [&](int nq) { std::vector<Query> Q; for (int k = 0; k < nq; k++) { Query q; q.pred = g() % 5; q.a.assign(d, 0); q.b.assign(d, 0); q.has.assign(d, 0); const float* r = X.row(g() % n), *r2 = X.row(g() % n); int used = 0; double w = std::pow(10.0, U(-3, 0)) * scale; if (g() % 3 == 0) w = std::floor(U(0, 6));
        for (int j = 0; j < d; j++) { if (g() % 3 == 0 && !(j == d - 1 && !used)) continue; used++; q.has[j] = g() % 5 == 0 ? 1 : g() % 5 == 0 ? 2 : 3; if (q.pred == MIXED) q.has[j] |= (g() % 4) << 2; int kind = g() % 4;
          if (kind == 0) { q.a[j] = r[j]; q.b[j] = r[d + j]; } else if (kind == 1) { q.a[j] = std::min(r[j], r2[j]); q.b[j] = std::max(r[d + j], r2[d + j]); } else if (kind == 2) { q.a[j] = (float)(r[j] - w); q.b[j] = (float)(r[d + j] + w); } else { float c = 0.5f * (r[j] + r[d + j]); q.a[j] = q.b[j] = c; }
          if (q.b[j] < q.a[j]) std::swap(q.a[j], q.b[j]); }
        Q.push_back(q); } return Q; };
    auto TR = make_q(20), TE = make_q(40); std::vector<std::vector<uint32_t>> truth; for (auto& q : TE) { Test T[MAXT]; int nt = make_tests(q, T); std::vector<uint32_t> a; for (size_t i = 0; i < n; i++) if (exact_pass(X.row(i), d, T, nt)) a.push_back((uint32_t)i); truth.push_back(a); }
    auto dom = domain(X); auto ext = training_extents(X, TR, dom); Answer out;
    for (int corner = 0; corner < 2; corner++) {
      OrderOpt oo; oo.corner = corner; auto ord = build_order(X, ext, dom, oo); { std::set<uint32_t> s(ord.begin(), ord.end()); checks++; if (s.size() != n) { fails++; std::printf("FAIL order is no permutation\n"); } }
      BitIndex I; I.dual = corner; I.set_rows(X, ord); I.shape(false); RamPages rp; auto fill = [&] { size_t np = (n + I.rpp - 1) / I.rpp; rp.v.assign(np * 4096, 0); for (size_t i = 0; i < n; i++) std::memcpy(&rp.v[(i / I.rpp) * 4096 + (i % I.rpp) * 8 * d], I.rows.p + i * 2 * d, 8 * d); };
      BitIndex::Curves cu = I.curves(TE);
      for (int pol = 0; pol < 22; pol++) {
        char what[64]; std::snprintf(what, 64, "tree %c policy %d", corner ? 'C' : 'R', pol);
        for (int L = (int)I.lv.size() - 1; L >= 0; L--) {
          if (pol < 3) { I.code_equal(L, pol == 0 ? 0 : pol == 1 ? 3 : 11); continue; }
          if (pol == 9) { std::vector<int> x(2 * I.lv[L].P); for (auto& y : x) y = (int)(g() % 9); I.code_fixed(L, x); continue; }
          if (pol == 10) { I.code_atree(L, dom, 7.0 * d); continue; }
          if (pol >= 13) { if (L > 0) { I.code_equal(L, 8); continue; } const double S = (4 + seed % 5) * d;
            if (pol <= 16) { auto kd = pol == 14 ? BitIndex::SEPARATE : BitIndex::PAIRS; Ways w{pol != 14, pol == 13 || pol == 16}; auto tu = I.tune(TR, dom, kd, w, pol == 16, S, 0.05); if (pol == 16) I.code_priced(0, I.column_weights(I.column_shares(TR, dom, tu.rule), dom, tu.prior), kd, 0, S, 14, w); else { AllocOpt a; a.sm = tu.sm; a.eps = tu.eps; a.prior = tu.prior; a.back = seed % 3 ? tu.rule : seed / 3 % 3; I.code_priced(0, I.weights(0, TR, dom, a), kd, 0, S, 14, w); } }
            else if (pol == 17) I.code_deal(S, 14, [&](size_t, int) { return 1.0; }); else if (pol == 18) I.code_deal(S, 14, [&](size_t v, int q) { return 1.0 + (double)((v * 7 + q * 13) % 11); });
            else { I.unsort(); const Level& Z = I.lv[0]; std::vector<Choice> ch(Z.blocks * d); std::vector<int32_t> q(4 * (GRID + 1));             // any mixture of ways: 19 without, 20 and 21 with a sorted side
              for (size_t v = 0; v < Z.blocks; v++) { int sp = pol == 19 ? -1 : (int)(g() % (d + 1)); for (int p = 0; p < d; p++) { float f[4]; I.frames(0, v, p, f); I.drange(0, v, p, f, q.data(), q.data() + 2 * (GRID + 1)); int c1 = BitIndex::side_cap(f[0], f[1], I.whole[p], 14), c2 = BitIndex::side_cap(f[2], f[3], I.whole[p], 14); Choice c{0, 0, 0, 0}; int base = g() % 2; if (!((base ? c2 : c1) > 0) && (base ? c1 : c2) > 0) base = 1 - base; int cb = base ? c2 : c1, co = base ? c1 : c2;
                    c.base = base; c.b = g() % (cb + 1); if (p == sp && cb > 0) { c.srt = 1; c.b = 1 + g() % cb; } if ((g() % 2 && !I.same[p]) || q[base * (GRID + 1) + c.b] <= -2000000000 || q[(2 + base) * (GRID + 1) + c.b] >= 2000000000) { c.sh = APART; c.c = g() % (co + 1); } else { c.sh = I.same[p] ? 0 : g() % 6; c.c = BitIndex::bitlen(((int64_t)q[(2 + base) * (GRID + 1) + c.b] - q[base * (GRID + 1) + c.b]) >> c.sh); while (c.c > GRID) { c.sh++; c.c = BitIndex::bitlen(((int64_t)q[(2 + base) * (GRID + 1) + c.b] - q[base * (GRID + 1) + c.b]) >> c.sh); } } ch[v * d + p] = c; } }
              I.lv[0].sep = false; I.encode(0, &ch, nullptr); }
            continue; }
          AllocOpt a; a.agnostic = pol == 4 || pol == 12; a.eps = pol == 5 ? 0 : 0.2; auto W = I.weights(L, TR, dom, a); if (pol == 12) for (auto* w : {&W.n1, &W.n2}) for (float& x : *w) x = x > 0 ? 1.0f : 0.0f;
          if (pol == 11) { I.code_dims(L, W, 9.0 * d); continue; }
          if (pol == 7) I.code_priced(L, W, BitIndex::SEPARATE, 0, 5.0 * d); else if (pol == 8) I.code_priced(L, W, BitIndex::EQUAL_PER_BLOCK, 0, 6.0 * d); else I.code_priced(L, W, BitIndex::PAIRS, pol == 6 ? 1e-6 : 0, pol == 6 ? 0 : pol == 3 ? 2.0 * d : 7.0 * d);
        }
        { // certificate: counts from the curves = brute-force counts on the real codes; both floors are below the open sides
          double S = I.code_bits(), U = (double)I.open_sides(TE), F0 = I.floor_open(cu, S, false), F1 = I.floor_open(cu, S, true), F2 = I.floor_open(cu, S, true, true); const bool srt = !I.lv[0].srt.empty(); u64 lin = I.first_order_sides(cu), brute = 0; const Level& L = I.lv[0];
          for (auto& q : TE) { Test T[MAXT], R[MAXT]; int nt = make_tests(q, T); for (size_t v = 0; v < L.blocks; v++) { int k = classify(L.box.data() + v * 4 * d, d, T, nt, R, false); if (k <= 0) continue; std::vector<Plane> pt(k), pf(k); Stats st; for (int i = 0; i < k; i++) eval_test(L, v, R[i].dim, R[i].corner, R[i].ge, R[i].t, pt[i], pf[i], st);
              for (size_t x = v * BN; x < std::min(n, (v + 1) * (size_t)BN); x++) { int o = (int)(x - v * BN); auto bit = [&](const Plane& p) { return p.w[o >> 6] >> (o & 63) & 1; };
                for (int i = 0; i < k; i++) { int s = I.side(R[i]); bool firsttest = true, others = true, open = false, fals = false; for (int g2 = 0; g2 < k; g2++) if (I.side(R[g2]) == s) { if (g2 < i) firsttest = false; open |= !bit(pt[g2]) && !bit(pf[g2]); fals |= bit(pf[g2]); } else others &= exact_pass(I.rows.p + x * 2 * d, d, R + g2, 1); if (firsttest && others && open && !fals) brute++; } } } }
          checks += 3; if (lin != brute) { fails++; std::printf("FAIL counts %s: curves %llu, brute force %llu\n", what, (unsigned long long)lin, (unsigned long long)brute); }
          if (lin > U || F2 > U * (1 + 1e-9) + 1e-6 || F2 > lin * (1 + 1e-9) + 1e-6 || F2 > F1 * (1 + 1e-9) + 1e-6 || F1 > F0 * (1 + 1e-9) + 1e-6 || (!srt && F1 > lin * (1 + 1e-9) + 1e-6)) { fails++; std::printf("FAIL certificate %s: floor %.3f all codes %.3f, first order %llu, open sides %.0f, bits %.2f\n", what, F0, F1, (unsigned long long)lin, U, S); }
          if (L.sep && F0 > lin * (1 + 1e-9) + 1e-6) { fails++; std::printf("FAIL separate floor %s\n", what); } floorsum += F2; sortedsum += srt; sidesum += U; }
        fill();
        for (int paged = 0; paged < 2; paged++) { I.src = paged ? &rp : nullptr; for (size_t q = 0; q < TE.size(); q++) { Stats s; I.search(TE[q], out, s); opens += s.open; sures += s.sure; compare_answers(what, out, I.order, truth[q], seed, (int)q); } } I.src = nullptr;
        if (pol % 4 == 1) { PackedPages P; P.build(I.rows.p, n, d, I.whole); RamPages pp; pp.v.assign(P.data.p, P.data.p + P.data.n); I.packed = &P; for (int paged = 0; paged < 2; paged++) { I.src = paged ? &pp : nullptr; for (size_t q = 0; q < TE.size(); q++) { Stats s; I.search(TE[q], out, s); compare_answers("packed pages", out, I.order, truth[q], seed, (int)q); } } I.src = nullptr; I.packed = nullptr; }
      }
      for (int leaf : {16, 200}) { OrderOpt o2; o2.corner = corner; o2.leaf = leaf; o2.fan = 16; auto or2 = build_order(X, ext, dom, o2); PackedPages P; ExactTree E; E.build_packed(X, or2, 16, corner, P); RamPages pp; pp.v.assign(P.data.p, P.data.p + P.data.n); E.src = &pp; for (int paged = 0; paged < 2; paged++) { E.leaf_on_disk = paged; for (size_t q = 0; q < TE.size(); q++) { Stats s; E.search(TE[q], out, s); compare_answers("tree with packed leaves", out, or2, truth[q], seed, (int)q); } } }
      for (int leaf : {16, 85, 512}) { OrderOpt o2; o2.corner = corner; o2.leaf = leaf; o2.fan = 16; auto or2 = build_order(X, ext, dom, o2); ExactTree E; E.build(X, or2, leaf, 16, corner); for (size_t q = 0; q < TE.size(); q++) { Stats s; E.search(TE[q], out, s); compare_answers("exact tree", out, or2, truth[q], seed, (int)q); } if (leaf == 512) { E.no_dir = true; for (size_t q = 0; q < TE.size(); q++) { Stats s; E.search(TE[q], out, s); compare_answers("scan", out, or2, truth[q], seed, (int)q); } } }
    }
  }
  std::printf("checks %llu  failures %llu  open boxes %llu  decided without exact values %llu\n", (unsigned long long)checks, (unsigned long long)fails, (unsigned long long)opens, (unsigned long long)sures);
  std::printf("indexes with sorted blocks: %d\n", sortedsum); std::printf("certificate: open sides %.0f, lower bound %.0f over all codes, in all runs\n", sidesum, floorsum);
  std::puts(fails ? "RESULT: FAIL" : "RESULT: PASS"); return fails ? 1 : 0;
}
