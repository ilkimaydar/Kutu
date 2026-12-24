// case.cpp - looks for one real block and one real request that show the idea of the manuscript, and counts for every block of a set how many
// logged query limits cut through each of its sides. Uses the engine of the design step (boxbits.hpp, version 9 of BOX-03c) unchanged: same order, blocks, weights and codes as bbcli.
// Ours is the rule 'autou' of bbcli: bits by cuts, second corner from the first or apart, constants tuned on held-out training queries, NOT sorted, because sorting would move the rows of the block.
// Equal bits are computed twice: for every side, and as rule 'eqv' of bbcli, the same bits per box shared only by the sides that vary in the block (a side with one value needs none).
// usage: case DATA TRAIN TEST OUT S(bits per box, ours) EQ(bits per side, equal) MAXTRAIN NCAND MINSIDES
// Files: OUT.sides.bin (all blocks), OUT.pairs.bin (all request and block pairs that qualify), OUT.cand.bin (blocks in full), OUT.json (sizes and layout)
#include "boxbits.hpp"
#include <fstream>
#include <map>
#include <set>
using namespace bb;
static Boxes read_boxes(const std::string& f) { std::ifstream in(f, std::ios::binary); int64_t n, d; in.read((char*)&n, 8); in.read((char*)&d, 8); Boxes X; X.n = n; X.d = (int)d; X.v.resize(n * 2 * d); in.read((char*)X.v.data(), X.v.size() * 4); if (!in) throw std::runtime_error("short file " + f); return X; }
static std::vector<Query> read_queries(const std::string& f) { std::ifstream in(f, std::ios::binary); int64_t q, d; in.read((char*)&q, 8); in.read((char*)&d, 8); std::vector<Query> Q(q); for (auto& x : Q) { x.a.resize(d); x.b.resize(d); x.has.resize(d); in.read((char*)&x.pred, 1); in.read((char*)x.has.data(), d); in.read((char*)x.a.data(), 4 * d); in.read((char*)x.b.data(), 4 * d); } if (!in) throw std::runtime_error("short file " + f); return Q; }
struct Pair { int32_t q, v, undecided, sides_uncut, max_cut, pass, open_eq, open_ours, reach, open_fair; };
static int popc(const Plane& p) { int c = 0; for (int w = 0; w < WD; w++) c += __builtin_popcountll(p.w[w]); return c; }
int main(int argc, char** argv) {
  if (argc < 10) return 2;
  Boxes X = read_boxes(argv[1]); std::vector<Query> TR = read_queries(argv[2]), TE = read_queries(argv[3]); std::string out = argv[4]; const double S = std::stod(argv[5]); const int EQ = std::stoi(argv[6]); { const size_t mt = std::stoul(argv[7]), q = TR.size(); if (q > mt) { for (size_t i = 0; i < mt; i++) TR[i] = TR[i * q / mt]; TR.resize(mt); } }      // evenly over the log, as in bbcli.cpp
  const int NC = std::stoi(argv[8]), MINS = std::stoi(argv[9]);
  const int d = X.d; std::vector<float> dom = domain(X); auto ext = training_extents(X, TR, dom); { std::vector<std::vector<float>> e; const size_t k = 64, q = ext.size(); if (q > k) { for (size_t i = 0; i < k; i++) e.push_back(ext[i * q / k]); ext = e; } }      // packing as in bbcli.cpp
  AllocOpt ao; OrderOpt oo; oo.corner = false; oo.leaf = BN; oo.fan = BN;
  BitIndex I; I.dual = false; { auto ord = build_order(X, ext, dom, oo); I.set_rows(X, ord); } I.shape(false); for (int L = (int)I.lv.size() - 1; L > 0; L--) I.code_equal(L, 8);
  const size_t B = I.lv[0].blocks; std::fprintf(stderr, "ordered %zu boxes, %zu blocks\n", X.n, B);
  const Ways ways{true, false}; const auto tuned = I.tune(TR, dom, BitIndex::PAIRS, ways, false, S, 0.05); ao.sm = tuned.sm; ao.eps = tuned.eps; ao.prior = tuned.prior; ao.back = tuned.rule;       // the call of rule 'autou' in bbcli.cpp
  std::fprintf(stderr, "tuned: background %d, spread %g, share of the background %g, insurance %g, held-out pages %.3f (start %.3f), %d choices tried\n", tuned.rule, tuned.sm, tuned.eps, tuned.prior, tuned.held, tuned.held_default, tuned.tried);
  Weights W = I.weights(0, TR, dom, ao);
  // counts per block and side: every logged limit inside the range of the side; the same for requests that reach the block; the latter weighted by the share of boxes that pass the other tests exactly
  std::vector<uint16_t> raw(B * 2 * d, 0), rch(B * 2 * d, 0); std::vector<float> wex(B * 2 * d, 0); std::vector<uint16_t> nreach(B, 0);
#pragma omp parallel for schedule(dynamic, 16)
  for (size_t v = 0; v < B; v++) { const float* b = I.lv[0].box.data() + v * 4 * d; Test T[MAXT], R[MAXT]; size_t s = v * BN, e = std::min(I.n, s + BN); std::vector<uint8_t> ok;
    for (auto& q : TR) { int nt = make_tests(q, T); for (int i = 0; i < nt; i++) { int j = T[i].dim, c = T[i].corner; float lo = b[c * 2 * d + j], hi = b[c * 2 * d + d + j]; bool cut = T[i].ge ? (lo < T[i].t && T[i].t <= hi) : (lo <= T[i].t && T[i].t < hi); if (cut) raw[v * 2 * d + I.side(T[i])]++; }
      int k = classify(b, d, T, nt, R, false); if (k < 0) continue; nreach[v]++; if (k == 0) continue;
      ok.assign((e - s) * k, 0); std::vector<int> bad(e - s, 0); for (size_t i = s; i < e; i++) { const float* r = I.rows.p + i * 2 * d; for (int t = 0; t < k; t++) { float x = r[R[t].corner * d + R[t].dim]; bool y = R[t].ge ? x >= R[t].t : x <= R[t].t; ok[(i - s) * k + t] = y; bad[i - s] += !y; } }
      for (int t = 0; t < k; t++) { size_t z = 0; for (size_t i = 0; i < e - s; i++) z += bad[i] - (ok[i * k + t] ? 0 : 1) == 0; int sd = I.side(R[t]); rch[v * 2 * d + sd]++; wex[v * 2 * d + sd] += (float)z / (float)(e - s); } } }
  // answers of the test requests, to keep those with a moderate number
  std::vector<Pair> P; std::vector<uint32_t> ans(TE.size(), 0);
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t q = 0; q < TE.size(); q++) { Test T[MAXT]; int nt = make_tests(TE[q], T); uint32_t c = 0; for (size_t i = 0; i < I.n; i++) c += exact_pass(I.rows.p + i * 2 * d, d, T, nt); ans[q] = c; }
  I.code_equal(0, EQ); double bits_eq = I.code_bits();
#pragma omp parallel for schedule(dynamic, 1)
  for (size_t q = 0; q < TE.size(); q++) { Test T[MAXT], R[MAXT]; int nt = make_tests(TE[q], T); std::set<int> dims; for (int i = 0; i < nt; i++) dims.insert(T[i].dim); if ((int)dims.size() < MINS || ans[q] == 0 || ans[q] > 0.01 * I.n) continue; Stats st; std::vector<Pair> mine;
    for (size_t v = 0; v < B; v++) { int k = classify(I.lv[0].box.data() + v * 4 * d, d, T, nt, R, false); if (k <= 0) continue; std::set<int> u; for (int i = 0; i < k; i++) u.insert(R[i].dim); if ((int)u.size() < MINS) continue; Plane cand, sure; int op = 0; if (I.masks(0, v, R, k, cand, sure, st)) { Plane o; o.v() = cand.v() & ~sure.v(); op = popc(o); }
      int zero = 0, mx = 0; for (int s = 0; s < 2 * d; s++) { if (s >= d && I.lv[0].same[s - d]) continue; zero += rch[v * 2 * d + s] == 0; mx = std::max<int>(mx, rch[v * 2 * d + s]); } int ps = 0; for (size_t i = v * BN; i < std::min(I.n, (v + 1) * (size_t)BN); i++) ps += exact_pass(I.rows.p + i * 2 * d, d, T, nt);
      mine.push_back(Pair{(int32_t)q, (int32_t)v, (int32_t)u.size(), zero, mx, ps, op, 0, nreach[v], 0}); }
#pragma omp critical
    P.insert(P.end(), mine.begin(), mine.end()); }
  auto count = [&](int32_t Pair::*to) {
#pragma omp parallel for schedule(dynamic, 64)
    for (size_t z = 0; z < P.size(); z++) { Test T[MAXT], R[MAXT]; int nt = make_tests(TE[P[z].q], T); Stats st; int k = classify(I.lv[0].box.data() + (size_t)P[z].v * 4 * d, d, T, nt, R, false); Plane cand, sure; if (I.masks(0, P[z].v, R, k, cand, sure, st)) { Plane o; o.v() = cand.v() & ~sure.v(); P[z].*to = popc(o); } } };
  // equal bits, fair (rule 'eqv' of bbcli): the sides that vary in the block share all bits of the box; whole numbers stop when every number has its cell
  std::vector<uint8_t> one(B * 2 * d, 0), fair(B * 2 * d, 0); const int H = 2 * d;
  for (size_t v = 0; v < B; v++) for (int p = 0; p < d; p++) { float f[4]; I.frames(0, v, p, f); bool sm = I.lv[0].same[p]; one[v * H + p] = !(f[1] > f[0]); one[v * H + p + d] = sm ? 2 : !(f[3] > f[2]); }
  I.code_deal(S, 14, [](size_t, int) { return 1.0; }); for (size_t i = 0; i < B * H; i++) { fair[i] = (uint8_t)hb(I.lv[0].h[i]); if (one[i] && fair[i]) throw std::runtime_error("bits on a side with one value"); } double bits_fair = I.code_bits(); count(&Pair::open_fair);
  double used = I.code_priced(0, W, BitIndex::PAIRS, 0, S, 14, ways); if (!I.perm.empty()) throw std::runtime_error("rows were sorted"); count(&Pair::open_ours); const double price = I.last_price;
  std::sort(P.begin(), P.end(), [](const Pair& a, const Pair& b) { return a.q != b.q ? a.q < b.q : a.v < b.v; });
  // candidates: the example must show a TYPICAL gain, not the best one. rho = open boxes of ours / open boxes of equal bits (shared by the sides that vary), pooled over all pairs of a request and a block;
  // only pairs within a factor of 1.5 of rho qualify, and only blocks in which our code is not larger than the equal one (at least 0.85 S, at most S bits per box), because the price also moves bits between blocks. Among them: several sides in doubt, some sides that nobody cuts, at least one side that many cut; at most two per request and one per block
  std::vector<double> room(B, 0); for (size_t v = 0; v < B; v++) for (int q = 0; q < d; q++) { const Hdr& h = I.lv[0].h[v * d + q]; room[v] += hb(h) + hc(h); } auto fits = [&](const Pair& p) { return room[p.v] <= S && room[p.v] >= 0.85 * S; };
  double so = 0, sf = 0; for (auto& p : P) { so += p.open_ours; sf += p.open_fair; } const double rho = so / std::max(sf, 1.0); auto off = [&](const Pair& p) { return std::fabs(std::log((p.open_ours + 0.5) / (p.open_fair + 0.5)) - std::log(rho)); }; size_t near = 0; for (auto& p : P) near += p.open_fair >= 12 && off(p) <= std::log(1.5) && fits(p);
  std::vector<size_t> id(P.size()); std::iota(id.begin(), id.end(), 0); auto score = [&](const Pair& p) { return -1.5 * off(p) + 0.2 * std::log(1.0 + p.open_fair) + 0.5 * std::min(p.undecided, 4) + 0.35 * std::log(1.0 + p.max_cut) + 0.06 * p.sides_uncut + (p.pass > 0 ? 0.3 : 0); };
  std::stable_sort(id.begin(), id.end(), [&](size_t a, size_t b) { return score(P[a]) > score(P[b]); }); std::vector<Pair> C; std::map<int, int> perq; std::set<int> usedv; for (size_t i : id) { const Pair& p = P[i]; if (p.open_fair < 12 || p.sides_uncut < 3 || off(p) > std::log(1.5) || !fits(p)) continue; if (perq[p.q] >= 2 || usedv.count(p.v)) continue; perq[p.q]++; usedv.insert(p.v); C.push_back(p); if ((int)C.size() >= NC) break; }
  std::vector<uint8_t> opened(C.size() * 2 * BN, 0); auto mark = [&](int which) { for (size_t z = 0; z < C.size(); z++) { Test T[MAXT], R[MAXT]; int nt = make_tests(TE[C[z].q], T); Stats st; int k = classify(I.lv[0].box.data() + (size_t)C[z].v * 4 * d, d, T, nt, R, false), c = 0; Plane cand, sure;
      if (I.masks(0, C[z].v, R, k, cand, sure, st)) for (int i = 0; i < BN; i++) { bool o = ((cand.w[i / 64] & ~sure.w[i / 64]) >> (i % 64)) & 1; opened[(z * 2 + which) * BN + i] = o; c += o; } if (c != (which ? C[z].open_ours : C[z].open_fair)) throw std::runtime_error("open boxes of a proposed block differ"); } };
  mark(1);
  auto put = [&](const std::string& f, auto... parts) { std::ofstream o(f, std::ios::binary); (o.write((const char*)parts.first, parts.second), ...); };
  std::vector<uint8_t> code(B * d * 4); for (size_t i = 0; i < B * d; i++) { const Hdr& h = I.lv[0].h[i]; code[i * 4] = hbase(h); code[i * 4 + 1] = hb(h); code[i * 4 + 2] = hc(h); code[i * 4 + 3] = hs(h); }
  I.lv[0].sep = true; I.encode(0, nullptr, &fair); mark(0);
  typedef std::pair<const void*, size_t> PV;
  put(out + ".sides.bin", PV{nreach.data(), B * 2}, PV{raw.data(), B * 4 * d}, PV{rch.data(), B * 4 * d}, PV{wex.data(), B * 8 * d}, PV{W.n1.data(), B * d * 4}, PV{W.n2.data(), B * d * 4}, PV{code.data(), code.size()}, PV{one.data(), one.size()}, PV{fair.data(), fair.size()});
  put(out + ".pairs.bin", PV{P.data(), P.size() * sizeof(Pair)}); put(out + ".answers.bin", PV{ans.data(), ans.size() * 4});
  PackedPages PK; PK.build(I.rows.p, I.n, d, I.whole);       // the exact boxes in pages packed without loss, as in BOX-03c; the page of every box of a proposed block is written, counted from the page of its first box
  std::ofstream c(out + ".cand.bin", std::ios::binary); size_t zc = 0; for (auto& p : C) { c.write((const char*)&p, sizeof p); size_t s = (size_t)p.v * BN, e = std::min(I.n, s + BN); int32_t m = (int32_t)(e - s); c.write((const char*)&m, 4); c.write((const char*)(I.order.data() + s), 4 * m); c.write((const char*)(I.rows.p + s * 2 * d), (size_t)m * 8 * d); c.write((const char*)&opened[zc * 2 * BN], 2 * BN); zc++; std::vector<int32_t> pg(BN, -1); uint32_t first = PK.page_of((uint32_t)s, 0), g = first; for (int i = 0; i < m; i++) { g = PK.page_of((uint32_t)(s + i), g); pg[i] = (int32_t)(g - first); } c.write((const char*)pg.data(), 4 * BN); }
  std::ofstream j(out + ".json"); j << "{\"n\":" << X.n << ",\"d\":" << d << ",\"blocks\":" << B << ",\"train_used\":" << TR.size() << ",\"test\":" << TE.size() << ",\"bits_equal\":" << bits_eq << ",\"bits_fair\":" << bits_fair << ",\"bits_ours\":" << used << ",\"price\":" << price << ",\"spread\":" << tuned.sm << ",\"background\":" << tuned.rule << ",\"share_of_background\":" << tuned.eps << ",\"insurance\":" << tuned.prior << ",\"held_out_pages\":" << tuned.held << ",\"held_out_pages_start\":" << tuned.held_default << ",\"choices_tried\":" << tuned.tried << ",\"packed_bits_per_box\":" << 4096.0 * 8 * PK.pages() / X.n << ",\"pairs\":" << P.size() << ",\"candidates\":" << C.size() << ",\"pooled_gain\":" << rho << ",\"pairs_with_typical_gain\":" << near << ",\"same\":["; for (int q = 0; q < d; q++) j << (q ? "," : "") << (int)I.lv[0].same[q]; j << "],\"whole\":["; for (int q = 0; q < d; q++) j << (q ? "," : "") << (int)I.whole[q];
  j << "],\"layout\":\"sides.bin: nreach u16[B]; raw u16[B][2d]; reach u16[B][2d]; weight_exact f32[B][2d]; n1 f32[B][d]; n2 f32[B][d]; code u8[B][d][4] = base,b,c,shift (31: the second corner has c bits in its own frame); one u8[B][2d] = 1 if the side holds one value in the block, 2 if it is not stored; fair u8[B][2d] = bits of equal bits shared by the sides that vary. pairs.bin: i32[10] = request, block, undecided dimensions, sides without a cut, largest cut count, answers in the block, open equal, open ours, requests that reach the block, open equal fair. cand.bin per block: pair i32[10], m i32, ids u32[m], rows f32[m][2d], open u8[2][512] = still open with equal bits (fair), with ours; page i32[512] = packed page of every box, counted from the first\"}";
  std::fprintf(stderr, "pairs %zu, pooled gain %.3f, candidates %zu, bits per box: equal %.1f, equal over the sides that vary %.1f, ours %.1f\n", P.size(), rho, C.size(), bits_eq, bits_fair, used); return 0;
}
