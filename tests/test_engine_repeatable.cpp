// test_engine_repeatable.cpp - the same boxes, queries and rule give the same settings with the same cost to the last digit, and the same index, every byte of it, whatever the number of threads (1) and whatever rule ran on the blocks before (2).
// g++ -O2 -march=native -std=c++17 -fopenmp -pthread -o t test_engine_repeatable.cpp && ./t        (in the folder of boxbits.hpp; half a minute on two processors). The engine of the first runs (study/code/boxbits.hpp) fails both parts, which shows that the test can find the fault.
#include "boxbits.hpp"
#include <array>
#include <memory>
#include <omp.h>
using namespace bb;
struct Case { Boxes X; std::vector<Query> Q; std::vector<float> dom; std::vector<uint32_t> ord; };
static Case make(int seed) {
  std::mt19937_64 g(seed); auto U = [&](double a, double b) { return a + (b - a) * std::uniform_real_distribution<double>(0, 1)(g); }; const int d = 4; Case c; Boxes& X = c.X; X.d = d; X.n = 2500; X.v.resize(X.n * 2 * d);
  for (size_t i = 0; i < X.n; i++) for (int j = 0; j < d; j++) { double l = U(0, 1), e = std::exp(U(-9, -3)); X.v[i * 2 * d + j] = (float)l; X.v[i * 2 * d + d + j] = (float)(l + e); }
  for (int k = 0; k < 60; k++) { Query q; q.pred = 0; q.a.assign(d, 0); q.b.assign(d, 0); q.has.assign(d, 0); const float* r = X.row(g() % X.n); for (int j = 0; j < d; j++) if ((int)(g() % d) != j) { double w = U(0.01, 0.2); q.has[j] = 3; q.a[j] = (float)(r[j] - w / 2); q.b[j] = (float)(r[j] + w / 2); } c.Q.push_back(q); }
  c.dom = domain(X); c.ord = build_order(X, training_extents(X, c.Q, c.dom), c.dom, OrderOpt()); return c;
}
struct Sum { u64 h = 1469598103934665603ull; void add(const void* p, size_t n) { const unsigned char* c = (const unsigned char*)p; for (size_t i = 0; i < n; i++) { h ^= c[i]; h *= 1099511628211ull; } } };
static u64 bytes_of(const BitIndex& I) {                 // checksum of the codes, headers, frames, the order of the boxes and the exact rows
  Sum s; for (auto& L : I.lv) { for (auto& h : L.h) { s.add(&h.a, 4); s.add(&h.s, 4); s.add(&h.off0, 4); s.add(&h.code, 2); s.add(&h.at, 2); } s.add(L.off.data(), 4 * L.off.size()); s.add(L.pl.p, L.pl.n * sizeof(Plane)); s.add(L.box.data(), 4 * L.box.size()); s.add(L.srt.data(), L.srt.size()); }
  s.add(I.order.data(), 4 * I.order.size()); s.add(I.rows.p, I.n * 8 * I.d); return s.h;
}
// rule 0: our codes with one sorted side per block; 1: without it; 2: one learned weight per dimension
static u64 code(BitIndex& I, const Case& c, int rule, std::string& note) {
  const int d = c.X.d; const double S = 10.0 * d; const Ways w{true, rule == 0}; auto t = I.tune(c.Q, c.dom, BitIndex::PAIRS, w, rule == 2, S, 0.05); char z[160]; std::snprintf(z, 160, "rule %d background %d sm %g eps %g prior %g cost %.17g", rule, t.rule, t.sm, t.eps, t.prior, t.held); note = z;
  if (rule == 2) I.code_priced(0, I.column_weights(I.column_shares(c.Q, c.dom, t.rule), c.dom, t.prior), BitIndex::PAIRS, 0, S, 15, w); else { AllocOpt a; a.sm = t.sm; a.eps = t.eps; a.prior = t.prior; a.back = t.rule; I.code_priced(0, I.weights(0, c.Q, c.dom, a), BitIndex::PAIRS, 0, S, 15, w); }
  return bytes_of(I);
}
int main() {
  std::setvbuf(stdout, nullptr, _IONBF, 0); int checks = 0, fails[2] = {0, 0};
  for (int seed : {1, 2, 4}) {
    const Case c = make(seed); auto fresh = [&] { std::unique_ptr<BitIndex> I(new BitIndex); I->set_rows(c.X, c.ord); I->shape(false); for (int L = (int)I->lv.size() - 1; L > 0; L--) I->code_equal(L, 8); return I; };
    u64 want[3]; std::string note[3], n2; omp_set_num_threads(1); for (int r = 0; r < 3; r++) { auto I = fresh(); want[r] = code(*I, c, r, note[r]); }
    for (int th : {2, 3, 8}) { omp_set_num_threads(th); for (int r = 0; r < 3; r++) { auto I = fresh(); checks++; if (code(*I, c, r, n2) != want[r] || n2 != note[r]) { fails[0]++; std::printf("FAIL threads: case %d, %d threads, %s instead of %s\n", seed, th, n2.c_str(), note[r].c_str()); } } }
    for (auto turn : {std::array<int, 4>{0, 1, 2, 0}, std::array<int, 4>{0, 2, 1, 0}, std::array<int, 4>{2, 0, 1, 2}}) { auto I = fresh(); for (int r : turn) { checks++; if (code(*I, c, r, n2) != want[r] || n2 != note[r]) { fails[1]++; std::printf("FAIL order of the rules: case %d, %s instead of %s\n", seed, n2.c_str(), note[r].c_str()); } } }
  }
  std::printf("checks %d; failures: number of threads %d, order of the rules %d\n", checks, fails[0], fails[1]); const bool bad = fails[0] + fails[1] > 0; std::puts(bad ? "RESULT: FAIL" : "RESULT: PASS"); return bad;
}
