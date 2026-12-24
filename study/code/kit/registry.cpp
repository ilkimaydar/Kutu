// Names of all methods, and the common file formats.
#include "core.hpp"
namespace boxb {
#define F(x) std::unique_ptr<Index> make_##x();
F(str) F(hilbert) F(tgs) F(atree) F(crtree) F(iqtree) F(colscan) F(colscan8) F(zonemap) F(qdtree) F(grid2l) F(hint)
#undef F
std::unique_ptr<Index> make_boost(bool pack, bool native);
std::vector<std::string> index_names() {
  return {
#ifndef NO_BOOST
      "rstar", "bpack",
#endif
      "str", "hilbert", "tgs", "atree", "crtree", "iqtree", "grid2l", "hint", "zonemap", "qdtree", "colscan", "colscan8"};
}
std::unique_ptr<Index> make_index(const std::string& s) {
#define F(x) if (s == #x) return make_##x();
  F(str) F(hilbert) F(tgs) F(atree) F(crtree) F(iqtree) F(colscan) F(colscan8) F(zonemap) F(qdtree) F(grid2l) F(hint)
#undef F
#ifndef NO_BOOST
  if (s == "rstar") return make_boost(false, false);
  if (s == "bpack") return make_boost(true, false);
  if (s == "rstar-native") return make_boost(false, true);
  if (s == "bpack-native") return make_boost(true, true);
#endif
  throw std::runtime_error("unknown method " + s);
}

namespace {
struct File {
  FILE* f; File(const std::string& p, const char* m) : f(fopen(p.c_str(), m)) { if (!f) throw std::runtime_error("cannot open " + p); }
  ~File() { if (f) fclose(f); }
  void w(const void* p, size_t n) { if (n && fwrite(p, 1, n, f) != n) throw std::runtime_error("write failed"); }
  void r(void* p, size_t n) { if (n && fread(p, 1, n, f) != n) throw std::runtime_error("file too short"); }
};
void head(File& f, const char* magic, uint32_t& d, uint64_t& n) {
  char m[8]; uint32_t z; f.r(m, 8); if (memcmp(m, magic, 8)) throw std::runtime_error("wrong magic"); f.r(&d, 4); f.r(&z, 4); f.r(&n, 8);
  if (d == 0 || d > 65535) throw std::runtime_error("bad dimension");
}
}  // namespace
void write_boxes(const std::string& p, const BoxSet& b) {
  File f(p, "wb"); uint32_t d = b.d, z = 0; uint64_t n = b.n; f.w("BOXB0001", 8); f.w(&d, 4); f.w(&z, 4); f.w(&n, 8); f.w(b.lo.data(), 4 * b.lo.size()); f.w(b.hi.data(), 4 * b.hi.size());
}
BoxSet read_boxes(const std::string& p) {
  File f(p, "rb"); uint32_t d; uint64_t n; head(f, "BOXB0001", d, n); BoxSet b; b.resize((int)d, n); f.r(b.lo.data(), 4 * b.lo.size()); f.r(b.hi.data(), 4 * b.hi.size()); return b;
}
void write_queries(const std::string& p, int d, const std::vector<Query>& q) {
  File f(p, "wb"); uint32_t D = d, z = 0; uint64_t n = q.size(); f.w("BOXQ0001", 8); f.w(&D, 4); f.w(&z, 4); f.w(&n, 8);
  for (auto& x : q) { uint32_t a = x.pred, k = (uint32_t)x.dims.size(); f.w(&a, 4); f.w(&k, 4); f.w(x.dims.data(), 2 * k); f.w(x.lo.data(), 4 * D); f.w(x.hi.data(), 4 * D); }
}
std::vector<Query> read_queries(const std::string& p, int& d) {
  File f(p, "rb"); uint32_t D; uint64_t n; head(f, "BOXQ0001", D, n); d = (int)D; std::vector<Query> q;
  for (uint64_t i = 0; i < n; i++) { Query x; uint32_t a, k; f.r(&a, 4); f.r(&k, 4); if (a > 3 || k > D) throw std::runtime_error("bad query"); x.pred = (Pred)a; x.dims.resize(k); x.lo.resize(D); x.hi.resize(D); f.r(x.dims.data(), 2 * k); f.r(x.lo.data(), 4 * D); f.r(x.hi.data(), 4 * D); q.push_back(x); }
  return q;
}
}  // namespace boxb
