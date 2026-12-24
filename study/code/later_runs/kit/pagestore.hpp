// Page store shared by every method: fixed-size pages, in RAM or in a file read with O_DIRECT.
// Counts logical page reads per level; pins upper levels in RAM up to the memory budget.
//
// Changed for the BOX paper (2026-12-24, the design step), all other files of the kit are untouched copies (box_bench_src.tar.gz, sha256 f1dcd223a590afc9...):
//  - instead of pinning levels, a CLOCK cache of cfg.memory_bytes in front of the file, the same one that every other method of the comparison has (if StoreRule::cache is set);
//  - pages up to StoreRule::gap pages apart are read with one request, at most 1 MB (Seeger, Larson, McFadyen 1993), as for every other method;
//  - the counters also give the number of requests for neighbouring pages (gap 0).
// Added on 2026-12-24 for the revision (the writing step), used only if StoreRule::pack is set:
//  - every page of the program keeps its unpacked content in memory, but takes a place in a file that is packed without loss by the rules of our own pages (one value, offsets to the smallest value, or
//    numbers of a dictionary; a high side also as its difference to the low side; the sides of a point dimension once; no identifiers, because the place of a box names it). read() writes down the pages of
//    4 KB of that file which the call needs (StoreRule::tape). Caches of every size are counted afterwards from these lists, so that one build serves all sizes.
#pragma once
#include <fcntl.h>
#include <unistd.h>
#include "core.hpp"

namespace boxb {

class PageStore;
struct StoreRule { bool cache = false; uint32_t gap = 0;
  bool pack = false; double per_page = 0;                      // boxes in a page of the data set that is packed without loss
  std::vector<uint8_t> whole;                                  // 1: the dimension holds whole numbers
  std::function<std::vector<uint32_t>(const std::vector<float>& rows, size_t n, int d, const std::vector<uint32_t>& parts, size_t most)> tight;      // rows in their order -> first box of every tight page, then n; no page crosses the border of a part
  std::vector<std::vector<uint32_t>> tape; PageStore* last = nullptr; double leaf_bytes = 0;                                                       // leaf_bytes: mean packed bytes of an entry in a leaf of the last tree
};
inline StoreRule& store_rule() { static StoreRule r; return r; }

class PageStore {
 public:
  static constexpr size_t SLACK = 64;       // readable bytes behind every page handed out
  static constexpr size_t MAXRUN = 1 << 20; // largest single read request (1 MB; 256 KiB in the kit)
  explicit PageStore() {}
  PageStore(const PageStore&) = delete;
  PageStore& operator=(const PageStore&) = delete;
  ~PageStore() { if (fd_ >= 0) { close(fd_); unlink(path_.c_str()); } free(buf_); free(mem_); }

  void init(size_t page_size) { P_ = page_size; }
  size_t page_size() const { return P_; }
  size_t count() const { return level_.size(); }
  size_t bytes() const { return count() * P_; }
  size_t pinned_bytes() const { return pinned_n_ * P_; }

  // Build phase: returns zeroed pages; pointers become invalid at the next alloc. Ids are 0,1,2,...
  uint32_t alloc(int level) {
    if (count() == cap_) grow(std::max<size_t>(64, cap_ + cap_ / 2));
    memset(mem_ + count() * P_, 0, P_);
    level_.push_back((uint8_t)level);
    return (uint32_t)(count() - 1);
  }
  void reserve(size_t pages) { if (pages > cap_) grow(pages); }
  uint8_t* page(uint32_t id) { return mem_ + (size_t)id * P_; }
  int level(uint32_t id) const { return level_[id]; }

  // ---- packed file. Lengths of the pages in bytes; a page without a length takes no place and costs no read
  static int bits(uint64_t x) { return x ? 64 - __builtin_clzll(x) : 0; }
  static int64_t image(float x, bool w) { if (w) return (int64_t)x; int32_t q; memcpy(&q, &x, 4); return q < 0 ? (int64_t)INT32_MIN - q : q; }
  static size_t column_bytes(std::vector<int64_t>& z, size_t entry = 4) {      // z is sorted here
    std::sort(z.begin(), z.end()); if (z.empty() || z.front() == z.back()) return 0; size_t u = 1; for (size_t i = 1; i < z.size(); i++) u += z[i] != z[i - 1];
    const size_t a = (z.size() * bits((uint64_t)(z.back() - z.front())) + 7) / 8, b = entry * u + (z.size() * bits(u - 1) + 7) / 8; return std::min(a, b); }
  void set_len(uint32_t id, size_t b, bool cross) { if (len_.size() < count()) { len_.resize(count(), 0); twin_.resize(count(), 0xffffffffu); cross_.resize(count(), 0); } len_[id] = (uint32_t)b; cross_[id] = cross; }
  void twin(uint32_t id, uint32_t of) { set_len(id, 0, true); twin_[id] = of; }
  void in_memory(size_t b) { map_ += b; }                       // bytes that say where the pieces lie; they are paid from the memory of the index
  size_t map_bytes() const { return map_; }
  size_t file_pages() const { return fpages_; }
  void place() { set_len(0, len_.empty() ? 0 : len_[0], len_.empty() ? 0 : cross_[0]); at_.assign(count(), 0); uint64_t o = 0;
    for (size_t i = 0; i < count(); i++) { if (!len_[i]) continue; if (!cross_[i] && (o & 4095) && (o & 4095) + len_[i] > 4096) o = (o + 4095) / 4096 * 4096; at_[i] = o; o += len_[i]; } fpages_ = (size_t)((o + 4095) / 4096); store_rule_last(); }
  void store_rule_last();
  const uint8_t* peek(uint32_t id) const { return mem_ + (size_t)id * P_; }

  void finalize(const BuildConfig& c) {
    mode_ = c.mode;
    if (mode_ == MEM) return;
    if (store_rule().pack) { sim_ = true; place(); return; }
    if (P_ % 512) throw std::runtime_error("disk mode needs page_size multiple of 512");
    path_ = c.path;
    int w = open(path_.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0600);
    if (w < 0) throw std::runtime_error("cannot create " + path_);
    size_t tot = bytes(), off = 0;
    while (off < tot) {
      ssize_t r = write(w, mem_ + off, std::min<size_t>(tot - off, 1 << 26));
      if (r <= 0) { close(w); throw std::runtime_error("page file write failed"); }
      off += (size_t)r;
    }
    fsync(w); close(w);
    fd_ = open(path_.c_str(), O_RDONLY | O_DIRECT); direct_ = fd_ >= 0;
    if (fd_ < 0) fd_ = open(path_.c_str(), O_RDONLY);
    if (fd_ < 0) throw std::runtime_error("cannot open page file");
    if (store_rule().cache) {
      ccap_ = std::max<size_t>(1, std::min(count(), c.memory_bytes / P_)); uint8_t* pm = nullptr; if (posix_memalign((void**)&pm, 4096, ccap_ * P_ + SLACK)) throw std::bad_alloc();
      memset(pm, 0, ccap_ * P_ + SLACK); free(mem_); mem_ = pm; cap_ = 0; pinned_n_ = ccap_; slot_.assign(count(), -1); owner_.assign(ccap_, 0xffffffffu); ref_.assign(ccap_, 0); hand_ = 0;
      bufsz_ = std::max(MAXRUN, P_); if (posix_memalign((void**)&buf_, 4096, bufsz_ + 4096)) throw std::bad_alloc(); memset(buf_, 0, bufsz_ + 4096); return;
    }
    // pin: directory first, then inner levels from the top, then leaves, then exact pages
    pin_.assign(count(), -1);
    size_t room = c.memory_bytes / P_;
    std::vector<int> order{LV_DIR};
    for (int l = 12; l >= 0; l--) order.push_back(l);
    order.push_back(LV_EXACT);
    std::vector<uint8_t*> keep;
    std::vector<size_t> ids;
    for (int l : order) for (size_t i = 0; i < count() && ids.size() < room; i++)
      if (level_[i] == l) { pin_[i] = (int64_t)ids.size(); ids.push_back(i); }
    pinned_n_ = ids.size();
    uint8_t* pm = nullptr;
    if (posix_memalign((void**)&pm, 4096, pinned_n_ * P_ + SLACK)) throw std::bad_alloc();
    memset(pm + pinned_n_ * P_, 0, SLACK);
    for (size_t k = 0; k < ids.size(); k++) memcpy(pm + k * P_, mem_ + ids[k] * P_, P_);
    free(mem_); mem_ = pm; cap_ = pinned_n_;
    bufsz_ = std::max(MAXRUN, P_);
    if (posix_memalign((void**)&buf_, 4096, bufsz_ + 4096)) throw std::bad_alloc();
    memset(buf_, 0, bufsz_ + 4096);
  }

  // Visit pages ids[0..n) (strictly ascending). f(id, const uint8_t* page). In DISK mode adjacent
  // unpinned pages are fetched by one request of at most MAXRUN bytes. NOT re-entrant: f must not
  // call read() on the same store; collect ids first and read afterwards.
  template <class F> void read(const uint32_t* ids, size_t n, Counters& c, F&& f) {
    if (sim_) {
      std::vector<uint32_t> p; for (size_t i = 0; i < n; i++) { const uint32_t x = twin_[ids[i]] != 0xffffffffu ? twin_[ids[i]] : ids[i]; if (!len_[x]) continue; for (uint64_t g = at_[x] >> 12, e = (at_[x] + len_[x] - 1) >> 12; g <= e; g++) p.push_back((uint32_t)g); }
      std::sort(p.begin(), p.end()); p.erase(std::unique(p.begin(), p.end()), p.end()); if (n) c.pages[level_[ids[0]]] += p.size(); if (!p.empty()) store_rule().tape.push_back(std::move(p));
      for (size_t i = 0; i < n; i++) f(ids[i], (const uint8_t*)mem_ + (size_t)ids[i] * P_); return;
    }
    if (mode_ == MEM) {
      for (size_t i = 0; i < n; i++) {
        if (i + 1 < n) __builtin_prefetch(mem_ + (size_t)ids[i + 1] * P_);
        c.pages[level_[ids[i]]]++; f(ids[i], (const uint8_t*)mem_ + (size_t)ids[i] * P_);
      }
      return;
    }
    size_t maxp = bufsz_ / P_;
    if (ccap_) {
      const uint32_t gap = store_rule().gap; uint32_t before = 0; bool any = false;
      for (size_t i = 0; i < n;) {
        if (slot_[ids[i]] >= 0) { const int k = slot_[ids[i]]; ref_[k] = 1; c.pages[level_[ids[i]]]++; f(ids[i], (const uint8_t*)mem_ + (size_t)k * P_); i++; continue; }
        size_t last = i; for (size_t e = i + 1; e < n && ids[e] - ids[i] < maxp; e++) { if (slot_[ids[e]] >= 0) continue; if (ids[e] - ids[last] - 1 > gap) break; last = e; }
        const size_t len = (size_t)(ids[last] - ids[i] + 1) * P_; size_t got = 0; while (got < len) { ssize_t r = pread(fd_, buf_ + got, len - got, (off_t)((size_t)ids[i] * P_ + got)); if (r <= 0) throw std::runtime_error("page read failed"); got += (size_t)r; }
        c.io_requests++;
        for (size_t k = i; k <= last; k++) { const int h = slot_[ids[k]]; c.pages[level_[ids[k]]]++; if (h >= 0) { ref_[h] = 1; f(ids[k], (const uint8_t*)mem_ + (size_t)h * P_); } else { c.io_pages++; c.io_joined += !any || ids[k] != before + 1; before = ids[k]; any = true; f(ids[k], (const uint8_t*)buf_ + (size_t)(ids[k] - ids[i]) * P_); } }
        for (size_t k = i; k <= last; k++) if (slot_[ids[k]] < 0) { while (ref_[hand_]) { ref_[hand_] = 0; hand_ = (hand_ + 1) % ccap_; } if (owner_[hand_] != 0xffffffffu) slot_[owner_[hand_]] = -1; owner_[hand_] = ids[k]; slot_[ids[k]] = (int)hand_; memcpy(mem_ + hand_ * P_, buf_ + (size_t)(ids[k] - ids[i]) * P_, P_); ref_[hand_] = 1; hand_ = (hand_ + 1) % ccap_; }
        i = last + 1;
      }
      return;
    }
    for (size_t i = 0; i < n;) {
      c.pages[level_[ids[i]]]++;
      if (pin_[ids[i]] >= 0) { f(ids[i], (const uint8_t*)mem_ + (size_t)pin_[ids[i]] * P_); i++; continue; }
      size_t e = i + 1;
      while (e < n && e - i < maxp && ids[e] == ids[e - 1] + 1 && pin_[ids[e]] < 0) { c.pages[level_[ids[e]]]++; e++; }
      size_t len = (e - i) * P_, got = 0;
      while (got < len) {
        ssize_t r = pread(fd_, buf_ + got, len - got, (off_t)((size_t)ids[i] * P_ + got));
        if (r <= 0) throw std::runtime_error("page read failed");
        got += (size_t)r;
      }
      c.io_requests++; c.io_pages += e - i;
      for (size_t k = i; k < e; k++) f(ids[k], (const uint8_t*)buf_ + (k - i) * P_);
      i = e;
    }
  }
  template <class F> void read_range(uint32_t first, size_t n, Counters& c, F&& f) {
    tmp_.resize(n); for (size_t i = 0; i < n; i++) tmp_[i] = first + (uint32_t)i;
    read(tmp_.data(), n, c, f);
  }
  bool direct() const { return direct_; }

 private:
  void grow(size_t pages) {
    uint8_t* p = nullptr;
    if (posix_memalign((void**)&p, 4096, pages * P_ + SLACK)) throw std::bad_alloc();
    if (mem_) memcpy(p, mem_, count() * P_);
    memset(p + pages * P_, 0, SLACK);
    free(mem_); mem_ = p; cap_ = pages;
  }
  size_t P_ = 4096, cap_ = 0, bufsz_ = 0, pinned_n_ = 0;
  uint8_t *mem_ = nullptr, *buf_ = nullptr;
  std::vector<uint8_t> level_;
  std::vector<int64_t> pin_;
  std::vector<uint32_t> tmp_;
  StoreMode mode_ = MEM;
  size_t ccap_ = 0, hand_ = 0; std::vector<int> slot_; std::vector<uint32_t> owner_; std::vector<uint8_t> ref_;      // CLOCK cache
  bool sim_ = false; std::vector<uint32_t> len_, twin_; std::vector<uint8_t> cross_; std::vector<uint64_t> at_; size_t fpages_ = 0, map_ = 0;      // packed file
  int fd_ = -1; bool direct_ = false;
  std::string path_;
};
inline void PageStore::store_rule_last() { store_rule().last = this; }

}  // namespace boxb
