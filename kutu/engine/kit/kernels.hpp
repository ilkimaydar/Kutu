// SIMD kernels (AVX2, scalar fallback) and conservative quantization, shared by all methods.
#pragma once
#if defined(__AVX2__)
#include <immintrin.h>
#endif
#include "core.hpp"

namespace boxb {

// A bitmask over up to 64*W entries; kernels AND their outcome into it.
inline size_t mask_words(size_t m) { return (m + 63) / 64; }
inline void mask_ones(uint64_t* w, size_t m) {
  size_t k = m / 64; for (size_t i = 0; i < k; i++) w[i] = ~0ULL;
  if (m % 64) w[k] = (1ULL << (m % 64)) - 1;
}
inline bool mask_any(const uint64_t* w, size_t m) { uint64_t a = 0; for (size_t i = 0; i < mask_words(m); i++) a |= w[i]; return a != 0; }
inline size_t mask_count(const uint64_t* w, size_t m) { size_t s = 0; for (size_t i = 0; i < mask_words(m); i++) s += (size_t)__builtin_popcountll(w[i]); return s; }
template <class F> inline void mask_each(const uint64_t* w, size_t m, F&& f) {
  for (size_t i = 0; i < mask_words(m); i++) { uint64_t x = w[i]; while (x) { f(i * 64 + (size_t)__builtin_ctzll(x)); x &= x - 1; } }
}

enum Cmp { LE, GE, EQ };
template <Cmp C> inline bool cmp1(float a, float b) { return C == LE ? a <= b : C == GE ? a >= b : a == b; }

// mask &= (a[i] CA x) && (b[i] CB y)
template <Cmp CA, Cmp CB>
inline void and2(const float* a, const float* b, size_t m, float x, float y, uint64_t* w) {
  for (size_t base = 0; base < m; base += 64) {
    uint64_t cur = w[base / 64]; if (!cur) continue;
    size_t e = std::min<size_t>(64, m - base), i = 0; uint64_t r = 0;
#if defined(__AVX2__)
    constexpr int PA = CA == LE ? _CMP_LE_OQ : CA == GE ? _CMP_GE_OQ : _CMP_EQ_OQ;
    constexpr int PB = CB == LE ? _CMP_LE_OQ : CB == GE ? _CMP_GE_OQ : _CMP_EQ_OQ;
    __m256 vx = _mm256_set1_ps(x), vy = _mm256_set1_ps(y);
    for (; i + 8 <= e; i += 8) {
      __m256 t = _mm256_and_ps(_mm256_cmp_ps(_mm256_loadu_ps(a + base + i), vx, PA),
                               _mm256_cmp_ps(_mm256_loadu_ps(b + base + i), vy, PB));
      r |= (uint64_t)(uint32_t)_mm256_movemask_ps(t) << i;
    }
#endif
    for (; i < e; i++) r |= (uint64_t)(cmp1<CA>(a[base + i], x) && cmp1<CB>(b[base + i], y)) << i;
    w[base / 64] = cur & r;
  }
}
template <Cmp C> inline void and1(const float* a, size_t m, float x, uint64_t* w) { and2<C, C>(a, a, m, x, x, w); }

// Exact predicate on one dimension; lo/hi are columns of m entries.
inline void and_pred(Pred p, const float* lo, const float* hi, size_t m, float ql, float qh, uint64_t* w) {
  switch (p) {
    case INTERSECTS:   and2<LE, GE>(lo, hi, m, qh, ql, w); break;
    case CONTAINED_BY: and2<GE, LE>(lo, hi, m, ql, qh, w); break;
    case CONTAINS:     and2<LE, GE>(lo, hi, m, ql, qh, w); break;
    case EQUALS:       and2<EQ, EQ>(lo, hi, m, ql, qh, w); break;
  }
}

// mask &= a0 <= code[i] <= a1  (byte codes; a0 > a1 = empty)
inline void and_range8(const uint8_t* c, size_t m, int a0, int a1, uint64_t* w) {
  if (a0 > a1 || a0 > 255 || a1 < 0) { std::fill(w, w + mask_words(m), 0ULL); return; }
  if (a0 <= 0 && a1 >= 255) return;
  uint8_t lo = (uint8_t)std::max(a0, 0), hi = (uint8_t)std::min(a1, 255);
  for (size_t base = 0; base < m; base += 64) {
    uint64_t cur = w[base / 64]; if (!cur) continue;
    size_t e = std::min<size_t>(64, m - base), i = 0; uint64_t r = 0;
#if defined(__AVX2__)
    __m256i vl = _mm256_set1_epi8((char)lo), vh = _mm256_set1_epi8((char)hi);
    for (; i + 32 <= e; i += 32) {
      __m256i v = _mm256_loadu_si256((const __m256i*)(c + base + i));
      __m256i t = _mm256_and_si256(_mm256_cmpeq_epi8(_mm256_max_epu8(v, vl), v), _mm256_cmpeq_epi8(_mm256_min_epu8(v, vh), v));
      r |= (uint64_t)(uint32_t)_mm256_movemask_epi8(t) << i;
    }
#endif
    for (; i < e; i++) r |= (uint64_t)(c[base + i] >= lo && c[base + i] <= hi) << i;
    w[base / 64] = cur & r;
  }
}
inline void and_range16(const uint16_t* c, size_t m, int a0, int a1, uint64_t* w) {
  for (size_t base = 0; base < m; base += 64) {
    size_t e = std::min<size_t>(64, m - base); uint64_t r = 0;
    for (size_t i = 0; i < e; i++) r |= (uint64_t)((int)c[base + i] >= a0 && (int)c[base + i] <= a1) << i;
    w[base / 64] &= r;
  }
}

// b-bit codes (b in 1..8 or 16), one packed column = ceil(m*b/8) bytes.
inline size_t packed_bytes(size_t m, int b) { return (m * (size_t)b + 7) / 8; }
inline void put_code(uint8_t* col, size_t i, int b, uint32_t v) {
  size_t bit = i * (size_t)b;
  for (int k = 0; k < b; k++, bit++) if (v >> k & 1) col[bit / 8] |= (uint8_t)(1u << (bit % 8));
}
// Unpack to bytes (b <= 8). May read up to 7 bytes behind the column and write 7 behind out[m-1].
inline void unpack8(const uint8_t* col, size_t m, int b, uint8_t* out) {
  if (b == 8) { memcpy(out, col, m); return; }
#if defined(__BMI2__)
  uint64_t dep = 0x0101010101010101ULL * ((1u << b) - 1);
  for (size_t i = 0; i < m; i += 8) { uint64_t x; memcpy(&x, col + i / 8 * b, 8); x = _pdep_u64(x, dep); memcpy(out + i, &x, 8); }
#else
  for (size_t i = 0; i < m; i++) { size_t bit = i * b; uint32_t x = col[bit / 8] | (uint32_t)col[bit / 8 + 1] << 8; out[i] = (x >> (bit % 8)) & ((1u << b) - 1); }
#endif
}

// Uniform grid with 2^b cells on [a,z]: edge(0)=a, edge(2^b)=z, monotone. A value v in [a,z] gets a
// code c with edge(c) <= v <= edge(c+1), verified in float arithmetic, so decoding is conservative.
struct Grid1 {
  float a, z; int cells; double step;
  Grid1(float a_, float z_, int b) : a(a_), z(z_), cells(1 << b), step(((double)z_ - (double)a_) / (1 << b)) {}
  float edge(int c) const {
    if (c <= 0) return a;
    if (c >= cells) return z;
    float v = (float)((double)a + step * c); return v < a ? a : v > z ? z : v;
  }
  int encode(float v) const {
    int c = step > 0 ? (int)std::min<double>(cells - 1, std::max(0.0, ((double)v - a) / step)) : 0;
    while (c > 0 && edge(c) > v) c--;
    while (c < cells - 1 && edge(c + 1) < v) c++;
    return c;
  }
  // codes whose cell can hold a value in [w0,w1]:  edge(c) <= w1 && edge(c+1) >= w0
  void possible(float w0, float w1, int& c0, int& c1) const {
    if (w1 < a || w0 > z) { c0 = 1; c1 = 0; return; }
    c1 = w1 >= z ? cells - 1 : encode(w1); while (c1 < cells - 1 && edge(c1 + 1) <= w1) c1++;
    c0 = w0 <= a ? 0 : encode(w0); while (c0 > 0 && edge(c0) >= w0) c0--;
  }
  // codes whose whole cell lies in [w0,w1]:  edge(c) >= w0 && edge(c+1) <= w1
  void sure(float w0, float w1, int& c0, int& c1) const {
    if (w0 > z || w1 < a) { c0 = 1; c1 = 0; return; }
    c0 = w0 <= a ? 0 : encode(w0); while (c0 > 0 && edge(c0 - 1) >= w0) c0--; while (c0 < cells && edge(c0) < w0) c0++;
    c1 = w1 >= z ? cells - 1 : encode(w1); while (c1 < cells - 1 && edge(c1 + 2) <= w1) c1++; while (c1 >= 0 && edge(c1 + 1) > w1) c1--;
  }
};

}  // namespace boxb
