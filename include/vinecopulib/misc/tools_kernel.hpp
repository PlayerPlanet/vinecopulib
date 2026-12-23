// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#pragma once

// The hot loop of the local-likelihood fit (`TllBicop::fit_local_likelihood`):
// kernel sums and first moments over ranges of observations. Internal.
//
// Two implementations of the same arithmetic:
//
// - a generic one on Eigen's packets, for every compiler and instruction set
//   Eigen vectorizes for (SSE2, AVX, NEON, ...);
// - on x86-64 with GCC or Clang, one on vector extensions, four doubles
//   wide, with an exponential tailored to the kernel's arguments (in
//   `[-700, 0]`: no overflow, no subnormal results) that needs no division.
//   On builds that do not already target AVX2 it is compiled twice, for the
//   baseline and for AVX2, and the AVX2 version is picked at run time when
//   the CPU has it; builds with `-mavx2` (such as the x86-64-v3 Python
//   wheels) use it directly.
//
// Define `VINECOPULIB_NO_VECTOR_KERNELS` to force the generic implementation.

#include <Eigen/Dense>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

#if !defined(VINECOPULIB_NO_VECTOR_KERNELS) &&                                \
  (defined(__GNUC__) || defined(__clang__)) &&                                \
  !defined(__INTEL_COMPILER) && defined(__x86_64__)
#define VINECOPULIB_VECTOR_KERNELS 1
#if !defined(__AVX2__)
#define VINECOPULIB_KERNEL_DISPATCH 1
#endif
#endif

namespace vinecopulib {

namespace tools_kernel {

using Ranges = std::vector<std::pair<Eigen::Index, Eigen::Index>>;

//! inputs of a first pass: the observations (sorted), the first exponent of
//! every observation, and the evaluation point
struct Pass
{
  const double* g1;  // -(zd1 - zk1)^2 / 2
  const double* zd1; // whitened first coordinates
  const double* zd2; // whitened second coordinates
  const double* w;   // weights, or nullptr
  double zk1, zk2;   // whitened evaluation point
  double kc;         // kernel constant, det(B^{-1/2}) / (2 pi)
  int degree;        // 0, 1, 2: constant, linear, quadratic
  double* kern;      // kernel values out (for degree 2), indexed like zd
};

//! kernel sum, first moments, and the sum of the weighted kernels divided by
//! the weights
struct Sums
{
  double s0, s1, s2, sq;
};

//! kernels below `kc * exp(cutoff)` are exactly zero (see the fit)
constexpr double cutoff = -700.0;

//! scalar epilogue of a range, shared by both implementations
inline void
scalar_tail(const Pass& p, Eigen::Index d, Eigen::Index end, Sums& t)
{
  for (; d < end; ++d) {
    const double e2 = p.zd2[d] - p.zk2;
    const double x = p.g1[d] + (-0.5 * (e2 * e2));
    double kv = (x < cutoff) ? 0.0 : p.kc * std::exp(x);
    if (p.w) {
      kv *= p.w[d];
      t.sq += kv / p.w[d];
    }
    t.s0 += kv;
    if (p.degree > 0) {
      t.s1 += (p.zd1[d] - p.zk1) * kv;
      t.s2 += e2 * kv;
    }
    if (p.degree == 2) {
      p.kern[d] = kv;
    }
  }
}

//! generic implementation on Eigen packets
inline Sums
first_pass_generic(const Pass& p, const Ranges& ranges)
{
  using Packet = Eigen::internal::packet_traits<double>::type;
  constexpr Eigen::Index ps = Eigen::internal::packet_traits<double>::size;
  namespace ei = Eigen::internal;
  const Packet half = ei::pset1<Packet>(-0.5);
  const Packet pc = ei::pset1<Packet>(p.kc);
  const Packet pcut = ei::pset1<Packet>(cutoff);
  const Packet pz1 = ei::pset1<Packet>(p.zk1);
  const Packet pz2 = ei::pset1<Packet>(p.zk2);
  Packet a0 = ei::pset1<Packet>(0.0), a1 = a0, a2 = a0, aq = a0;
  Sums t{ 0.0, 0.0, 0.0, 0.0 };
  for (const auto& range : ranges) {
    Eigen::Index d = range.first;
    for (; d + ps <= range.second; d += ps) {
      const Packet e2 = ei::psub(ei::ploadu<Packet>(p.zd2 + d), pz2);
      const Packet x = ei::padd(ei::ploadu<Packet>(p.g1 + d),
                                ei::pmul(half, ei::pmul(e2, e2)));
      Packet kv = ei::pand(ei::pcmp_le(pcut, x),
                           ei::pmul(pc, ei::pexp(ei::pmax(x, pcut))));
      if (p.w) {
        const Packet wv = ei::ploadu<Packet>(p.w + d);
        kv = ei::pmul(kv, wv);
        aq = ei::padd(aq, ei::pdiv(kv, wv));
      }
      a0 = ei::padd(a0, kv);
      if (p.degree > 0) {
        const Packet e1 = ei::psub(ei::ploadu<Packet>(p.zd1 + d), pz1);
        a1 = ei::padd(a1, ei::pmul(e1, kv));
        a2 = ei::padd(a2, ei::pmul(e2, kv));
      }
      if (p.degree == 2) {
        ei::pstoreu(p.kern + d, kv);
      }
    }
    scalar_tail(p, d, range.second, t);
  }
  return { ei::predux(a0) + t.s0,
           ei::predux(a1) + t.s1,
           ei::predux(a2) + t.s2,
           ei::predux(aq) + t.sq };
}

#ifdef VINECOPULIB_VECTOR_KERNELS

typedef double v4d __attribute__((vector_size(32)));
typedef std::int64_t v4i __attribute__((vector_size(32)));

#define VINECOPULIB_ALWAYS_INLINE inline __attribute__((always_inline))

//! `x <- exp(x)` for `x` in `[-708, 0]`, to within about one unit in the last
//! place: Cody-Waite reduction by `ln 2` and the Taylor polynomial of degree
//! 13 on `|r| <= ln(2) / 2` (truncation error below 1e-17), then the power of
//! two put into the exponent bits (the result is a normal number). Vectors are
//! passed by reference, which keeps them out of the calling convention.
VINECOPULIB_ALWAYS_INLINE void
exp_nonpositive(v4d& x)
{
  const double log2e = 1.4426950408889634074;
  const double ln2_hi = 6.93147180369123816490e-01;
  const double ln2_lo = 1.90821492927058770002e-10;
  const double shifter = 6755399441055744.0; // 1.5 * 2^52: round to integer
  v4d k = x * log2e + shifter;
  const v4i k_bits = (v4i)k;
  k = k - shifter;
  v4d r = x - k * ln2_hi;
  r = r - k * ln2_lo;
  v4d q = r * (1.0 / 6227020800.0) + (1.0 / 479001600.0);
  q = q * r + (1.0 / 39916800.0);
  q = q * r + (1.0 / 3628800.0);
  q = q * r + (1.0 / 362880.0);
  q = q * r + (1.0 / 40320.0);
  q = q * r + (1.0 / 5040.0);
  q = q * r + (1.0 / 720.0);
  q = q * r + (1.0 / 120.0);
  q = q * r + (1.0 / 24.0);
  q = q * r + (1.0 / 6.0);
  q = q * r + 0.5;
  q = q * r + 1.0;
  q = q * r + 1.0;
  // the low bits of `k_bits` hold the integer `k` (two's complement)
  x = (v4d)((v4i)q + (k_bits << 52));
}

VINECOPULIB_ALWAYS_INLINE void
load4(v4d& v, const double* p)
{
  std::memcpy(&v, p, sizeof(v4d));
}

VINECOPULIB_ALWAYS_INLINE double
sum4(const v4d& v)
{
  // the same reduction order as Eigen's `predux` on two halves
  return (v[0] + v[2]) + (v[1] + v[3]);
}

template<int degree, bool weighted>
VINECOPULIB_ALWAYS_INLINE Sums
first_pass_vec_body(const Pass& p, const Ranges& ranges)
{
  const v4d zero = { 0.0, 0.0, 0.0, 0.0 };
  v4d a0 = zero, a1 = zero, a2 = zero, aq = zero;
  Sums t{ 0.0, 0.0, 0.0, 0.0 };
  const v4d cut = zero + cutoff;
  for (const auto& range : ranges) {
    Eigen::Index d = range.first;
    for (; d + 4 <= range.second; d += 4) {
      v4d z2, g1;
      load4(z2, p.zd2 + d);
      load4(g1, p.g1 + d);
      const v4d e2 = z2 - p.zk2;
      v4d x = g1 + (-0.5 * (e2 * e2));
      // kernels below the cutoff are zero; clamp first, so that the
      // exponential never sees an argument it would underflow on
      const v4i keep = (v4i)(x >= cut);
      x = (v4d)(((v4i)x & keep) | ((v4i)cut & ~keep));
      exp_nonpositive(x);
      v4d kv = (v4d)((v4i)(p.kc * x) & keep);
      if (weighted) {
        v4d wv;
        load4(wv, p.w + d);
        kv = kv * wv;
        aq += kv / wv;
      }
      a0 += kv;
      if (degree > 0) {
        v4d z1;
        load4(z1, p.zd1 + d);
        const v4d e1 = z1 - p.zk1;
        a1 += e1 * kv;
        a2 += e2 * kv;
      }
      if (degree == 2) {
        std::memcpy(p.kern + d, &kv, sizeof(v4d));
      }
    }
    scalar_tail(p, d, range.second, t);
  }
  return { sum4(a0) + t.s0, sum4(a1) + t.s1, sum4(a2) + t.s2, sum4(aq) + t.sq };
}

template<int degree, bool weighted>
inline Sums
first_pass_vec(const Pass& p, const Ranges& ranges)
{
  return first_pass_vec_body<degree, weighted>(p, ranges);
}

#ifdef VINECOPULIB_KERNEL_DISPATCH
template<int degree, bool weighted>
__attribute__((target("avx2"))) inline Sums
first_pass_vec_avx2(const Pass& p, const Ranges& ranges)
{
  return first_pass_vec_body<degree, weighted>(p, ranges);
}

//! whether the CPU runs AVX2 code (checked once)
inline bool
cpu_has_avx2()
{
  static const bool has = [] {
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") != 0;
  }();
  return has;
}
#endif

template<int degree, bool weighted>
inline Sums
first_pass_dispatch(const Pass& p, const Ranges& ranges)
{
#ifdef VINECOPULIB_KERNEL_DISPATCH
  if (cpu_has_avx2()) {
    return first_pass_vec_avx2<degree, weighted>(p, ranges);
  }
#endif
  return first_pass_vec<degree, weighted>(p, ranges);
}

#endif // VINECOPULIB_VECTOR_KERNELS

//! kernel sum and moments over the observations in `ranges`
inline Sums
first_pass(const Pass& p, const Ranges& ranges)
{
#ifdef VINECOPULIB_VECTOR_KERNELS
  const bool weighted = (p.w != nullptr);
  switch (p.degree + 3 * static_cast<int>(weighted)) {
    case 0:
      return first_pass_dispatch<0, false>(p, ranges);
    case 1:
      return first_pass_dispatch<1, false>(p, ranges);
    case 2:
      return first_pass_dispatch<2, false>(p, ranges);
    case 3:
      return first_pass_dispatch<0, true>(p, ranges);
    case 4:
      return first_pass_dispatch<1, true>(p, ranges);
    default:
      return first_pass_dispatch<2, true>(p, ranges);
  }
#else
  return first_pass_generic(p, ranges);
#endif
}

} // namespace tools_kernel
} // namespace vinecopulib
