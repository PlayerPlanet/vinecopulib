// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vinecopulib/bicop/family.hpp>
#include <vinecopulib/misc/tools_interpolation.hpp>
#include <vinecopulib/misc/tools_stats.hpp>
#include <vinecopulib/misc/tools_stl.hpp>
#include <vinecopulib/misc/tools_thread.hpp>
#include <wdm/eigen.hpp>

namespace vinecopulib {
inline TllBicop::TllBicop()
{
  family_ = BicopFamily::tll;
}

inline Eigen::VectorXd
TllBicop::gaussian_kernel_2d(const Eigen::MatrixXd& x)
{
  return tools_stats::dnorm(x).rowwise().prod();
}

//! selects the bandwidth matrix for local líkelihood estimator (covariance
//! times appropriate factor).
inline Eigen::Matrix2d
TllBicop::select_bandwidth(const Eigen::MatrixXd& x,
                           const std::string& method,
                           const Eigen::VectorXd& weights)
{
  size_t n = x.rows();
  double cor = wdm::wdm(x, "cor", weights)(0, 1);
  cor = std::min(std::max(cor, -0.95), 0.95);
  Eigen::Matrix2d cov = Eigen::MatrixXd::Identity(2, 2);
  cov(0, 1) = cor;
  cov(1, 0) = cor;

  double mult;
  if (method == "constant") {
    mult = std::pow(n, -1.0 / 3.0);
  } else {
    double degree;
    if (method == "linear") {
      degree = 1.0;
    } else {
      degree = 2.0;
    }
    mult = 1.5 * std::pow(n, -1.0 / (2.0 * degree + 1.0));
  }
  double mcor = tools_stats::pairwise_mcor(x, weights);
  double scale = std::pow(std::fabs(cor / mcor), 0.5 * mcor);

  return mult * cov * scale;
}

//! calculates the cholesky root of a 2x2 matrix.
inline Eigen::Matrix2d
chol22(const Eigen::Matrix2d& B)
{

  Eigen::Matrix2d rB;

  rB(0, 0) = std::sqrt(B(0, 0));
  rB(0, 1) = 0.0;
  rB(1, 0) = B(1, 0) / rB(0, 0);
  rB(1, 1) = std::sqrt(B(1, 1) - rB(1, 0) * rB(1, 0));

  return rB;
}

//! evaluates local likelihood density estimate.
//!
//! @details In the coordinates whitened by the bandwidth, let `f0` be the
//! kernel density estimate and `mu` and `S` the kernel-weighted mean and
//! covariance of the observations around an evaluation point. The estimate is
//! `f0` (constant), `f0 * exp(-mu' mu / 2)` (linear) or
//! `f0 * exp(-mu' S^{-1} mu / 2) / sqrt(det S)` (quadratic); see
//! `docs/tll/tll_and_interpolation.tex`.
//!
//! @param x Evaluation points.
//! @param x_data Observations.
//! @param B Bandwidth matrix.
//! @param method Order of local polynomial approximation; either `"constant"`,
//!   `"linear"`, or `"quadratic"`.
//! @param weights Vector of weights for the observations
//! @param num_threads Number of threads to spread the evaluation points over;
//!   the result does not depend on it.
//! @return a two-column matrix; first column is estimated density, second
//!    column is influence of evaluation point.
inline Eigen::MatrixXd
TllBicop::fit_local_likelihood(const Eigen::MatrixXd& x,
                               const Eigen::MatrixXd& x_data,
                               const Eigen::Matrix2d& B,
                               const std::string& method,
                               const Eigen::VectorXd& weights,
                               size_t num_threads)
{
  using Packet = Eigen::internal::packet_traits<double>::type;
  constexpr Eigen::Index ps = Eigen::internal::packet_traits<double>::size;
  namespace ei = Eigen::internal;
  const Eigen::Index m = x.rows();      // number of evaluation points
  const Eigen::Index n = x_data.rows(); // number of observations
  const int degree = (method == "constant") ? 0 : (method == "linear" ? 1 : 2);
  const bool weighted = weights.size() > 0;

  // pre-calculate inverse root of bandwidth matrix and determinant
  Eigen::Matrix2d irB = chol22(B).inverse();
  double det_irB = irB.determinant();

  // de-correlate data by applying B^{-1/2}; the bandwidth is then the identity
  Eigen::MatrixXd z = (irB * x.transpose()).transpose();
  Eigen::MatrixXd z_data = (irB * x_data.transpose()).transpose();

  // The product kernel at observation `d` and evaluation point `k` is
  // `phi(zd1 - zk1) * phi(zd2 - zk2) * det_irB`, evaluated here as
  // `C * exp(g1 + g2)` with `C = det_irB / (2 pi)` and `g = -(zd - zk)^2 / 2`.
  // B^{-1/2} is lower triangular, so the first whitened coordinate of an
  // evaluation point depends on its first coordinate only, and on a product
  // grid it is shared by a whole run of evaluation points: `g1` is computed
  // once per run and reused, so there is one exponential per observation and
  // evaluation point instead of two. The kernel sum and the (weighted) first
  // and second moments are then accumulated in one fused pass over the data,
  // without any n-sized temporaries.
  //
  // Kernels below `C exp(-700)` (about 1e-304 C) are taken as exactly zero:
  // the reference implementation computes them as products of subnormal
  // numbers, which are both meaningless and very slow; dropping them moves a
  // kernel sum by less than n * 1e-304 C in absolute terms.
  //
  // Far observations are skipped when that provably cannot matter: the data
  // are sorted into blocks of consecutive first coordinates, each block sorted
  // by its second coordinate, so that the observations within `R` of an
  // evaluation point in both whitened coordinates are a few contiguous ranges.
  // Every observation left out lies at a distance larger than `R`, so each of
  // its terms (kernel, kernel times offset, kernel times squared centered
  // offset) is at most `C exp(-R^2 / 2) (R + |mu| + 1)^2`. With `R^2 = 160`
  // the sum of all of them is checked to be below `2^-56` (a quarter of the
  // rounding unit) times the kernel sum that was computed, so the moments
  // move by less than their own rounding error; at an evaluation point where
  // that check fails (one far away from all data), all observations are used.
  //
  // Otherwise the same estimator as the reference implementation
  // (`dnorm(zz).rowwise().prod() * det_irB [* w]`, then means and moments);
  // only the rounding of the individual terms and the order in which the n
  // terms are summed differ.
  static constexpr double inv_2pi = 0.15915494309189533577;
  const double kc = inv_2pi * det_irB;
  const double cutoff = -700.0;
  const double radius = std::sqrt(160.0);
  const double tail_term = kc * std::exp(-80.0);
  const double tau = std::ldexp(1.0, -56);

  // sort the observations by their first coordinate, cut them into blocks,
  // and sort each block by the second coordinate
  std::vector<Eigen::Index> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) {
    return z_data(a, 0) < z_data(b, 0);
  });
  const Eigen::Index block_size = std::min<Eigen::Index>(
    std::max<Eigen::Index>(
      static_cast<Eigen::Index>(4.0 * std::sqrt(static_cast<double>(n))), 64),
    4096);
  std::vector<Eigen::Index> block_start;
  for (Eigen::Index b = 0; b < n; b += block_size) {
    block_start.push_back(b);
  }
  block_start.push_back(n);
  const size_t n_blocks = block_start.size() - 1;
  std::vector<double> block_lo(n_blocks), block_hi(n_blocks);
  for (size_t b = 0; b < n_blocks; ++b) {
    // range of first coordinates, before the block is re-sorted
    block_lo[b] = z_data(order[block_start[b]], 0);
    block_hi[b] = z_data(order[block_start[b + 1] - 1], 0);
    std::sort(order.begin() + block_start[b],
              order.begin() + block_start[b + 1],
              [&](Eigen::Index a, Eigen::Index c) {
                return z_data(a, 1) < z_data(c, 1);
              });
  }
  Eigen::VectorXd zs1(n), zs2(n), ws(weighted ? n : 0);
  double w_max = 1.0;
  for (Eigen::Index d = 0; d < n; ++d) {
    zs1(d) = z_data(order[d], 0);
    zs2(d) = z_data(order[d], 1);
    if (weighted) {
      ws(d) = weights(order[d]);
      w_max = std::max(w_max, std::fabs(ws(d)));
    }
  }
  const double* zd1 = zs1.data();
  const double* zd2 = zs2.data();
  const double* wd = weighted ? ws.data() : nullptr;

  std::vector<Eigen::Index> run_start;
  for (Eigen::Index k = 0; k < m; ++k) {
    if ((k == 0) || !(z(k, 0) == z(k - 1, 0))) {
      run_start.push_back(k);
    }
  }
  run_start.push_back(m);

  using Ranges = std::vector<std::pair<Eigen::Index, Eigen::Index>>;
  Eigen::MatrixXd res(m, 2);
  auto fit_run = [&](size_t r) {
    // per-task buffers: the first exponent of every observation, the kernel
    // values for the second (centered) pass of the quadratic fit, and the
    // ranges of observations used at an evaluation point
    Eigen::VectorXd g1(n), kern((degree == 2) ? n : 0);
    Ranges ranges, all;
    all.emplace_back(0, n);
    const Eigen::Index k_begin = run_start[r];
    const Eigen::Index k_end = run_start[r + 1];
    const double zk1 = z(k_begin, 0);
    for (Eigen::Index d = 0; d < n; ++d) {
      const double e = zd1[d] - zk1;
      g1(d) = -0.5 * (e * e);
    }
    // the blocks whose first coordinates reach within `radius` of `zk1`
    size_t b_begin = 0, b_end = n_blocks;
    while ((b_begin < n_blocks) && (block_hi[b_begin] < zk1 - radius)) {
      ++b_begin;
    }
    while ((b_end > b_begin) && (block_lo[b_end - 1] > zk1 + radius)) {
      --b_end;
    }

    for (Eigen::Index k = k_begin; k < k_end; ++k) {
      const double zk2 = z(k, 1);
      ranges.clear();
      Eigen::Index n_used = 0;
      for (size_t b = b_begin; b < b_end; ++b) {
        const double* first = zd2 + block_start[b];
        const double* last = zd2 + block_start[b + 1];
        const Eigen::Index lo =
          std::lower_bound(first, last, zk2 - radius) - zd2;
        const Eigen::Index hi =
          std::upper_bound(first, last, zk2 + radius) - zd2;
        if (hi > lo) {
          ranges.emplace_back(lo, hi);
          n_used += hi - lo;
        }
      }

      // kernel sum; first moments (whitened offsets times kernel); and, for
      // weighted data, the sum of the weighted kernels divided by the weights
      double s0 = 0.0, s1 = 0.0, s2 = 0.0, sq = 0.0;
      auto first_pass = [&](const Ranges& rg) {
        const Packet half = ei::pset1<Packet>(-0.5);
        const Packet pc = ei::pset1<Packet>(kc);
        const Packet pcut = ei::pset1<Packet>(cutoff);
        const Packet pz1 = ei::pset1<Packet>(zk1);
        const Packet pz2 = ei::pset1<Packet>(zk2);
        Packet a0 = ei::pset1<Packet>(0.0), a1 = a0, a2 = a0, aq = a0;
        double t0 = 0.0, t1 = 0.0, t2 = 0.0, tq = 0.0;
        for (const auto& range : rg) {
          Eigen::Index d = range.first;
          for (; d + ps <= range.second; d += ps) {
            const Packet e2 = ei::psub(ei::ploadu<Packet>(zd2 + d), pz2);
            const Packet t = ei::padd(ei::ploadu<Packet>(g1.data() + d),
                                      ei::pmul(half, ei::pmul(e2, e2)));
            Packet kv = ei::pand(ei::pcmp_le(pcut, t),
                                 ei::pmul(pc, ei::pexp(ei::pmax(t, pcut))));
            if (weighted) {
              const Packet wv = ei::ploadu<Packet>(wd + d);
              kv = ei::pmul(kv, wv);
              aq = ei::padd(aq, ei::pdiv(kv, wv));
            }
            a0 = ei::padd(a0, kv);
            if (degree > 0) {
              const Packet e1 = ei::psub(ei::ploadu<Packet>(zd1 + d), pz1);
              a1 = ei::padd(a1, ei::pmul(e1, kv));
              a2 = ei::padd(a2, ei::pmul(e2, kv));
            }
            if (degree == 2) {
              ei::pstoreu(kern.data() + d, kv);
            }
          }
          for (; d < range.second; ++d) {
            const double e2 = zd2[d] - zk2;
            const double t = g1(d) + (-0.5 * (e2 * e2));
            double kv = (t < cutoff) ? 0.0 : kc * std::exp(t);
            if (weighted) {
              kv *= wd[d];
              tq += kv / wd[d];
            }
            t0 += kv;
            if (degree > 0) {
              t1 += (zd1[d] - zk1) * kv;
              t2 += e2 * kv;
            }
            if (degree == 2) {
              kern(d) = kv;
            }
          }
        }
        s0 = ei::predux(a0) + t0;
        s1 = ei::predux(a1) + t1;
        s2 = ei::predux(a2) + t2;
        sq = ei::predux(aq) + tq;
      };
      first_pass(ranges);
      const Ranges* used = &ranges;
      if (n_used < n) {
        // is what was left out provably negligible?
        const double mu_max =
          (degree > 0) ? std::max(std::fabs(s1), std::fabs(s2)) / s0 : 0.0;
        const double slack = radius + mu_max + 1.0;
        const double left_out = static_cast<double>(n - n_used) * tail_term *
                                w_max * slack * slack;
        const bool negligible =
          (mu_max + 2.0 <= radius) && (left_out <= tau * s0) &&
          (!weighted || (left_out <= tau * std::fabs(sq)));
        if (!negligible) {
          used = &all;
          first_pass(all);
        }
      }

      const double f0 = s0 / static_cast<double>(n);
      Eigen::Vector2d mu = Eigen::Vector2d::Zero();
      Eigen::Matrix2d S = Eigen::Matrix2d::Identity();
      res(k, 0) = f0;
      if (degree > 0) {
        mu(0) = s1 / s0;
        mu(1) = s2 / s0;
        if (degree == 2) {
          // centered second moments, in a second pass for accuracy
          const Packet pz1 = ei::pset1<Packet>(zk1);
          const Packet pz2 = ei::pset1<Packet>(zk2);
          const Packet m1 = ei::pset1<Packet>(mu(0));
          const Packet m2 = ei::pset1<Packet>(mu(1));
          Packet a11 = ei::pset1<Packet>(0.0), a12 = a11, a22 = a11;
          double s11 = 0.0, s12 = 0.0, s22 = 0.0;
          for (const auto& range : *used) {
            Eigen::Index d = range.first;
            for (; d + ps <= range.second; d += ps) {
              const Packet kv = ei::ploadu<Packet>(kern.data() + d);
              const Packet c1 =
                ei::psub(ei::psub(ei::ploadu<Packet>(zd1 + d), pz1), m1);
              const Packet c2 =
                ei::psub(ei::psub(ei::ploadu<Packet>(zd2 + d), pz2), m2);
              const Packet k1 = ei::pmul(c1, kv);
              a11 = ei::padd(a11, ei::pmul(c1, k1));
              a12 = ei::padd(a12, ei::pmul(c2, k1));
              a22 = ei::padd(a22, ei::pmul(c2, ei::pmul(c2, kv)));
            }
            for (; d < range.second; ++d) {
              const double c1 = (zd1[d] - zk1) - mu(0);
              const double c2 = (zd2[d] - zk2) - mu(1);
              s11 += c1 * (c1 * kern(d));
              s12 += c2 * (c1 * kern(d));
              s22 += c2 * (c2 * kern(d));
            }
          }
          s11 += ei::predux(a11);
          s12 += ei::predux(a12);
          s22 += ei::predux(a22);
          S(0, 0) = s11 / s0;
          S(0, 1) = s12 / s0;
          S(1, 0) = S(0, 1);
          S(1, 1) = s22 / s0;
        }
        double factor =
          std::exp(-0.5 * double(mu.transpose() * S.inverse() * mu)) /
          std::sqrt(S.determinant());
        if (!(std::isfinite)(factor)) {
          // the local covariance can be singular or not positive definite when
          // the true value is equal or close to zero
          factor = 0.0;
        }
        res(k, 0) *= factor;
      }
      if (weighted) {
        // average weight in neighborhood of evaluation point (essentially a
        // kernel regression estimate); `sq` sums the weighted kernels divided
        // by their weights, as the reference implementation does
        double w = s0 / sq;
        res(k, 1) =
          calculate_infl(static_cast<size_t>(n), f0, mu, S, det_irB, method, w);
      } else {
        res(k, 1) = calculate_infl(
          static_cast<size_t>(n), f0, mu, S, det_irB, method, 1.0);
      }
    }
  };

  const size_t n_runs = run_start.size() - 1;
  if ((num_threads > 1) && (n_runs > 1)) {
    // each run writes its own rows of `res`; results do not depend on the
    // number of threads
    tools_thread::ThreadPool pool(std::min(num_threads, n_runs));
    pool.map(fit_run, tools_stl::seq_int(0, n_runs));
    pool.wait();
  } else {
    for (size_t r = 0; r < n_runs; ++r) {
      fit_run(r);
    }
  }

  if (weights.size() > 0) {
    // estimate can be negative if negative weights are used
    res.col(0) = res.col(0).array().max(0.0);
  }

  return res;
}

//! calculate influence for data point for density estimate based on
//! quantities pre-computed in `fit_local_likelihood()`.
//!
//! @details The influence is `W(0) / n * (1 + m' C^{-1} m) / f0`, with `W(0)`
//! the kernel at zero and `m` and `C` the mean and covariance of the
//! non-constant terms of the local polynomial under `N(mu, S)`, in the
//! whitened coordinates.
inline double
TllBicop::calculate_infl(const size_t& n,
                         const double& f0,
                         const Eigen::Vector2d& mu,
                         const Eigen::Matrix2d& S,
                         const double& det_irB,
                         const std::string& method,
                         const double& weight)
{
  // the Gaussian kernel at zero; static so it is computed only once
  static const double kernel0 =
    gaussian_kernel_2d(Eigen::MatrixXd::Zero(1, 2))(0);

  if (method == "constant") {
    // the 1x1 "matrix inverse" is just the reciprocal
    return kernel0 * det_irB / f0 * weight / static_cast<double>(n);
  }

  double q;
  if (method == "linear") {
    // the terms are v ~ N(mu, I)
    q = mu.squaredNorm();
  } else {
    // the terms are (v1, v2, v1^2 / 2, v1 v2, v2^2 / 2) with v ~ N(mu, S);
    // their moments follow from Isserlis' theorem
    const Eigen::Index ij[3][2] = { { 0, 0 }, { 0, 1 }, { 1, 1 } };
    const double coef[3] = { 0.5, 1.0, 0.5 };
    Eigen::Matrix<double, 5, 1> mean;
    Eigen::Matrix<double, 5, 5> cov;
    mean.head(2) = mu;
    cov.topLeftCorner(2, 2) = S;
    for (Eigen::Index a = 0; a < 3; ++a) {
      const Eigen::Index i = ij[a][0], j = ij[a][1];
      mean(2 + a) = coef[a] * (S(i, j) + mu(i) * mu(j));
      for (Eigen::Index r = 0; r < 2; ++r) {
        cov(r, 2 + a) = coef[a] * (S(r, i) * mu(j) + S(r, j) * mu(i));
        cov(2 + a, r) = cov(r, 2 + a);
      }
      for (Eigen::Index c = 0; c < 3; ++c) {
        const Eigen::Index k = ij[c][0], l = ij[c][1];
        cov(2 + a, 2 + c) = coef[a] * coef[c] *
                            (S(i, k) * S(j, l) + S(i, l) * S(j, k) +
                             mu(i) * mu(k) * S(j, l) + mu(i) * mu(l) * S(j, k) +
                             mu(j) * mu(k) * S(i, l) + mu(j) * mu(l) * S(i, k));
      }
    }
    q = mean.dot(cov.ldlt().solve(mean));
  }

  return kernel0 * det_irB / f0 * (1.0 + q) * weight / static_cast<double>(n);
}

//! The number of points close to each point, counted continuously:
//! \f$ m_i = \sum_j e^{-\|x_i - x_j\|^2 / (2 s^2)} \f$.
//!
//! @param x Points, one per row.
//! @param scale The distance \f$ s \f$.
//! @return The counts, each at least one.
inline Eigen::VectorXd
TllBicop::multiplicity(const Eigen::MatrixXd& x, double scale)
{
  const Eigen::Index n = x.rows();
  std::vector<Eigen::Index> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](Eigen::Index a, Eigen::Index b) {
    if (x(a, 0) != x(b, 0)) {
      return x(a, 0) < x(b, 0);
    }
    if (x(a, 1) != x(b, 1)) {
      return x(a, 1) < x(b, 1);
    }
    return a < b;
  });
  // the distinct points in that order, and how often each occurs
  std::vector<Eigen::Index> point;
  std::vector<double> copies;
  std::vector<size_t> distinct(static_cast<size_t>(n));
  for (const Eigen::Index i : order) {
    if (point.empty() || (x(i, 0) != x(point.back(), 0)) ||
        (x(i, 1) != x(point.back(), 1))) {
      point.push_back(i);
      copies.push_back(0.0);
    }
    copies.back() += 1.0;
    distinct[static_cast<size_t>(i)] = point.size() - 1;
  }
  // where the run of distinct points sharing a first coordinate ends
  std::vector<size_t> run_end(point.size());
  for (size_t a = point.size(); a-- > 0;) {
    run_end[a] =
      ((a + 1 < point.size()) && (x(point[a + 1], 0) == x(point[a], 0)))
        ? run_end[a + 1]
        : a + 1;
  }
  const double reach = 9.0 * scale;
  std::vector<double> count(copies);
  for (size_t a = 0; a < point.size(); ++a) {
    const Eigen::Index i = point[a];
    for (size_t b = a + 1; b < point.size(); ++b) {
      const Eigen::Index j = point[b];
      if (x(j, 0) - x(i, 0) > reach) {
        break;
      }
      if (x(j, 1) - x(i, 1) > reach) {
        // the rest of this run is further still, in its second coordinate
        b = run_end[b] - 1;
        continue;
      }
      const double d2 = (x.row(i) - x.row(j)).squaredNorm() / (scale * scale);
      const double kernel = std::exp(-0.5 * d2);
      count[a] += copies[b] * kernel;
      count[b] += copies[a] * kernel;
    }
  }
  Eigen::VectorXd out(n);
  for (Eigen::Index i = 0; i < n; ++i) {
    out(i) = count[distinct[static_cast<size_t>(i)]];
  }
  return out;
}

inline void
TllBicop::fit(const Eigen::MatrixXd& data,
              std::string method,
              double mult,
              size_t grid_size,
              const Eigen::VectorXd& weights)
{
  using namespace tools_interpolation;

  // fitted in its own order and transposed back: a pair and its flip are the
  // same fit, bit for bit
  if (tools_stats::swaps_pair(data)) {
    Eigen::MatrixXd swapped = data;
    swapped.col(0).swap(swapped.col(1));
    if (swapped.cols() == 4) {
      swapped.col(2).swap(swapped.col(3));
    }
    std::swap(var_types_[0], var_types_[1]);
    fit(swapped, method, mult, grid_size, weights);
    std::swap(var_types_[0], var_types_[1]);
    interp_grid_->flip();
    return;
  }

  // construct default grid (equally spaced on Gaussian scale)
  auto grid_points = this->make_normal_grid(grid_size);

  // expand the interpolation grid; a matrix with two columns where each row
  // contains one combination of the grid points
  auto grid_2d = tools_eigen::expand_grid(grid_points);

  // transform evaluation grid and data by inverse Gaussian cdf
  Eigen::MatrixXd z = tools_stats::qnorm(grid_2d);

  bool discrete = (var_types_[0] == "d") || (var_types_[1] == "d");
  // ties broken at random; on a discrete edge, soft ranks
  Eigen::MatrixXd psobs = tools_stats::pair_soft_pseudo_obs(
    data, weights, discrete ? tools_stats::default_soft_scale() : 0.0);
  Eigen::MatrixXd z_data = tools_stats::qnorm(psobs);

  // find bandwidth matrix
  Eigen::Matrix2d B = select_bandwidth(z_data, method, weights);
  B *= mult;

  // find latent sample in case observations are discrete
  if (discrete) {
    psobs =
      tools_stats::find_latent_sample(data, std::pow(B(0, 0) * B(1, 1), 0.25));
    z_data = tools_stats::qnorm(psobs);
  }

  // compute the density estimator (first column estimate, second influence)
  Eigen::MatrixXd ll_fit =
    fit_local_likelihood(z, z_data, B, method, weights, num_threads_);

  // transform density estimate to copula scale
  Eigen::VectorXd c =
    ll_fit.col(0).cwiseQuotient(tools_stats::dnorm(z).rowwise().prod());
  // store values in mxm grid
  Eigen::MatrixXd values(grid_size, grid_size);
  values =
    Eigen::Map<Eigen::MatrixXd>(c.data(), grid_size, grid_size).transpose();

  // create interpolation grid
  interp_grid_ = std::make_shared<InterpolationGrid>(grid_points, values);

  // compute effective degrees of freedom via interpolation ---------
  // stabilize interpolation by restricting to plausible range
  Eigen::VectorXd infl_vec = ll_fit.col(1).cwiseMin(1.3).cwiseMax(-0.2);
  Eigen::MatrixXd infl(grid_size, grid_size);
  infl = Eigen::Map<Eigen::MatrixXd>(infl_vec.data(), grid_size, grid_size)
           .transpose();
  // don't normalize margins of the EDF! (norm_times = 0)
  auto infl_grid = InterpolationGrid(grid_points, infl, 0);
  if (discrete) {
    // for discrete, use mid ranks to compute EDF and log-likelihood
    // (this is closer to "observations" than jittered or "upper" pseudo data);
    // an observation counts once however often it is repeated
    psobs = 0.5 * (data.leftCols(2) + data.rightCols(2)).array();
    npars_ =
      infl_grid.interpolate(psobs)
        .cwiseQuotient(multiplicity(psobs, tools_stats::default_soft_scale()))
        .sum();
    npars_ = std::max(npars_, 1.0);
  } else {
    npars_ = std::max(infl_grid.interpolate(data).sum(), 1.0);
  }
  set_loglik(pdf(data).array().log().sum());
}
}
