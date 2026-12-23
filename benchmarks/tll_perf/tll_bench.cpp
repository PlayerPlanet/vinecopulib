// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

// Wall-clock benchmark of the nonparametric `tll` family: bivariate fits,
// evaluation, simulation and a tll-only vine selection. Uses only the public
// API, so the same file builds against any vinecopulib tree (see build.sh).
//
// usage: tll_bench <section> [max_n] [reps]
//   section: fit | eval | vine | all | quick (a subset of fit: constant and
//            quadratic, default mult and grid, 1 and 10 threads)
// Output: CSV on stdout,
//   section,case,method,mult,grid,n,threads,seconds_median,seconds_min,reps

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>
#include <vinecopulib.hpp>

using namespace vinecopulib;

namespace {

size_t max_n = 1000000;
int reps_default = 5;

//! median and minimum of `reps` timings of `f` (at least one run; fewer
//! repetitions for slow cases so the whole suite stays bounded)
std::pair<double, double>
time_it(const std::function<void()>& f, int reps)
{
  std::vector<double> t;
  double total = 0.0;
  for (int r = 0; r < reps; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    f();
    auto t1 = std::chrono::steady_clock::now();
    t.push_back(std::chrono::duration<double>(t1 - t0).count());
    total += t.back();
    if ((r >= 1) && (total > 20.0)) {
      break;
    }
  }
  std::sort(t.begin(), t.end());
  return { t[t.size() / 2], t.front() };
}

void
row(const std::string& section,
    const std::string& name,
    const std::string& method,
    double mult,
    size_t grid,
    size_t n,
    size_t threads,
    std::pair<double, double> t,
    int reps)
{
  std::printf("%s,%s,%s,%g,%zu,%zu,%zu,%.6e,%.6e,%d\n",
              section.c_str(),
              name.c_str(),
              method.c_str(),
              mult,
              grid,
              n,
              threads,
              t.first,
              t.second,
              reps);
  std::fflush(stdout);
}

Eigen::MatrixXd
sim_pair(size_t n, int seed)
{
  // a moderately dependent, asymmetric-tailed copula
  Bicop cop(BicopFamily::student, 0, Eigen::Vector2d(0.6, 4.0));
  return cop.simulate(n, false, { seed, seed + 1 });
}

std::vector<size_t>
sizes()
{
  std::vector<size_t> out;
  for (size_t n : { 1000, 10000, 100000, 1000000 }) {
    if (n <= max_n) {
      out.push_back(n);
    }
  }
  return out;
}

int
reps_for(size_t n)
{
  return (n >= 1000000) ? 3 : reps_default;
}

bool quick = false;

void
bench_fit()
{
  for (size_t n : sizes()) {
    Eigen::MatrixXd u = sim_pair(n, 1);
    for (std::string method : { "constant", "linear", "quadratic" }) {
      if (quick && (method == "linear")) {
        continue;
      }
      for (double mult : { 1.0, 0.5, 2.0 }) {
        for (size_t grid : { 30, 50 }) {
          if (((grid != 30) && (mult != 1.0)) ||
              (quick && ((grid != 30) || (mult != 1.0)))) {
            continue;
          }
          for (size_t threads : { 1, 10 }) {
            FitControlsBicop controls({ BicopFamily::tll },
                                      "mle",
                                      method,
                                      mult,
                                      grid,
                                      "aic",
                                      Eigen::VectorXd(),
                                      0.9,
                                      true,
                                      true,
                                      threads);
            int reps = reps_for(n);
            auto t = time_it(
              [&] {
                Bicop bc;
                bc.select(u, controls);
              },
              reps);
            row("fit", "select", method, mult, grid, n, threads, t, reps);
          }
        }
      }
    }
  }
}

void
bench_eval()
{
  for (size_t n : sizes()) {
    Eigen::MatrixXd u = sim_pair(n, 3);
    for (std::string method : { "constant", "quadratic" }) {
      FitControlsBicop controls({ BicopFamily::tll });
      controls.set_nonparametric_method(method);
      Bicop bc;
      bc.select(sim_pair(10000, 5), controls);
      int reps = reps_for(n);
      auto go = [&](const std::string& name, std::function<void()> f) {
        row("eval", name, method, 1.0, 30, n, 1, time_it(f, reps), reps);
      };
      go("pdf", [&] { auto r = bc.pdf(u); });
      go("cdf", [&] { auto r = bc.cdf(u); });
      go("hfunc1", [&] { auto r = bc.hfunc1(u); });
      go("hfunc2", [&] { auto r = bc.hfunc2(u); });
      go("hinv1", [&] { auto r = bc.hinv1(u); });
      go("hinv2", [&] { auto r = bc.hinv2(u); });
      go("simulate", [&] { auto r = bc.simulate(n, false, { 7 }); });
      go("loglik", [&] { auto r = bc.loglik(u); });
    }
  }
}

void
bench_vine()
{
  const size_t d = 10;
  // data from a vine with Student / Clayton / Gumbel pairs
  auto structure = RVineStructure::simulate(d, false, { 11 });
  std::vector<std::vector<Bicop>> pcs(d - 1);
  for (size_t t = 0; t < d - 1; ++t) {
    for (size_t e = 0; e < d - t - 1; ++e) {
      double tau = (t == 0) ? 0.5 : (t == 1 ? 0.3 : 0.1);
      switch ((t + e) % 3) {
        case 0: {
          // rho = sin(tau * pi / 2)
          pcs[t].emplace_back(
            BicopFamily::student,
            0,
            Eigen::Vector2d(std::sin(tau * 1.5707963267948966), 5.0));
          break;
        }
        case 1: {
          Bicop b(BicopFamily::clayton);
          b.set_parameters(b.tau_to_parameters(tau));
          pcs[t].push_back(b);
          break;
        }
        default: {
          Bicop b(BicopFamily::gumbel, 180);
          b.set_parameters(b.tau_to_parameters(tau));
          pcs[t].push_back(b);
        }
      }
    }
  }
  Vinecop truth(structure, pcs);
  for (size_t n : { 10000, 100000 }) {
    if (n > max_n) {
      continue;
    }
    Eigen::MatrixXd u = truth.simulate(n, false, 1, { 21 });
    for (size_t threads : { 1, 10 }) {
      FitControlsVinecop controls({ BicopFamily::tll });
      controls.set_num_threads(threads);
      int reps = (n >= 100000) ? 2 : 3;
      auto t = time_it(
        [&] {
          Vinecop v(d);
          v.select(u, controls);
        },
        reps);
      row("vine", "select_d10", "constant", 1.0, 30, n, threads, t, reps);
    }
  }
}

} // namespace

int
main(int argc, char** argv)
{
  std::string section = (argc > 1) ? argv[1] : "all";
  if (argc > 2) {
    max_n = static_cast<size_t>(std::atof(argv[2]));
  }
  if (argc > 3) {
    reps_default = std::atoi(argv[3]);
  }
  std::printf(
    "section,case,method,mult,grid,n,threads,seconds_median,seconds_min,reps\n");
  quick = (section == "quick");
  if ((section == "fit") || (section == "all") || quick) {
    bench_fit();
  }
  if ((section == "eval") || (section == "all")) {
    bench_eval();
  }
  if ((section == "vine") || (section == "all")) {
    bench_vine();
  }
  return 0;
}
