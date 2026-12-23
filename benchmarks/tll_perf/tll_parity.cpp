// Copyright © 2016-2026 Thomas Nagler and Thibault Vatter
//
// This file is part of the vinecopulib library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory of
// vinecopulib or https://vinecopulib.github.io/vinecopulib/.

// Numerical parity dump for the nonparametric `tll` family. Uses only the
// public API, so the same file builds against the baseline and the optimized
// tree (see build.sh); compare two dumps with compare_tll_parity.py.
//
// Every record is one line: `<key> <count> <v1> ... <vcount>`, values printed
// with 17 significant digits. Keys are slash-separated:
//   <dataset>/n=<n>/seed=<s>/<method>/mult=<m>/grid=<g>/<quantity>
//
// usage: tll_parity <out_file> [max_n] [num_threads]

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <vector>
#include <vinecopulib.hpp>

using namespace vinecopulib;

namespace {

FILE* out = nullptr;
size_t fit_threads = 1;
const Eigen::Index n_interior = 400; // Halton points first in eval_points()

void
put(const std::string& key, const Eigen::MatrixXd& v)
{
  std::fprintf(out, "%s %td", key.c_str(), v.size());
  for (Eigen::Index i = 0; i < v.size(); ++i) {
    std::fprintf(out, " %.17g", v.data()[i]);
  }
  std::fprintf(out, "\n");
}

void
put(const std::string& key, double v)
{
  put(key, Eigen::MatrixXd::Constant(1, 1, v));
}

//! a two-component Gaussian mixture, turned into pseudo-observations
Eigen::MatrixXd
gaussian_mixture(size_t n, int seed)
{
  std::mt19937 gen(static_cast<unsigned>(seed));
  std::normal_distribution<double> z;
  std::bernoulli_distribution comp(0.35);
  Eigen::MatrixXd x(n, 2);
  for (size_t i = 0; i < n; ++i) {
    double z1 = z(gen), z2 = z(gen);
    if (comp(gen)) {
      // component around (1.5, -1), negatively correlated
      x(i, 0) = 1.5 + 0.6 * z1;
      x(i, 1) = -1.0 + 0.6 * (-0.7 * z1 + std::sqrt(1 - 0.49) * z2);
    } else {
      x(i, 0) = z1;
      x(i, 1) = 0.8 * z1 + 0.6 * z2;
    }
  }
  return tools_stats::to_pseudo_obs(x);
}

struct Dataset
{
  std::string name;
  std::function<Eigen::MatrixXd(size_t, int)> sim;
};

Dataset
parametric(const std::string& name, BicopFamily fam, int rot, double tau)
{
  return { name, [=](size_t n, int seed) {
            Bicop b(fam, rot);
            if (fam == BicopFamily::student) {
              b.set_parameters(
                Eigen::Vector2d(std::sin(tau * 1.5707963267948966), 4.0));
            } else if (fam != BicopFamily::indep) {
              b.set_parameters(b.tau_to_parameters(tau));
            }
            return b.simulate(n, false, { seed, 1000 + seed });
          } };
}

std::vector<Dataset>
datasets()
{
  return {
    parametric("gaussian", BicopFamily::gaussian, 0, 0.5),
    parametric("student", BicopFamily::student, 0, 0.4),
    parametric("clayton", BicopFamily::clayton, 0, 0.5),
    parametric("clayton90", BicopFamily::clayton, 90, -0.4),
    parametric("gumbel180", BicopFamily::gumbel, 180, 0.6),
    parametric("gumbel270", BicopFamily::gumbel, 270, -0.3),
    parametric("frank", BicopFamily::frank, 0, -0.4),
    parametric("indep", BicopFamily::indep, 0, 0.0),
    { "gmix", gaussian_mixture },
  };
}

//! evaluation points: a Halton set plus points near the edges and corners
Eigen::MatrixXd
eval_points()
{
  Eigen::MatrixXd h = tools_stats::ghalton(n_interior, 2, { 5, 6 });
  std::vector<double> edge = { 1e-12, 1e-6, 1e-3, 0.02, 0.5, 0.98, 0.999,
                               1 - 1e-6 };
  Eigen::MatrixXd e(edge.size() * edge.size(), 2);
  for (size_t i = 0; i < edge.size(); ++i) {
    for (size_t j = 0; j < edge.size(); ++j) {
      e(i * edge.size() + j, 0) = edge[i];
      e(i * edge.size() + j, 1) = edge[j];
    }
  }
  Eigen::MatrixXd u(h.rows() + e.rows(), 2);
  u << h, e;
  return u;
}

void
dump_fit(const std::string& prefix,
         const Eigen::MatrixXd& data,
         const FitControlsBicop& controls,
         const Eigen::MatrixXd& u)
{
  Bicop bc;
  bc.select(data, controls);
  put(prefix + "/family", static_cast<double>(bc.get_family()));
  put(prefix + "/grid_values", bc.get_parameters());
  put(prefix + "/npars", bc.get_npars());
  put(prefix + "/loglik", bc.get_loglik());
  put(prefix + "/aic", bc.get_aic());
  put(prefix + "/bic", bc.get_bic());
  // interior (Halton) points and edge/corner points are reported apart: at
  // the edges the h-function inverses are ill-conditioned (they invert a cdf
  // whose density is nearly zero), so they amplify any perturbation
  const Eigen::Index ni = n_interior;
  const Eigen::Index ne = u.rows() - ni;
  auto both = [&](const std::string& name, const Eigen::VectorXd& v) {
    put(prefix + "/" + name, v.head(ni));
    put(prefix + "/" + name + "_edge", v.tail(ne));
  };
  both("pdf", bc.pdf(u));
  both("cdf", bc.cdf(u));
  both("hfunc1", bc.hfunc1(u));
  both("hfunc2", bc.hfunc2(u));
  both("hinv1", bc.hinv1(u));
  both("hinv2", bc.hinv2(u));
  put(prefix + "/simulate", bc.simulate(50, false, { 3, 4 }));
  // the data themselves, as a vine would evaluate them
  Eigen::MatrixXd head = data.topRows(std::min<Eigen::Index>(data.rows(), 200));
  put(prefix + "/pdf_data", bc.pdf(head));
  put(prefix + "/hfunc1_data", bc.hfunc1(head));
}

FitControlsBicop
tll_controls(const std::string& method, double mult, size_t grid)
{
  return FitControlsBicop({ BicopFamily::tll },
                          "mle",
                          method,
                          mult,
                          grid,
                          "aic",
                          Eigen::VectorXd(),
                          0.9,
                          true,
                          true,
                          fit_threads);
}

} // namespace

int
main(int argc, char** argv)
{
  if (argc < 2) {
    std::fprintf(stderr, "usage: tll_parity <out_file> [max_n] [threads]\n");
    return 1;
  }
  out = std::fopen(argv[1], "w");
  size_t max_n = (argc > 2) ? static_cast<size_t>(std::atof(argv[2])) : 100000;
  if (argc > 3) {
    fit_threads = static_cast<size_t>(std::atoi(argv[3]));
  }
  const Eigen::MatrixXd u = eval_points();

  for (const auto& ds : datasets()) {
    std::fprintf(stderr, "%s\n", ds.name.c_str());
    for (size_t n : { 500, 2000, 10000, 100000 }) {
      if (n > max_n) {
        continue;
      }
      std::vector<int> seeds = (n >= 100000) ? std::vector<int>{ 1 }
                                             : std::vector<int>{ 1, 2, 3 };
      for (int seed : seeds) {
        Eigen::MatrixXd data = ds.sim(n, seed);
        std::string base = ds.name + "/n=" + std::to_string(n) +
                           "/seed=" + std::to_string(seed);
        for (std::string method : { "constant", "linear", "quadratic" }) {
          std::vector<double> mults = { 1.0 };
          if ((n == 2000) && (seed == 1)) {
            mults = { 1.0, 0.5, 2.0 };
          }
          for (double mult : mults) {
            char m[32];
            std::snprintf(m, sizeof(m), "%g", mult);
            std::string key =
              base + "/" + method + "/mult=" + m + "/grid=30";
            dump_fit(key, data, tll_controls(method, mult, 30), u);
          }
          if ((n == 2000) && (seed == 1)) {
            dump_fit(base + "/" + method + "/mult=1/grid=50",
                     data,
                     tll_controls(method, 1.0, 50),
                     u);
            // weighted fit
            Eigen::VectorXd w = 0.5 + tools_stats::simulate_uniform(
                                        n, 1, false, { 9 })
                                        .col(0)
                                        .array();
            auto controls = tll_controls(method, 1.0, 30);
            controls.set_weights(w);
            dump_fit(base + "/" + method + "/weighted", data, controls, u);
          }
        }
        if ((n == 2000) && (seed == 1)) {
          // selection among all families, tll included
          FitControlsBicop all;
          all.set_num_threads(fit_threads);
          dump_fit(base + "/select_all", data, all, u);
        }
      }
    }
  }

  // discrete margins: the latent-sample route through the same estimator
  {
    std::fprintf(stderr, "discrete\n");
    Eigen::MatrixXd x = parametric("g", BicopFamily::gaussian, 0, 0.5)
                          .sim(1000, 4);
    Eigen::MatrixXd ud(1000, 4);
    ud.col(0) = (x.col(0) * 6).array().ceil() / 6;
    ud.col(1) = x.col(1);
    ud.col(2) = (x.col(0) * 6).array().floor() / 6;
    ud.col(3) = x.col(1);
    for (std::string method : { "constant", "linear", "quadratic" }) {
      Bicop bc(BicopFamily::indep, 0, Eigen::MatrixXd(), { "d", "c" });
      bc.fit(ud, tll_controls(method, 1.0, 30));
      std::string key = "discrete/" + method;
      put(key + "/grid_values", bc.get_parameters());
      put(key + "/npars", bc.get_npars());
      put(key + "/loglik", bc.get_loglik());
    }
  }

  // vines: tll only, and a mixed family set in which tll competes
  {
    const size_t d = 10;
    auto structure = RVineStructure::simulate(d, false, { 11 });
    std::vector<std::vector<Bicop>> pcs(d - 1);
    for (size_t t = 0; t < d - 1; ++t) {
      for (size_t e = 0; e < d - t - 1; ++e) {
        double tau = (t == 0) ? 0.5 : (t == 1 ? 0.3 : 0.1);
        BicopFamily fam = ((t + e) % 2) ? BicopFamily::clayton
                                         : BicopFamily::gumbel;
        Bicop b(fam, ((t + e) % 4 == 3) ? 180 : 0);
        b.set_parameters(b.tau_to_parameters(tau));
        pcs[t].push_back(b);
      }
    }
    Vinecop truth(structure, pcs);
    for (size_t n : { 2000, 10000 }) {
      if (n > max_n) {
        continue;
      }
      std::fprintf(stderr, "vine n=%zu\n", n);
      Eigen::MatrixXd data = truth.simulate(n, false, 1, { 21 });
      Eigen::MatrixXd test = truth.simulate(200, false, 1, { 22 });
      std::vector<std::pair<std::string, std::vector<BicopFamily>>> sets = {
        { "tll", { BicopFamily::tll } },
        { "mixed",
          { BicopFamily::gaussian,
            BicopFamily::clayton,
            BicopFamily::gumbel,
            BicopFamily::tll } },
      };
      for (const auto& s : sets) {
        for (size_t threads : { size_t(1), fit_threads }) {
          FitControlsVinecop controls(s.second);
          controls.set_num_threads(threads);
          Vinecop v(d);
          v.select(data, controls);
          std::string key = "vine/" + s.first + "/n=" + std::to_string(n) +
                            "/threads=" + std::to_string(threads);
          auto fams = v.get_all_families();
          Eigen::MatrixXd f(d - 1, d - 1);
          f.setZero();
          for (size_t t = 0; t < fams.size(); ++t) {
            for (size_t e = 0; e < fams[t].size(); ++e) {
              f(t, e) = static_cast<double>(fams[t][e]);
            }
          }
          put(key + "/families", f);
          put(key + "/matrix", v.get_matrix().cast<double>());
          put(key + "/loglik", v.get_loglik());
          put(key + "/aic", v.get_aic());
          put(key + "/bic", v.get_bic());
          put(key + "/pdf", v.pdf(test));
          if (threads == fit_threads) {
            break;
          }
        }
      }
    }
  }
  std::fclose(out);
  return 0;
}
