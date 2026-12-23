# TLL performance notes

This branch (`perf/tll`) speeds up the nonparametric `tll` pair copula
without changing the public API or default behaviour. Results agree with
upstream to floating-point noise (see [Correctness](#correctness)).

Upstream base: `433c4b1e` (vinecopulib `main`). The files touched are
identical in `4cec4ece` (v1.0.1, the version pyvinecopulib vendors), so the
series applies there as well.

## Setup

| | |
|---|---|
| CPU | Intel Core i5-12600K (6 P-cores + 4 E-cores, 16 threads), Aalto workstation, shared |
| OS / compiler | Ubuntu 24.04, GCC 13.3 |
| Libraries | Eigen 3.4.0, Boost 1.83, wdm `c7ed0a2` |
| Flags | `-std=c++17 -O3 -DNDEBUG -march=x86-64-v3` (the pyvinecopulib wheel flags; `-std=c++17` without GNU extensions, so no FP contraction) |
| Pinning | benchmarks on the P-cores (`taskset -c 0-11`), builds and parity runs on the E-cores |

The host is a shared university machine, so timings carry a few percent of
noise; single runs that disagree with their neighbours by more than that
were rerun.

Files:

- `benchmarks/tll_perf/tll_bench.cpp`: wall-clock benchmark through the
  public API (fit for constant/linear/quadratic, `mult` 0.5/1/2, grid 30/50;
  pdf, cdf, hfunc1/2, hinv1/2, simulate, loglik; d = 10 vine selection with
  `{tll}`), n from 1e3 to 1e6, 1 and 10 threads. CSV output.
- `benchmarks/tll_perf/tll_parity.cpp`: dumps every quantity of interest
  with 17 significant digits (see below).
- `benchmarks/tll_perf/compare_tll_parity.py`: compares two dumps.
- `benchmarks/tll_perf/build.sh`: builds both with the wheel flags.
- `benchmarks/tll_perf/results/`: the CSVs and comparison tables quoted here.

```sh
bash benchmarks/tll_perf/build.sh . build/tll        # ARCH_FLAGS=... to override
build/tll/tll_bench all 1000000 5 > fit_and_eval.csv  # sections: fit eval vine all quick
build/tll/tll_parity parity.txt 100000 4
python3 benchmarks/tll_perf/compare_tll_parity.py base.txt parity.txt --markdown cmp.md
```

## Baseline profile

There was no `perf` access on the host (`perf_event_paranoid = 4`), so the
profile comes from callgrind and from chrono instrumentation of
`TllBicop::fit` (a script that wraps each stage in timers).

TLL fit, n = 1e5, constant, 1 thread: 1.2 s in total.

| stage | time | share |
|---|---:|---:|
| `fit_local_likelihood` (900 grid points x n Gaussian kernels) | 704 ms | 59 % |
| bandwidth: `pairwise_mcor` (ACE, FFT smoother) | 467 ms | 39 % |
| pseudo-observations + `qnorm` | 26 ms | 2 % |
| interpolation grid, npars, loglik | < 2 ms | |

At n = 1e6 the split is local likelihood 18.2 s, ACE 8.2 s, pseudo-obs
0.37 s.

Two findings shaped the work:

- Most of the kernel terms far from a grid point are products of two `dnorm`
  values that underflow into **subnormals**. Subnormal arithmetic is very slow
  on x86. Because of this, the constant method was *slower* than the
  quadratic one.
- In ACE, the second pass of the inner loop recomputes bit-identical
  values.

## Optimisations

Each optimisation is a separate commit. Gains are for a TLL fit with
`mult = 1`, grid 30, 1 thread, on a P-core (s).

| commit | change | n=1e5 const | n=1e5 quad | n=1e6 const | n=1e6 quad |
|---|---|---:|---:|---:|---:|
| upstream | | 1.27 | 1.31 | 27.9 | 24.7 |
| C1 | ACE: skip the repeated inner pass (bit-identical) | 1.20 | 1.27 | 26.2 | 21.4 |
| C2 | ACE: O(n) compensated moving-sum smoother instead of FFT | 0.86 | 1.02 | 20.8 | 16.1 |
| C3 | fused, vectorized kernel sums; exponent cutoff (no subnormals) | 0.29 | 0.34 | 4.58 | 4.65 |
| C4 | grid points in parallel with `controls.num_threads` | 0.39\* | 0.36 | 3.67 | 4.64 |
| C5 | O(1) h-functions, O(log m) inverses in `InterpolationGrid` | (eval only) | | | |
| C6 | skip kernel terms provably below double precision | 0.17 | 0.33 | 2.14 | 4.05 |
| C7 | own AVX2 exp, runtime dispatch on non-AVX2 x86 builds | 0.142 | 0.247 | 1.90 | 3.19 |

\* noise: C4 does not change the single-thread path.

C4 at 10 threads: n = 1e5 constant 0.20 s, n = 1e6 constant 2.96 s.

C5 (evaluation, n = 1e6, 1 thread): hfunc1 0.083 → 0.024 s, hfunc2 0.080
→ 0.024 s, hinv1/2 0.072 → 0.059 s, simulate 0.078 → 0.065 s. pdf, cdf and
loglik are unchanged.

Details:

1. **C1 – ACE inner pass.** `tools_stats::ace` ran its inner loop twice per
   outer iteration, and the second pass reproduced the first exactly. The
   loop now stops after one pass. Results are bit-identical: parity at
   `rtol = atol = 0`.
2. **C2 – ACE smoother.** The box-filter window smoother was an FFT
   convolution with zero padding. It is now a centred moving sum over
   Neumaier-compensated prefix sums. This is exact up to rounding, O(n), and
   removes the `unsupported/Eigen/FFT` include.
3. **C3 – fused kernel.**
   - The kernel is computed as `C * exp(g1 + g2)` with Eigen packets.
   - `g1` is shared along a grid row, because `B^{-1/2}` is lower triangular.
   - Arguments below -700 give an exact 0, so the loop never produces
     subnormals.
   - s0 and the first moments are accumulated in one pass. The quadratic
     method takes centred second moments in a second pass over the cached
     kernel values. This is the numerically better two-pass form.
4. **C4 – threads.** `Bicop::fit` hands `controls.get_num_threads()` to the
   family through a new protected `AbstractBicop::num_threads_` (default 1).
   The grid rows are split over the existing `ThreadPool`. Every grid point is
   still summed by one thread in a fixed order, so results do not depend on
   the thread count. `Vinecop::select` already divides threads between edges.
5. **C5 – interpolation.**
   - `InterpolationGrid` now also caches row and column totals.
   - The conditional distribution on a line between two grid lines is the
     linear combination of the two bracketing lines. `cond_cdf` is therefore
     O(1).
   - `cond_quantile` bisects the cumulative table and then solves the same
     quadratic as before.
6. **C6 – provable truncation.**
   - Observations are sorted into blocks by the first whitened coordinate,
     and each block by the second.
   - Each grid point sums only the ranges within `R = sqrt(160)` in both
     coordinates.
   - Every skipped term is at most `C e^{-80} w_max`. The fit checks that
     `(n - n_used) C e^{-80} w_max (R + |mu| + 1)^2 <= 2^-56 * s0`, and the
     same against the weighted sum. If the check fails, it sums everything.
   - So the skipped mass is below half an ulp of every computed sum.
7. **C7 – exponential and dispatch** (`misc/tools_kernel.hpp`).
   - The kernel loop gets a second implementation on GCC/Clang vector
     extensions, 4 doubles wide.
   - It uses an exp specialised for `[-708, 0]`: Cody–Waite reduction, a
     degree-13 Taylor polynomial, and exponent-bit scaling. There is no
     division and no special-case handling. It is ≤ 1 ulp from `std::exp`,
     the same as Eigen's `pexp`.
   - Microbenchmark on a P-core: 0.71 ns/exp against 1.47 ns for Eigen's
     `pexp`.
   - On x86 builds without `-mavx2`, the loop is compiled a second time with
     `__attribute__((target("avx2")))` and selected at run time with
     `__builtin_cpu_supports("avx2")`. This is the runtime dispatch asked for
     in #666, restricted to the one hot loop.
   - MSVC, non-x86-64 targets and builds that define
     `VINECOPULIB_NO_VECTOR_KERNELS` keep the generic Eigen-packet loop.

## Overall speedup

Tip of the branch vs upstream, same flags, same host. Medians of 3–5 runs
(2 runs for the slow baseline cases at n = 1e6). Times in seconds.

Fits (`mult = 1`, grid 30 unless stated otherwise):

| case | n | upstream 1 thr | tip 1 thr | speedup | upstream 10 thr | tip 10 thr | speedup |
|---|---:|---:|---:|---:|---:|---:|---:|
| constant | 1e4 | 0.0587 | 0.0153 | 3.8x | 0.0598 | 0.0116 | 5.2x |
| constant | 1e5 | 1.27 | 0.149 | 8.5x | 1.32 | 0.135 | 9.8x |
| constant | 1e6 | 27.9 | 2.17 | 12.9x | 27.5 | 2.21 | 12.4x |
| linear | 1e5 | 1.09 | 0.164 | 6.7x | 1.10 | 0.141 | 7.8x |
| linear | 1e6 | 24.1 | 2.26 | 10.7x | 27.9 | 2.39 | 11.7x |
| quadratic | 1e4 | 0.089 | 0.0234 | 3.8x | 0.090 | 0.0126 | 7.1x |
| quadratic | 1e5 | 1.31 | 0.261 | 5.0x | 1.33 | 0.200 | 6.7x |
| quadratic | 1e6 | 24.7 | 3.53 | 7.0x | 25.2 | 4.24 | 5.9x |
| constant, mult 0.5 | 1e6 | 39.4 | 2.09 | 18.8x | 43.5 | 2.45 | 17.8x |
| constant, grid 50 | 1e6 | 59.7 | 2.44 | 24.5x | 71.1 | 2.61 | 27.3x |
| quadratic, grid 50 | 1e6 | 49.4 | 6.20 | 8.0x | 50.6 | 5.34 | 9.5x |
| d = 10 vine, `{tll}` | 1e4 | 2.89 | 0.83 | 3.5x | 1.005 | 0.29–0.38 | 2.7–3.5x |
| d = 10 vine, `{tll}` | 1e5 | 73.2 | 10.1 | 7.3x | 47.2 | 5.86 | 8.1x |

Evaluation, n = 1e6, 1 thread (constant fit):

| | pdf | cdf | hfunc1 | hfunc2 | hinv1 | hinv2 | simulate | loglik |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| upstream | 0.022 | 0.048 | 0.083 | 0.080 | 0.072 | 0.072 | 0.078 | 0.025 |
| tip | 0.023 | 0.049 | 0.024–0.027 | 0.024–0.026 | 0.059–0.063 | 0.059–0.068 | 0.065–0.075 | 0.025–0.027 |

All rows are in `benchmarks/tll_perf/results/speedup_full.md` (raw data in
`upstream_*.csv` and `tip_all.csv`). The tip run shared the machine with a
test build on the E-cores, so its numbers are a few percent pessimistic: a
quiet run (`quick_C7.csv`) gave 1.90 s for n = 1e6 constant and 0.142 s for
n = 1e5.

Other builds of the tip, 1 thread, n = 1e5 / 1e6 constant:

- **`-march=x86-64`** (SSE2 baseline; AVX2 kernel picked at run time):
  0.37 s / 2.32 s. Upstream built the same way takes 4.43 s at n = 1e5, so
  the speedup is 12x.
- **`-DVINECOPULIB_NO_VECTOR_KERNELS`** (portable Eigen-packet loop, v3):
  0.16 s / 1.96 s at constant. Quadratic is 0.32 s / 3.76 s.

pyvinecopulib built against the branch vs the PyPI 1.0.1 wheel:

| fit | PyPI 1.0.1 | branch |
|---|---:|---:|
| n = 1e5 constant | 1.09 s | 0.148 s |
| n = 1e6 constant | 67 s | 4.9 s |
| d = 10 vine, n = 1e4, 10 threads | 0.91 s | 0.25 s |

loglik and npars are identical to 12 digits (`results/pyvinecopulib_check.txt`).

## Correctness

### Upstream test suite

All 817 tests pass on the branch tip. The configuration was
`-DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON`, with the R parity tests
against VineCopula switched on.

Five R-derivative tests failed in the parallel `ctest -j4` run. Each of them
installs VineCopula from GitHub into the same R library, and the parallel
installs collided on its lock. Run serially, all five pass. They are
parametric-family tests. See `results/ctest_summary.txt`.

### Parity

`tll_parity` covers the following:

- **Datasets:** Gaussian, Student, Clayton, Clayton 90°, Gumbel 180°/270°,
  Frank, independence, and a Gaussian mixture.
- **Sizes and seeds:** n = 500, 2000, 1e4 (seeds 1–3) and 1e5 (seed 1).
- **Fits:** constant/linear/quadratic. At n = 2000 it adds `mult` 0.5 and 2,
  grid 50, a weighted fit, and `select` over all families.
- **Recorded quantities:**
  - the grid values;
  - pdf, cdf, hfunc1/2 and hinv1/2 at 400 interior Halton points, plus 64
    points on the edges of the unit square;
  - simulate with a fixed seed;
  - loglik, npars, AIC and BIC.
- **Other cases:** a discrete pair, and d = 10 vines (n = 2000 and 1e4, with
  `{tll}` and mixed family sets, at 1 and 4 threads).

The selected families and vine structures (403 records) must match exactly.
All other values are compared with
`|a - b| <= 1e-300 + rtol * max(|a|, |b|)`.

Worst relative differences, branch tip vs upstream (full tables in
`benchmarks/tll_perf/results/parity_*.md`):

| quantity | tip vs upstream (v3) | tip vs upstream, both `-march=x86-64` | upstream x86-64 vs upstream v3 |
|---|---:|---:|---:|
| pdf (interior; vine) | 4.7e-11 | 5.3e-11 | 1.8e-10 |
| pdf at data / edges | 8.3e-14 / 1.4e-12 | 9.7e-14 / 9.4e-12 | |
| cdf | 2.8e-14 | 7.2e-14 | |
| hfunc1/2 | 2.6e-13 | 5.9e-13 | |
| hinv1/2 (interior) | 2.9e-13 | 3.0e-13 | |
| hinv1/2 (edges) | 1.0e-10 | 1.0e-10 | 1.5e-6 |
| simulate | 1.4e-14 | 2.5e-14 | |
| loglik / AIC / BIC | 3.1e-13 | 7e-14 | |
| npars | 2.5e-14, except one case (below) | 2.4e-14 | the same case |
| grid values | 7.5e-11 | 9.4e-11 | |
| families, structures | identical (403) | identical (403) | |

The 1e-10 gate fails in 18 of about 2 million compared values. 15 of
them are hinv edge points or grid values around 1e-160 to 1e-250 (worst:
4.9e-10). The other 3 are the npars/AIC/BIC case described below.

C1 alone is bit-identical (`results/parity_c1_exact.md`). The portable
build (`-DVINECOPULIB_NO_VECTOR_KERNELS`) passes the same gate
(`results/parity_tip_generic_vs_upstream.md`).

What the differences are:

- **C1 is bit-identical.** Every other commit reorders sums: SIMD lanes,
  the C2 prefix sums, and the C3 exponent form `exp(a+b)` instead of
  `exp(a) * exp(b)`.
- **Interior values agree to ≤ 3e-11 relative.** That bound is pdf, in a
  vine product of 9 pair densities. hfunc, hinv, cdf and simulate agree to
  ≤ 3e-13, and loglik, AIC and BIC to ≤ 3e-13.
- **Grid values reach about 1e-10 relative,** but only where the value
  itself is around 1e-160 to 1e-250 (the far tails of the local fit). They
  affect nothing downstream.
- **hinv on the edge of the unit square** (u_cond ≈ 0 or 1, p near 0 or 1)
  differs by up to 5e-10. There the inverse divides by a conditional density
  close to zero, so a 1e-16 change in the integrals moves the answer by that
  much.
- **One fit moves visibly:** Student, n = 2000, quadratic, `mult = 0.5`.
  npars goes from 67.870 to 68.418 (AIC/BIC follow; loglik does not). npars
  is the trace of the influence matrix, interpolated from per-point values
  that come from an `ldlt` solve of a nearly singular 5×5 local covariance.
  This is upstream's own instability, not something the branch introduced:
  **the same jump occurs between upstream compiled with `-march=x86-64` and
  with `-march=x86-64-v3`** (`results/parity_upstream_sse2_vs_v3.md`). That
  comparison also shows upstream moving by 1.5e-6 in hinv on the edges and
  by 1.8e-10 in a vine pdf, which is larger than anything the branch changes.

## What did not work or was not done

- **Thread scaling inside one fit is modest** (about 2× at 10 threads for
  n = 1e5, 1.2× at n = 1e6). After C3 and C6, the serial stages dominate:
  ACE (`pairwise_mcor`) and the pseudo-observations/`qnorm`. A d = 10 vine
  scales well (3.5–4×) because it parallelises over edges.
- **cdf is unchanged** (O(m²) per point via 2D integration). A 2D cumulative
  table would make it O(1), but cdf is not used by fitting or simulation.
- **FP contraction / FMA** (`-ffp-contract=fast`) made no difference to the
  exp microbenchmark and would change results, so it was not pursued.
- **Truncating the kernel without a proof** (fixed radius) is faster, but
  it can change results for heavy-weighted or degenerate data. C6 keeps the
  proof and the fallback.

## Remaining hotspots

After C6, n = 1e6, constant, 1 thread, on an E-core (chrono
instrumentation), 3.37 s in total:

| stage | time |
|---|---:|
| bandwidth (`pairwise_mcor` / ACE, 17 outer iterations) | 1.54 s |
| `fit_local_likelihood` | 1.03 s |
| pseudo-observations + `qnorm` | 0.76 s |
| loglik, npars, grid | 0.03 s |

At n = 1e5 (0.28 s in total), the split is: ACE 83 ms, local likelihood
150 ms, pseudo-observations 42 ms.

Next steps, by expected payoff:

1. **ACE.** Each outer iteration sorts and smooths n values. The sorts
   could be done once, since the orders of x and y do not change, and the
   iterations could reuse the permutations. ACE is also single-threaded.
2. **Pseudo-observations and `qnorm`.** `qnorm` goes through Boost's
   `erfc_inv`, which is scalar. A vectorised inverse normal (e.g. Wichura
   AS241 on packets) would help. The ranking in wdm is a sort plus a scan.
3. **cdf**, via a 2D cumulative table (see above).

## Upstreaming

- **Style.** Matches the repository's clang-format setup.
  - New internal code lives in `misc/tools_kernel.hpp`, a header without an
    `.ipp`, so `findHeaders.cmake` leaves it alone in precompiled builds.
  - `AbstractBicop::num_threads_` is protected and defaults to 1. Users
    see no API change.
- **CI.** The test suite needs nothing new. Suggested additions:
  - a job built with `-DVINECOPULIB_NO_VECTOR_KERNELS`;
  - a baseline x86-64 job, so the dispatch path is compiled;
  - the parity harness as a check against a stored dump, with the
    tolerances above.
- **MSVC.** The vector-extension kernel and the dispatch are behind
  `__GNUC__ || __clang__`. MSVC uses the Eigen-packet loop, which is
  portable and was the version measured in C3/C6. `__builtin_cpu_supports`
  is not used there.
- **macOS ARM / other architectures.** The vector-extension kernel is
  enabled on x86-64 only. Everywhere else the generic Eigen-packet loop runs:
  NEON on ARM, through Eigen. That loop was not run on ARM hardware here.
  GCC/Clang vector extensions would also compile to NEON, so enabling the
  fast kernel on ARM is a one-line change once it has been tested there.
- **Determinism across machines.** Results depend on the instruction set,
  as upstream's already do. They do not depend on the thread count.

## pyvinecopulib against this branch

Branches:

- vinecopulib `perf/tll-v1.0.1`: upstream `4cec4ece` (v1.0.1, the commit
  pyvinecopulib vendors) plus the seven perf commits, cherry-picked
  without conflicts.
- pyvinecopulib `perf/tll` (fork `PlayerPlanet/pyvinecopulib`): points the
  `lib/vinecopulib` submodule at that branch. There are no Python changes.

```sh
git clone --branch perf/tll --recurse-submodules --shallow-submodules     https://github.com/PlayerPlanet/pyvinecopulib.git
cd pyvinecopulib
uv venv && uv pip install .   # needs Eigen 3.4 and Boost (system or as in pypi.yml)
python -c "import pyvinecopulib as pv; print(pv.__version__)"
```

The pyvinecopulib build flags (`-march=x86-64-v3`) select the AVX2 kernel
directly.

On the workstation, the branch fits n = 1e5 (tll, constant) in 0.148 s
against 1.09 s for the PyPI 1.0.1 wheel. Results are identical to 12
digits. Full table: `results/pyvinecopulib_check.txt`.
