| quantity | values | worst rel. diff | worst abs. diff | worst key |
|---|---:|---:|---:|---|
| aic | 395 | 8.33e-14 | 1.08e-09 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/aic` |
| bic | 395 | 5.72e-14 | 9.90e-10 | `gumbel270/n=2000/seed=1/constant/mult=1/grid=50/bic` |
| cdf | 154800 | 4.48e-12 | 3.36e-14 | `clayton90/n=2000/seed=1/select_all/cdf` |
| cdf_edge | 24768 | 4.52e-12 | 3.35e-14 | `clayton90/n=2000/seed=1/select_all/cdf_edge` |
| grid_values | 384310 | 9.72e-11 | 8.03e-12 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/grid_values` |
| hfunc1 | 154800 | 1.98e-11 | 2.07e-13 | `gumbel180/n=2000/seed=1/select_all/hfunc1` |
| hfunc1_data | 77400 | 6.49e-12 | 1.96e-13 | `gumbel180/n=10000/seed=3/linear/mult=1/grid=30/hfunc1_data` |
| hfunc1_edge | 24768 | 1.39e-11 | 2.99e-13 | `clayton90/n=2000/seed=1/select_all/hfunc1_edge` |
| hfunc2 | 154800 | 3.86e-12 | 2.22e-13 | `clayton90/n=2000/seed=1/select_all/hfunc2` |
| hfunc2_edge | 24768 | 4.70e-12 | 2.99e-13 | `clayton/n=2000/seed=1/select_all/hfunc2_edge` |
| hinv1 | 154800 | 1.42e-12 | 2.57e-13 | `gumbel180/n=2000/seed=1/select_all/hinv1` |
| hinv1_edge | 24768 | 1.00e-10 | 4.75e-11 | `clayton/n=2000/seed=1/quadratic/mult=1/grid=50/hinv1_edge` |
| hinv2 | 154800 | 8.86e-13 | 3.33e-13 | `gumbel180/n=2000/seed=1/select_all/hinv2` |
| hinv2_edge | 24768 | 9.67e-11 | 6.30e-11 | `clayton/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge` |
| loglik | 398 | 6.68e-14 | 5.53e-10 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/loglik` |
| npars | 390 | 1.30e-13 | 1.52e-11 | `gumbel180/n=100000/seed=1/quadratic/mult=1/grid=30/npars` |
| pdf | 156400 | 9.48e-11 | 1.97e-03 | `vine/mixed/n=2000/threads=4/pdf` |
| pdf_data | 77400 | 1.97e-12 | 3.45e-10 | `gumbel180/n=10000/seed=3/quadratic/mult=1/grid=30/pdf_data` |
| pdf_edge | 24768 | 2.83e-11 | 2.21e-03 | `gaussian/n=2000/seed=1/select_all/pdf_edge` |
| simulate | 38700 | 8.00e-13 | 2.68e-13 | `gumbel180/n=2000/seed=1/select_all/simulate` |

Discrete outcomes compared for identity: 403 records (selected families, vine structures).
Gate: |a - b| <= 1e-300 + 1e-10 * max(|a|, |b|); 24 failures.
FAIL clayton/n=10000/seed=2/constant/mult=1/grid=30/hinv1_edge: 0.3128241151749181 vs 0.31282411506766594 (rel 3.43e-10)
FAIL clayton/n=100000/seed=1/linear/mult=1/grid=30/hinv2_edge: 0.04759899970385496 vs 0.04759899969887405 (rel 1.05e-10)
FAIL clayton/n=2000/seed=1/linear/mult=1/grid=50/hinv1_edge: 0.17912536701401527 vs 0.17912536703352794 (rel 1.09e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=0.5/grid=30/hinv1_edge: 0.06202671448891184 vs 0.06202671449518464 (rel 1.01e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=1/grid=30/hinv1_edge: 0.07375824034383628 vs 0.07375824033536901 (rel 1.15e-10)
FAIL clayton/n=2000/seed=1/select_all/hinv1_edge: 1.4695966095032578e-07 vs 1.4695966128055005e-07 (rel 2.25e-09)
FAIL clayton/n=2000/seed=1/select_all/hinv2_edge: 1.4695966095032578e-07 vs 1.4695966128055005e-07 (rel 2.25e-09)
FAIL clayton/n=500/seed=1/constant/mult=1/grid=30/hinv2_edge: 0.4120963225254225 vs 0.4120963224808017 (rel 1.08e-10)
FAIL clayton90/n=2000/seed=1/select_all/hinv1_edge: 0.0938394627914499 vs 0.09383946274843191 (rel 4.58e-10)
FAIL clayton90/n=2000/seed=1/select_all/hinv2_edge: 0.9848460719066184 vs 0.9848465053690233 (rel 4.4e-07)
FAIL frank/n=2000/seed=1/select_all/cdf_edge: 8.029025307023513e-18 vs 8.02944882349714e-18 (rel 5.27e-05)
FAIL frank/n=2000/seed=1/select_all/hfunc2_edge: 8.02902189178667e-12 vs 8.029243936391595e-12 (rel 2.77e-05)
FAIL gumbel180/n=2000/seed=1/quadratic/mult=0.5/grid=30/hinv1_edge: 0.0323737904458088 vs 0.032373790451139216 (rel 1.65e-10)
FAIL gumbel180/n=2000/seed=1/select_all/hinv1_edge: 6.536586391425736e-05 vs 6.53659593452538e-05 (rel 1.46e-06)
FAIL gumbel180/n=2000/seed=1/select_all/hinv2_edge: 6.536586391425736e-05 vs 6.53659593452538e-05 (rel 1.46e-06)
FAIL gumbel180/n=500/seed=3/linear/mult=1/grid=30/hinv2_edge: 0.1562431574204903 vs 0.15624315743826184 (rel 1.14e-10)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/aic: -634.3606597327863 vs -633.263342248669 (rel 0.00173)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/bic: -254.22999654891066 vs -250.05969496694695 (rel 0.0164)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/npars: 67.869538155634 vs 68.41819689769281 (rel 0.00802)
FAIL student/n=2000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.99398390464058e-163 vs 7.9939839031289e-163 (rel 1.89e-10)
FAIL student/n=2000/seed=1/select_all/cdf_edge: 3.031372396268766e-11 vs 3.031372962623667e-11 (rel 1.87e-07)
FAIL student/n=500/seed=2/quadratic/mult=1/grid=30/grid_values: 6.807348620794455e-119 vs 6.80734861987691e-119 (rel 1.35e-10)
FAIL vine/mixed/n=10000/threads=1/pdf: 6695.872356458124 vs 6695.872355278737 (rel 1.76e-10)
FAIL vine/mixed/n=10000/threads=4/pdf: 6695.872356458124 vs 6695.872355278737 (rel 1.76e-10)
