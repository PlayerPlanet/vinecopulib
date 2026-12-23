| quantity | values | worst rel. diff | worst abs. diff | worst key |
|---|---:|---:|---:|---|
| aic | 395 | 2.52e-13 | 3.59e-09 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/aic` |
| bic | 395 | 3.61e-14 | 3.61e-09 | `vine/mixed/n=10000/threads=4/bic` |
| cdf | 154800 | 2.85e-14 | 4.44e-16 | `student/n=500/seed=2/quadratic/mult=1/grid=30/cdf` |
| cdf_edge | 24768 | 1.07e-13 | 4.44e-16 | `gumbel270/n=100000/seed=1/quadratic/mult=1/grid=30/cdf_edge` |
| grid_values | 384310 | 7.51e-11 | 2.94e-11 | `gumbel180/n=2000/seed=1/quadratic/mult=0.5/grid=30/grid_values` |
| hfunc1 | 154800 | 1.39e-13 | 4.02e-14 | `gmix/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc1` |
| hfunc1_data | 77400 | 3.26e-14 | 2.32e-14 | `student/n=500/seed=2/quadratic/mult=1/grid=30/hfunc1_data` |
| hfunc1_edge | 24768 | 3.20e-13 | 4.55e-15 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/hfunc1_edge` |
| hfunc2 | 154800 | 2.55e-13 | 4.81e-14 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/hfunc2` |
| hfunc2_edge | 24768 | 3.20e-13 | 5.55e-15 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/hfunc2_edge` |
| hinv1 | 154800 | 3.28e-13 | 1.18e-13 | `gmix/n=10000/seed=3/constant/mult=1/grid=30/hinv1` |
| hinv1_edge | 24768 | 1.00e-10 | 3.84e-11 | `clayton/n=2000/seed=1/quadratic/mult=1/grid=50/hinv1_edge` |
| hinv2 | 154800 | 2.65e-13 | 2.10e-14 | `student/n=500/seed=2/quadratic/mult=1/grid=30/hinv2` |
| hinv2_edge | 24768 | 9.51e-11 | 5.04e-11 | `gumbel180/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge` |
| loglik | 398 | 2.39e-13 | 1.80e-09 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/loglik` |
| npars | 390 | 2.45e-14 | 6.20e-12 | `gmix/n=10000/seed=3/constant/mult=1/grid=30/npars` |
| pdf | 156400 | 7.73e-11 | 2.20e-04 | `vine/mixed/n=10000/threads=4/pdf` |
| pdf_data | 77400 | 8.40e-14 | 9.66e-13 | `student/n=500/seed=2/quadratic/mult=1/grid=30/pdf_data` |
| pdf_edge | 24768 | 1.39e-12 | 6.82e-12 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/pdf_edge` |
| simulate | 38700 | 1.41e-14 | 3.66e-15 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/simulate` |

Discrete outcomes compared for identity: 403 records (selected families, vine structures).
Gate: |a - b| <= 1e-300 + 1e-10 * max(|a|, |b|); 16 failures.
FAIL clayton/n=10000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.560545803575019e-250 vs 7.560545802741135e-250 (rel 1.1e-10)
FAIL clayton/n=10000/seed=2/constant/mult=1/grid=30/hinv1_edge: 0.3128241151749181 vs 0.3128241150676656 (rel 3.43e-10)
FAIL clayton/n=10000/seed=3/quadratic/mult=1/grid=30/hinv1_edge: 0.07796941886821261 vs 0.07796941885998243 (rel 1.06e-10)
FAIL clayton/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge: 0.21107403504959496 vs 0.21107403515211917 (rel 4.86e-10)
FAIL clayton/n=2000/seed=1/constant/weighted/hinv2_edge: 0.16079935023068342 vs 0.16079935024716033 (rel 1.02e-10)
FAIL clayton/n=2000/seed=1/linear/mult=1/grid=50/hinv2_edge: 0.10671440010741476 vs 0.10671440009649799 (rel 1.02e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=0.5/grid=30/hinv1_edge: 0.06202671448891184 vs 0.06202671449518497 (rel 1.01e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=1/grid=30/hinv1_edge: 0.07427008022760333 vs 0.07427008023888615 (rel 1.52e-10)
FAIL clayton/n=2000/seed=3/quadratic/mult=1/grid=30/hinv1_edge: 0.16933068722891811 vs 0.1693306872470965 (rel 1.07e-10)
FAIL gumbel180/n=10000/seed=2/constant/mult=1/grid=30/hinv1_edge: 0.35737225625989805 vs 0.3573722563125127 (rel 1.47e-10)
FAIL gumbel180/n=2000/seed=3/linear/mult=1/grid=30/hinv1_edge: 0.1465992720054241 vs 0.14659927197611133 (rel 2e-10)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/aic: -634.3606597327863 vs -633.2633422486686 (rel 0.00173)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/bic: -254.22999654891066 vs -250.05969496694627 (rel 0.0164)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/npars: 67.869538155634 vs 68.41819689769284 (rel 0.00802)
FAIL student/n=2000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.99398390464058e-163 vs 7.993983905668027e-163 (rel 1.29e-10)
FAIL student/n=500/seed=2/quadratic/mult=1/grid=30/grid_values: 1.0762718789815397e-162 vs 1.0762718788438306e-162 (rel 1.28e-10)
