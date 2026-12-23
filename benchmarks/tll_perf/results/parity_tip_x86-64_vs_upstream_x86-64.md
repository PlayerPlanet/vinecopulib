| quantity | values | worst rel. diff | worst abs. diff | worst key |
|---|---:|---:|---:|---|
| aic | 395 | 6.95e-14 | 9.31e-10 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/aic` |
| bic | 395 | 2.17e-14 | 9.17e-10 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/bic` |
| cdf | 154800 | 7.20e-14 | 5.55e-16 | `clayton90/n=100000/seed=1/quadratic/mult=1/grid=30/cdf` |
| cdf_edge | 24768 | 2.70e-13 | 4.44e-16 | `gumbel270/n=100000/seed=1/quadratic/mult=1/grid=30/cdf_edge` |
| grid_values | 384310 | 9.35e-11 | 1.88e-11 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/grid_values` |
| hfunc1 | 154800 | 5.91e-13 | 4.46e-14 | `gumbel180/n=2000/seed=1/quadratic/mult=1/grid=50/hfunc1` |
| hfunc1_data | 77400 | 6.90e-14 | 2.65e-14 | `clayton/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc1_data` |
| hfunc1_edge | 24768 | 5.28e-13 | 1.10e-14 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc1_edge` |
| hfunc2 | 154800 | 1.93e-13 | 5.46e-14 | `gmix/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc2` |
| hfunc2_edge | 24768 | 5.23e-13 | 1.15e-14 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc2_edge` |
| hinv1 | 154800 | 1.31e-13 | 5.66e-14 | `gmix/n=10000/seed=3/constant/mult=1/grid=30/hinv1` |
| hinv1_edge | 24768 | 1.00e-10 | 3.84e-11 | `gumbel180/n=2000/seed=3/linear/mult=1/grid=30/hinv1_edge` |
| hinv2 | 154800 | 3.00e-13 | 2.37e-14 | `student/n=500/seed=2/quadratic/mult=1/grid=30/hinv2` |
| hinv2_edge | 24768 | 9.10e-11 | 3.22e-11 | `gumbel180/n=500/seed=3/linear/mult=1/grid=30/hinv2_edge` |
| loglik | 398 | 2.78e-14 | 4.66e-10 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/loglik` |
| npars | 390 | 2.35e-14 | 2.47e-12 | `clayton/n=100000/seed=1/quadratic/mult=1/grid=30/npars` |
| pdf | 156400 | 5.32e-11 | 2.33e-03 | `vine/mixed/n=10000/threads=4/pdf` |
| pdf_data | 77400 | 9.67e-14 | 2.02e-12 | `student/n=500/seed=2/quadratic/mult=1/grid=30/pdf_data` |
| pdf_edge | 24768 | 9.43e-12 | 1.88e-11 | `student/n=500/seed=2/quadratic/mult=1/grid=30/pdf_edge` |
| simulate | 38700 | 2.51e-14 | 3.33e-15 | `clayton/n=100000/seed=1/quadratic/mult=1/grid=30/simulate` |

Discrete outcomes compared for identity: 403 records (selected families, vine structures).
Gate: |a - b| <= 1e-300 + 1e-10 * max(|a|, |b|); 18 failures.
FAIL clayton/n=10000/seed=1/constant/mult=1/grid=30/hinv2_edge: 0.11024935653754593 vs 0.11024935651972453 (rel 1.62e-10)
FAIL clayton/n=10000/seed=2/constant/mult=1/grid=30/hinv1_edge: 0.3221527577541806 vs 0.3221527576950454 (rel 1.84e-10)
FAIL clayton/n=10000/seed=2/linear/mult=1/grid=30/hinv2_edge: 0.16593131610497316 vs 0.165931316087809 (rel 1.03e-10)
FAIL clayton/n=10000/seed=3/constant/mult=1/grid=30/hinv1_edge: 0.07943819816347507 vs 0.07943819815483097 (rel 1.09e-10)
FAIL clayton/n=10000/seed=3/quadratic/mult=1/grid=30/hinv1_edge: 0.07796941886546907 vs 0.07796941887369935 (rel 1.06e-10)
FAIL clayton/n=100000/seed=1/linear/mult=1/grid=30/hinv2_edge: 0.04759899969887405 vs 0.04759899970551511 (rel 1.4e-10)
FAIL clayton/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge: 0.2110740350699998 vs 0.2110740351726053 (rel 4.86e-10)
FAIL clayton/n=2000/seed=1/constant/weighted/hinv1_edge: 0.16600141803299825 vs 0.1660014180121353 (rel 1.26e-10)
FAIL clayton/n=2000/seed=1/linear/weighted/hinv1_edge: 0.18832850118883165 vs 0.18832850121708902 (rel 1.5e-10)
FAIL clayton/n=2000/seed=3/quadratic/mult=1/grid=30/hinv1_edge: 0.1693306872289181 vs 0.169330687207104 (rel 1.29e-10)
FAIL clayton90/n=10000/seed=3/linear/mult=1/grid=30/hinv1_edge: 0.22366385347999654 vs 0.2236638535096359 (rel 1.33e-10)
FAIL gmix/n=100000/seed=1/quadratic/mult=1/grid=30/grid_values: 6.387389488375694e-287 vs 6.387389487660187e-287 (rel 1.12e-10)
FAIL gumbel180/n=10000/seed=1/constant/mult=1/grid=30/hinv2_edge: 0.25267201640568404 vs 0.252672016366601 (rel 1.55e-10)
FAIL gumbel180/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge: 0.2752253500656609 vs 0.27522535010491067 (rel 1.43e-10)
FAIL gumbel180/n=500/seed=1/constant/mult=1/grid=30/hinv2_edge: 0.20571646181962477 vs 0.20571646176054278 (rel 2.87e-10)
FAIL student/n=2000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.9939839031289e-163 vs 7.99398390500129e-163 (rel 2.34e-10)
FAIL student/n=2000/seed=1/quadratic/mult=1/grid=50/grid_values: 7.575481265653523e-237 vs 7.575481263764825e-237 (rel 2.49e-10)
FAIL student/n=500/seed=2/quadratic/mult=1/grid=30/grid_values: 6.80734861987691e-119 vs 6.807348621033824e-119 (rel 1.7e-10)
