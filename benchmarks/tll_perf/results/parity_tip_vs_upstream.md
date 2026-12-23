| quantity | values | worst rel. diff | worst abs. diff | worst key |
|---|---:|---:|---:|---|
| aic | 395 | 3.09e-13 | 2.40e-09 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/aic` |
| bic | 395 | 2.41e-14 | 2.42e-09 | `vine/mixed/n=10000/threads=4/bic` |
| cdf | 154800 | 2.80e-14 | 5.55e-16 | `student/n=500/seed=2/quadratic/mult=1/grid=30/cdf` |
| cdf_edge | 24768 | 1.07e-13 | 5.55e-16 | `gumbel270/n=100000/seed=1/quadratic/mult=1/grid=30/cdf_edge` |
| grid_values | 384310 | 7.51e-11 | 2.93e-11 | `gumbel180/n=2000/seed=1/quadratic/mult=0.5/grid=30/grid_values` |
| hfunc1 | 154800 | 1.39e-13 | 3.98e-14 | `gmix/n=100000/seed=1/quadratic/mult=1/grid=30/hfunc1` |
| hfunc1_data | 77400 | 3.25e-14 | 2.31e-14 | `student/n=500/seed=2/quadratic/mult=1/grid=30/hfunc1_data` |
| hfunc1_edge | 24768 | 3.20e-13 | 4.55e-15 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/hfunc1_edge` |
| hfunc2 | 154800 | 2.55e-13 | 4.80e-14 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/hfunc2` |
| hfunc2_edge | 24768 | 3.20e-13 | 4.22e-15 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/hfunc2_edge` |
| hinv1 | 154800 | 2.85e-13 | 1.03e-13 | `gmix/n=10000/seed=3/constant/mult=1/grid=30/hinv1` |
| hinv1_edge | 24768 | 1.00e-10 | 4.75e-11 | `gumbel180/n=2000/seed=3/linear/mult=1/grid=30/hinv1_edge` |
| hinv2 | 154800 | 2.63e-13 | 2.08e-14 | `student/n=500/seed=2/quadratic/mult=1/grid=30/hinv2` |
| hinv2_edge | 24768 | 9.55e-11 | 3.78e-11 | `gmix/n=500/seed=2/quadratic/mult=1/grid=30/hinv2_edge` |
| loglik | 398 | 2.87e-13 | 1.20e-09 | `indep/n=100000/seed=1/quadratic/mult=1/grid=30/loglik` |
| npars | 390 | 2.45e-14 | 6.20e-12 | `gmix/n=10000/seed=3/constant/mult=1/grid=30/npars` |
| pdf | 156400 | 4.72e-11 | 5.40e-04 | `vine/mixed/n=10000/threads=4/pdf` |
| pdf_data | 77400 | 8.33e-14 | 1.02e-12 | `student/n=500/seed=2/quadratic/mult=1/grid=30/pdf_data` |
| pdf_edge | 24768 | 1.39e-12 | 6.82e-12 | `gmix/n=10000/seed=3/quadratic/mult=1/grid=30/pdf_edge` |
| simulate | 38700 | 1.44e-14 | 3.16e-15 | `gmix/n=10000/seed=3/linear/mult=1/grid=30/simulate` |

Discrete outcomes compared for identity: 403 records (selected families, vine structures).
Gate: |a - b| <= 1e-300 + 1e-10 * max(|a|, |b|); 18 failures.
FAIL clayton/n=10000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.560545803575019e-250 vs 7.560545802741136e-250 (rel 1.1e-10)
FAIL clayton/n=10000/seed=2/constant/mult=1/grid=30/hinv1_edge: 0.3128241151749181 vs 0.31282411510341646 (rel 2.29e-10)
FAIL clayton/n=10000/seed=3/quadratic/mult=1/grid=30/hinv1_edge: 0.21400316538994035 vs 0.21400316535252673 (rel 1.75e-10)
FAIL clayton/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge: 0.21107403504959496 vs 0.21107403513162531 (rel 3.89e-10)
FAIL clayton/n=2000/seed=1/constant/mult=1/grid=30/hinv1_edge: 0.179601991057732 vs 0.17960199108176958 (rel 1.34e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=0.5/grid=30/hinv1_edge: 0.06202671448891184 vs 0.06202671449518496 (rel 1.01e-10)
FAIL clayton/n=2000/seed=1/quadratic/mult=1/grid=30/hinv1_edge: 0.07375824034383628 vs 0.07375824033536905 (rel 1.15e-10)
FAIL clayton/n=2000/seed=1/quadratic/weighted/hinv1_edge: 0.06905442366115017 vs 0.06905442365223981 (rel 1.29e-10)
FAIL clayton/n=2000/seed=2/quadratic/mult=1/grid=30/hinv2_edge: 0.02737039368086943 vs 0.027370393684026856 (rel 1.15e-10)
FAIL clayton/n=2000/seed=3/constant/mult=1/grid=30/hinv2_edge: 0.07863014634568709 vs 0.07863014635610786 (rel 1.33e-10)
FAIL gumbel180/n=100000/seed=1/quadratic/mult=1/grid=30/hinv2_edge: 0.27522535009182525 vs 0.2752253501441503 (rel 1.9e-10)
FAIL gumbel180/n=500/seed=1/constant/mult=1/grid=30/hinv2_edge: 0.20674930758538296 vs 0.20674930754831083 (rel 1.79e-10)
FAIL gumbel270/n=2000/seed=1/constant/mult=0.5/grid=30/hinv1_edge: 0.4683594789959309 vs 0.468359479076241 (rel 1.71e-10)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/aic: -634.3606597327863 vs -633.2633422486683 (rel 0.00173)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/bic: -254.22999654891066 vs -250.05969496694615 (rel 0.0164)
FAIL student/n=2000/seed=1/quadratic/mult=0.5/grid=30/npars: 67.869538155634 vs 68.41819689769282 (rel 0.00802)
FAIL student/n=2000/seed=1/quadratic/mult=1/grid=30/grid_values: 7.99398390464058e-163 vs 7.993983905668019e-163 (rel 1.29e-10)
FAIL student/n=500/seed=2/quadratic/mult=1/grid=30/grid_values: 1.0762718789815397e-162 vs 1.0762718788438304e-162 (rel 1.28e-10)
