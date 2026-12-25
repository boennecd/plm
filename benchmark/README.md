# Timing and accuracy of random-effects pldv

These scripts run from the repository root. They require pder and the dependencies
of the revisions being compared. The package build excludes this directory.

## Findings

The largest gains came from avoiding repeated probability calculations.
They depend on the design. Fixed 20-node Gauss–Hermite (GH20) on Donors ran 6.91× faster per
evaluation than the first C++ version in the paired comparison.
Adding a covariate with its slope set to zero changed that ratio to 8.26×
for a constant, 4.54× for eight values and 1.05× for unique values. The
likelihood and all scores for the original parameters agreed to within
1e-10 across these three variants, both fixed and adaptive.

**Fixed GH20 speedups of 2f81d2f** with the middle 50% of paired ratios in
parentheses. The two comparisons ran separately, so use the paired ratios
within a row.

| Data and baseline | Evaluation | Complete fit |
| --- | ---: | ---: |
| Donors A, vectorized R | 20.27× (13.34–20.83) | 5.58× (5.21–8.97) |
| Donors A, first C++ | 6.91× (6.43–8.08) | 2.72× (2.59–3.26) |
| Continuous, vectorized R | 3.04× (2.86–3.12) | 2.54× (2.35–3.79) |
| Continuous, first C++ | 1.11× (1.05–1.14) | 1.26× (1.19–1.42) |

**Complete fits against the first C++ implementation.** Times are medians
in milliseconds from the native comparison. The median of the paired ratios
can differ from the ratio of the two medians.

| Data | Rule | 97aea0d | 2f81d2f | Speedup (quartiles) | Faster pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| Donors A | Fixed GH20 | 179.0 | 57.5 | 2.72× (2.59–3.26) | 10/10 |
| Donors A | Fixed GK16 | 259.0 | 58.0 | 3.93× (3.74–4.54) | 10/10 |
| Donors A | Adaptive GH20 | 235.0 | 94.0 | 2.61× (2.43–2.72) | 10/10 |
| Donors A | Adaptive GK16 | 345.0 | 129.0 | 2.77× (2.39–3.12) | 10/10 |
| Continuous | Fixed GH20 | 184.0 | 140.0 | 1.26× (1.19–1.42) | 8/10 |
| Continuous | Fixed GK16 | 278.5 | 240.5 | 1.12× (1.11–1.22) | 8/10 |
| Continuous | Adaptive GH20 | 248.5 | 217.0 | 1.17× (1.12–1.32) | 8/10 |
| Continuous | Adaptive GK16 | 206.5 | 177.0 | 1.18× (1.16–1.19) | 9/10 |

All timed fits converged. The maximum absolute difference in the paired
checks against 97aea0d was 2.28e-13 or less for single evaluations and
2.48e-8 or less for fits, including standard errors. Floating-point
summation order can change the optimizer path. For example, on Donors A
the adaptive GK16 fit took 62 function evaluations versus 57 originally.

The machine was shared. Checks ran on other logical CPUs during part of
the study. In a separate run without those checks, the four Donors fit
speedups ranged from 2.51× to 3.56× and the continuous fit speedups from
1.13× to 1.28×. Treat small differences cautiously. For the larger
10,400-row continuous panel the fixed GH20 evaluation improved by just
1.07×. These results do not establish which rule will be fastest at a
given accuracy for a different dataset.

## What was measured

Each paired comparison uses two persistent R processes, one per installed
version. Workers run in turn on the same logical CPU. Each case has a warm-up
followed by ten pairs. A seeded permutation puts each version first five times.
The timer runs inside the worker. It excludes process startup, data preparation
and communication, and includes garbage collection during measurement.

An **evaluation** calls the objective at a common parameter vector and returns
the log likelihood and the full matrix of observation scores. Each timed block
contains 60 evaluations, or six for the 10,400-row panel. A **fit** calls
`pldv()` once with BFGS and its default starting procedure. That includes the
pooled fit, model setup, optimization and numerical Hessian. Every timed fit
must converge. GH20 means 20 Gauss–Hermite nodes. GK16 means Genz–Keister
level 16.

The raw CSV files contain milliseconds per call. The speedup is the median of
the ten paired ratios (before / after). The quartiles describe observed
variation across pairs. The script also reports
CPU time ratios and the number of faster pairs. `max_error` is the maximum
absolute difference during the untimed comparison of likelihood and scores
for evaluations, or log likelihood, coefficients and standard errors for fits.

| Raw data | Before | After | Scope |
| --- | --- | --- | --- |
| [vectorized.csv](results/vectorized.csv) | Vectorized R 02c382a | 2f81d2f | Fixed GH20 |
| [native.csv](results/native.csv) | Initial C++ 97aea0d | 2f81d2f | All 28 cases |
| [pooled.csv](results/pooled.csv) | Optimized C++ 783da7e | 4176a7d | Effect of converting the response once before optimization |
| [repeat.csv](results/repeat.csv) | Initial C++ 97aea0d | 4176a7d | Independent full fits with no other checks running |

Revision 2f81d2f passes censoring bounds directly to the likelihood to avoid
rounding them. The bounds used here are all exactly representable.

The Donors case uses `donation ~ treatment + prcontr` from the help page.
The three variants add a covariate with its coefficient set to zero.
`same` assigns a constant, `eight` cycles through eight values and `unique`
assigns a different value to every row. The predicted means, observations
and censoring stay fixed. Only the opportunity to group rows changes.
The simulated cases have 260 or 2,600 individuals, four observations each,
a continuous covariate and censoring at both 0 and 2.

## Reproduction

The runs used Debian 13, an Intel Xeon Platinum 8573C, R 4.5.0, reference BLAS,
GCC 14.2, quadLik 0.1.0 at 130e430, Rcpp 1.0.14, RcppArmadillo 14.4.2.1,
maxLik 1.5-2.1, collapse 2.1.0 and pder 1.0-2. The single CPU is configurable.
For the paired runs, install the same quadLik build in the normal library
path before building the five revisions.

```sh
set -eu
d=$(mktemp -d)
cpu=3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_MAKEVARS_USER="$d/Makevars"
printf '%s\n' 'CXXFLAGS=-O3 -g -Wall -pedantic' 'CXX17FLAGS=-O3 -g -Wall -pedantic' > "$R_MAKEVARS_USER"
for ref in 02c382a 97aea0d 783da7e 4176a7d 2f81d2f; do
    mkdir "$d/$ref" "$d/src-$ref"
    git archive "$ref" | tar -x -C "$d/src-$ref"
    R CMD INSTALL -l "$d/$ref" "$d/src-$ref"
done

taskset -c "$cpu" Rscript benchmark/paired.R "$d/02c382a" "$d/2f81d2f" "$d/vectorized.csv" vectorized
taskset -c "$cpu" Rscript benchmark/paired.R "$d/97aea0d" "$d/2f81d2f" "$d/native.csv"
taskset -c "$cpu" Rscript benchmark/paired.R "$d/783da7e" "$d/4176a7d" "$d/pooled.csv" fits
taskset -c "$cpu" Rscript benchmark/paired.R "$d/97aea0d" "$d/4176a7d" "$d/repeat.csv" fits
for name in vectorized native pooled repeat; do
    Rscript benchmark/summarize.R "$d/$name.csv"
done
Rscript benchmark/accuracy.R "$d/2f81d2f"
```

[accuracy.R](accuracy.R) holds parameters fixed for both Donors models and
compares quadrature with independent adaptive integration using
`stats::integrate()`. The largest absolute differences across the two models
were as follows.

| Rule | Fixed | Adaptive |
| --- | ---: | ---: |
| GH9 | 9.53e-3 | 6.46e-10 |
| GH20 | 5.66e-5 | 2.27e-13 |
| GK16 | 1.02e-3 | 2.27e-13 |
| GH65 | 4.55e-13 | 2.27e-13 |

These are differences at two parameter vectors. Accuracy can change with the
data and parameters. Check a higher order when choosing a rule for a new fit.

## Profiling

Collect profiles separately from elapsed timings. Example commands for Linux
on x86-64 use SIGURG (signal 23) to restrict native sampling to the warmed
evaluation loop. The direct R executable needs the normal R environment
variables, including R_HOME and the paths reported by `R.home()`.

```sh
for ref in 97aea0d 783da7e 4176a7d 2f81d2f; do
    taskset -c "$cpu" Rscript benchmark/profile.R "$d/$ref" donors fixed 160 fit
done
taskset -c "$cpu" Rscript benchmark/profile.R "$d/02c382a" donors fixed 1200 objective
for ref in 02c382a 4176a7d; do
    taskset -c "$cpu" Rscript benchmark/profile.R "$d/$ref" donors fixed 100 memory
done
export R_HOME=$(R RHOME)
export R_SHARE_DIR=$(Rscript -e 'cat(R.home(component = "share"))')
export R_INCLUDE_DIR=$(Rscript -e 'cat(R.home(component = "include"))')
export R_DOC_DIR=$(Rscript -e 'cat(R.home(component = "doc"))')
taskset -c "$cpu" gprofng collect app -p 10 -y SIGURG -F off -o "$d/fit.er" \
    "$R_HOME/bin/exec/R" --vanilla --slave -f benchmark/profile.R \
    --args "$d/4176a7d" donors fixed 50000 native
gprofng display text -functions "$d/fit.er"
```

### Where the time went

For the vectorized R evaluation on Donors, `Rprof` attributed 26% of
samples to `pnorm` and 12% to `dnorm`. These functions run compiled loops.
The R expression also creates several observation-by-node matrices.
Across 100 calls, `Rprofmem` recorded 2.73 MB of R allocations per evaluation
for 02c382a and 0.16 MB for 4176a7d. These counts exclude C++ heap allocations
and do not measure peak memory use.

With fixed GH20, 762 censored Donors rows need 15,240 CDF calls in the first
C++ implementation. Only six distinct censored combinations occur. Reusing
their values reduces the count to 120 per evaluation. Adaptive nodes depend
on the individual, which limits reuse to rows within the same individual.

In separate native profiles, the share of samples in the normal CDF fell
from 38% (97aea0d) to 3% (4176a7d) for Donors. It was still 38% for
continuous data at 4176a7d. The runs used 7,200 evaluations for the initial
version and continuous data and 50,000 for optimized Donors. GNU gprofng
reported a timer change from 10 ms to zero after the pause event at shutdown.
Treat these shares as approximate. All timings in the CSV files were
collected with profiling disabled.

The longer R profiles use 160 warmed complete fits per revision and a 10 ms
sampling interval. Integration accounted for 59% of samples on 97aea0d.
After removing repeated probability calculations, `Ops.pseries` accounted
for 16% on 783da7e. Converting the response once before optimization gave
a median speedup between 1.11× and 1.19× across the eight paired fit cases,
with identical fitted results. At 4176a7d, integration accounted for 16%,
the numerical Hessian for 12% and model frame construction for 12%.
Inclusive shares can overlap.

Repeating the profile at 2f81d2f put integration at 16.7%, the numerical
Hessian at 12.2%, `cbind` at 11.3% and model frame construction at 10.5%.
Even halving integration time alone would save about 8% of the Donors fit
at this order. The next places to measure are score matrix construction
and repeated model setup. For continuous data, computing normal probabilities
still takes a large share of evaluation time.
