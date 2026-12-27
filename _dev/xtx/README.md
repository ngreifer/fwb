# Clustered linear bootstrap with XtX

This branch changes the plain `lm` refit in `vcovFWB()`. For a fixed model
matrix X and offset-adjusted response y, compute X'WX and X'Wy once per
cluster, including prior weights. XtX uses the fitted model frame to preserve
factor structure. The QR fallback reuses the validation matrix. Each replicate combines
those matrices with its existing cluster weights and solves for the
coefficients by Cholesky. This works for numeric columns, contrasts and
interactions. The simulation, parallel dispatch and covariance calculation
are unchanged. Ordinary `fwb()` callbacks and GLMs are unaffected.

For p coefficients and G clusters the table alone needs 8 G p (p+1) bytes.
The branch skips it if it has more entries than the n by (p+1) input.
This is a storage rule, not a guarantee of a speedup. The original QR path
also handles unsupported fits and originally rank-deficient designs. A failed
or ill-conditioned Cholesky solve uses QR for that draw with the same weights.
In particular a multinomial draw can omit every cluster containing a rare
level. The result then needs QR's alias handling and original column order.
Normal equations lose precision on poorly conditioned designs. The condition
check is a safeguard, not a proof of numerical equivalence for all data.

## Measurements

Upstream fwb e202fce vs the initial PR revision a793cd8 (before factor reuse), XtX 0.0.1.6, R 4.5.3, Linux, one thread.
All models have 20,000 rows, positive prior weights and balanced clusters.
All cases used exponential bootstrap weights except the rare-level case,
which used multinomial draws. Times include preparation, RNG and covariance.
Each implementation ran in a separate fresh process per case. First call
includes lazy dependency loading. Warm times are medians of three subsequent
calls. The same seed is used each time. [Raw results](results.csv) include
all 11 cases. Each covariance and final RNG state was checked against upstream.

| Model | G | Draws | Warm ms, upstream / branch | Speedup | First ms, upstream / branch | Peak MiB, upstream / branch | R allocations MiB, upstream / branch |
|---|---:|---:|---:|---:|---:|---:|---:|
| Continuous, 8 coefficients | 100 | 1000 | 1278 / 54 | 23.7x | 1287 / 696 | 132 / 244 | 3382 / 50 |
| 5-level factor | 100 | 1000 | 1314 / 58 | 22.7x | 1261 / 748 | 131 / 244 | 3383 / 50 |
| 20-level factor | 100 | 100 | 515 / 36 | 14.3x | 495 / 836 | 133 / 259 | 841 / 84 |
| 10-level factor with varying slope | 100 | 100 | 465 / 32 | 14.5x | 491 / 712 | 136 / 257 | 808 / 81 |
| Continuous, smaller clusters | 2000 | 100 | 132 / 92 | 1.4x | 201 / 822 | 132 / 247 | 363 / 343 |
| Rare level in one cluster | 100 | 100 | 80 / 52 | 1.5x | 149 / 703 | 130 / 248 | 255 / 136 |
| Continuous, few draws | 100 | 5 | 18 / 21 | 0.86x | 78 / 670 | 114 / 242 | 39 / 45 |

Linux VmHWM measures peak resident memory for the whole process through
the timed runs. Rprofmem measures cumulative reported allocations during
one additional warm call. These answer different questions. XtX and its
dependencies increase fresh-process memory even when repeated fits allocate
much less. In a [second run](preloaded.csv) both processes loaded XtX before
timing to isolate that effect. Compare memory within that run. The second run
overlapped unrelated test activity, so use the primary run for timing.

## Reproduce

Install upstream e202fce and revision a793cd8 into separate R libraries. Make
XtX available to the branch via the normal library search path. From the
repository root on Linux, run

```sh
Rscript --vanilla _dev/xtx/benchmark.R /path/to/upstream-lib /path/to/branch-lib /tmp/fwb-results
PRELOAD_XTX=1 Rscript --vanilla _dev/xtx/benchmark.R /path/to/upstream-lib /path/to/branch-lib /tmp/fwb-results
```
