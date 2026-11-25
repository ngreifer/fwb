# TASKS

## Future ideas

Grouped by who benefits most. Only `fwb_control()` (under "For package authors") has a design; none has been started. Downstream users as of 2026-11-19: *apm* (Imports); *adrftools*, *marginaleffects*, *WeightIt*, *optweight*, *insight*, *futurize*, *progressify* (Suggests). *WeightIt*, *marginaleffects*, and *adrftools* all call `fwb()` inside their own wrappers.

### For users

#### Keep going when a replicate fails

An error in any replicate aborts the whole run and discards the replicates already finished. Only the call on the unit-weighted data is wrapped (`try_fetch()` in `fwb()`); `call_statistic()` in the loop is not. Long runs with models that occasionally fail to converge on a weighted sample are where this hurts.

- Add something like `on.error = c("stop", "NA")`: record the replicate index and error message, return an `NA` row, and report a tally at the end.
- Collapse repeated warnings from `statistic` into one summary ("warning X occurred in 37 of 999 replicates") instead of a flood. *WeightIt* already wraps `fwb()` in its own `with_delayed_warnings()` for this.
- Downstream code already copes with `NA` rows (`summary()` warns; simultaneous inference errors), so this mostly needs the bookkeeping and a printed record of which replicates failed.

#### Add replicates to an existing run, and report Monte Carlo error

Per-replicate streams come from a chain of `parallel::nextRNGStream()` calls (`make_stream_seeds()`), so replicate $R + 1$ is just the next link. Extending a run by 500 replicates could give exactly what `fwb(R = R + 500)` would have, with no refitting of the first $R$.

- Interface: `update(fit, R = 2000)` or a dedicated function. It needs the last stream stored, or the ability to regenerate it from the stored seeds.
- With `simple = FALSE` the matrix comes from a single seed, so extension would need the RNG state saved after the draw. Possibly support extension only for `simple = TRUE`.
- Pairs naturally with reporting Monte Carlo standard errors for the SE and interval endpoints in `summary()`, and an optional mode that keeps adding replicates until a target precision is reached (Andrews & Buchinsky, 2000, *Econometrica* 68:23–51, doi:10.1111/1468-0262.00092).

#### Transform estimates after the fact

A function, along the lines of *clarify*'s `transform()`, that computes derived quantities (differences, ratios, log odds ratios) from `t0` and `t` without refitting and returns an `fwb` object, so every interval type, p-value, and simultaneous band applies. BCa still works because the weights are recoverable.

#### Multiway clustering in `fwb()`

`vcovFWB()` already combines bootstraps over each subset of cluster variables (the `combn()` loop), but `fwb()` takes a single cluster vector. *WeightIt* re-implements the combination by calling `fwb()` once per subset and summing signed covariance matrices.

- Open question: the signed combination yields a covariance matrix, not a bootstrap distribution, so only `"wald"` intervals (and SEs) would be defined. Decide whether that is worth a separate return type.

#### Studentized (bootstrap-*t*) intervals

`boot` offers `"stud"`; `fwb.ci()` does not. These are usually the most accurate intervals for smooth statistics, and for models a per-replicate SE is often cheap.

- API question: `boot` relies on the position of the variance in the output of `statistic`, which is fragile. A named element or a separate `var.statistic` argument would be clearer.

#### Treat exponential-weight runs as posterior draws

With `wtype = "exp"` the output is a Bayesian bootstrap posterior. An `as_draws()` method for *posterior* (and `rvar` support, which *ggdist*, already in Suggests, can plot) would give users familiar posterior summaries and plots. Low effort.

#### Custom and parameterized weight types

Let `wtype` be a function returning mean-1 weights, or add a Dirichlet concentration parameter (Gamma($a$) weights). Users and methodologists could try new schemes without forking.

- Constraints: draws must come only from R's RNG to keep the reproducibility contract and `fwb.array()`; `drop0` handling and the exhaustive multinomial path are keyed off the built-in `wtype` names.

#### Dependent data

A dependent wild bootstrap (Shao, 2010, *JASA* 105:218–235, doi:10.1198/jasa.2009.tm08744) draws weights correlated through a kernel over time. Weighting handles this naturally where block resampling does not. A research-sized item.

#### Balanced FWB (analog of `boot::boot(sim = "balanced")`)

Not ready to implement; revisit once it is better understood.

**Idea.** Rescale the $R \times n$ weight matrix so every row sums to $n$ and every column sums to $R$, so each unit gets the same total weight across replicates. For positive weights this is RAS/Sinkhorn scaling (alternate row and column rescaling); it converges in 4–6 iterations. For `"multinom"`, use boot's permutation algorithm instead (`boot:::balanced.array`), which would make the results match `boot(sim = "balanced")`.

**What a first look found (2026-11-19).** Simulation in `dev/balanced-fwb-sim.R` (lognormal data, $R = 999$, $n = 50$ and $200$; mean, SD, and median). Gains are the Monte Carlo variance ratio, standard over balanced:

- Bias estimate: exact for linear statistics, 28–73× for the SD, about 8× for the median.
- SE and 2.5%/97.5% percentiles: 1.0–1.5×.
- $\hat{P}(t^* < t_0)$, the bias-correction term of `"bc"`: 2–3×. The `"bc"` endpoints themselves gain only 1.0–1.3×, so raising `R` by 10–30% does as well.
- No detectable shift in the mean of the SE, percentile, or `"bc"` estimates from the RAS rescaling.
- Efron's (1990) recentering ($\bar{t}^* - t(\bar{w}^*)$) matched balancing for smooth statistics but gave a badly wrong bias estimate for the median.

**Open questions.**

- Is there any theory for balanced Dirichlet/weighted bootstraps? None found. RAS-balanced rows are no longer exact Dirichlet draws, and replicates are dependent.
- What does Hall (1990, *PTRF* 85:239–260) show about quantile and distribution-function estimation? Full text not yet read.
- Effect on BCa acceleration, and on intervals for nonsmooth statistics beyond the median.
- Is there a construction that balances columns while keeping each row's marginal distribution exact?

**Constraints on any implementation.**

- Needs the whole weight matrix, so only `simple = FALSE`; memory is $R \times n$ plus copies during scaling.
- Fits `"exp"`, `"beta"`, and `"power"`; not `"poisson"` (no fixed row total) or `"mammen"` (scaling destroys the two-point distribution).
- Balance within strata and at the cluster level, before expanding to units.
- `fwb.array()` can rebuild the weights from the stored seed, since the scaling is deterministic.
- Balance is lost when `NA` replicates are dropped or replicates are added later.
- Write RAS by hand (about 5 lines). *RASbound* 0.0.1 gives the same result but is about 5× slower and is built for bounded input–output tables.

**Sources.** Davison, Hinkley & Schechtman (1986), doi:10.1093/biomet/73.3.555; Gleason (1988), doi:10.1080/00031305.1988.10475581; Graham, Hinkley, John & Shi (1990), doi:10.1111/j.2517-6161.1990.tb01781.x; Hall (1990), doi:10.1007/BF01277983; Efron (1990), doi:10.1080/01621459.1990.10475309; Sinkhorn (1964), doi:10.1214/aoms/1177703591.

### For package authors

#### `fwb_control()` for argument pass-through

Chosen 2026-11-24; design below, not yet implemented. Add a `control` argument to `fwb()` (and `vcovFWB()`) that takes the output of `fwb_control()`. `...` stays reserved for `statistic`.

**What goes wrong now (confirmed 2026-11-24).**

- **Partial matching.** `...` comes last in `fwb()`, so a name meant for `statistic` that is a prefix of an `fwb()` argument is claimed by `fwb()`. A `statistic` with an argument `wt` fails with "`wtype` should be one of…"; `str`, `clu`, `ver`, `sim`, and `dr` do the same. `check_statistic()` checks exact names only.
- **Typos vanish.** `fwb(mtcars, g, wtpye = "multinom")` with `g <- function(data, w, ...)` runs with `wtype = "exp"` and no message. *marginaleffects* takes this path: `inferences(method = "fwb", ...)` forwards `...` into `fwb()`, and its `bootfun` has `...`.
- **Each caller handles pass-through differently.** *WeightIt* filters `fwb.args` with `rlang::fn_fmls_names(fwb::fwb)` and silently drops the rest (`glm_weightit_helpers.R`). *adrftools* combines a list with `c()`, overrides `wtype`, `cluster`, and `cl`, and calls `do.call()` (`adrf.R`). *marginaleffects* passes `...` straight through (`inferences_fwb.R`). None can tell its user that a name is not an `fwb()` argument.

**What it buys.**

- Unknown or misspelled settings raise an error in `fwb_control()`, at the user's call site. A package can take `fwb.args = fwb_control(...)` from its users and stop filtering.
- `fwb()`'s formals stop growing. New settings (e.g., `on.error`) go only in `fwb_control()`, so they never become names `statistic` cannot use or new partial-match traps, and *WeightIt*'s filter does not start passing them through unreviewed.

**What it does not fix.** The existing arguments stay in `fwb()` for backward compatibility, so `R`, `wtype`, `verbose`, and the rest still claim their names, prefixes included. Only settings added after this are protected. Freeing the old names would mean deprecating the direct arguments, which is not planned given how common `fwb(data, stat, R = 999)` is.

**Design decisions.**

1. **Record only what was supplied.** `fwb_control()` stores the arguments given to it and leaves the rest unset; `fwb()` resolves defaults. Filling them in at creation would read `getOption("fwb_wtype")` at the wrong time, could not resolve `verbose = NULL` (which depends on `cl`), and would make two controls impossible to merge.
2. **Precedence.** Explicit `fwb()` argument, then `control`, then the default. A setting supplied both directly and in `control` with different values is an error (or at least a warning), not a silent choice.
3. **Contents.** Run settings only: `wtype`, `simple`, `drop0`, `verbose`, `cl`, and later `on.error`. `cluster` and `strata` stay out: they are evaluated in `data` and every caller sets them from its own inputs. Undecided whether `R` belongs; *WeightIt*, *adrftools*, and *marginaleffects* each expose their own `R`.
4. **Overridable by callers.** *adrftools* forces `wtype = "multinom"` and `cl = "future"`. The object is a plain classed list readable with `$`, and modifying one is supported, e.g., `fwb_control(.control = ctrl, wtype = "multinom")`, or documented use of `utils::modifyList()`.
5. **Same object in `vcovFWB()`**, which shares `R`, `wtype`, `drop0`, `verbose`, and `cl`.
6. **Not `glm()`'s convention**, where `...` forms the default `control`. In `fwb()`, `...` belongs to `statistic`.

**Independent of `control`.** Extend `check_statistic()` to flag argument names that are a prefix of an `fwb()` argument (`wt`, `str`, ...), so the partial-match trap is caught even for callers that never use `control`. Note it can only check functions without `...`.

**Open questions.**

- Error or warning on conflicting values (decision 2)?
- Is `R` in `fwb_control()`?
- Check with *WeightIt*, *adrftools*, and *marginaleffects* that taking an `fwb_control()` object from their users fits their interfaces, and what minimum *fwb* version each would need.

#### Export the weight generator

A function like `fwb_weights(n, R, wtype, strata, cluster)` that returns the weight matrix (or a function of the replicate index) under the same reproducibility contract as `fwb()`. Right now the only way to get *fwb* weights is to route everything through `fwb()` with a closure, or recover them afterward with `fwb.array()`.

- Lets a package run its own loop: refit several models on the same weights, or share weights across separate calls so their estimates have a joint distribution and can be combined.
- Without `n`/`R`, a per-replicate generator would also allow chunked or distributed runs that reassemble exactly.

#### Build an `fwb` object from draws computed elsewhere

A validated constructor (e.g., `as_fwb(t0, t, ...)`) so a package that runs its own loop still gets `summary()`, `confint()`, `plot()`, p-values, and simultaneous bands.

- Decide what BCa needs (the weights, or the seeds plus `n` and `wtype`). Without them, BCa is unavailable and the object should say so.

#### Extension point for `vcovFWB()` refitting

`make.bootfit()` dispatches on class by hand: fast paths for `lm` and `glm`, `update()` for everything else. An S3 generic (e.g., `fwb_refit()`) with those as methods would let packages register fast refits for their own model classes (e.g., *WeightIt*'s `glm_weightit`) instead of falling back to `update()`.

#### A stable programmatic interface

- **Argument pass-through.** See `fwb_control()` above.
- **Classed conditions.** Callers currently match message text to suppress specific warnings (*WeightIt*'s `with_delayed_warnings()`; *fwb*'s own `safe.glm.fit()`). Classed warnings and errors (e.g., for `NA` estimates) would let them catch by class. Check whether `arg::err()`/`arg::wrn()` pass a `class` through `...`.
- **`tidy()` directly on `fwb` objects.** *marginaleffects* calls `tidy(summary(B, ...))`. A `tidy.fwb()` with a documented column set, and maybe `glance()`, would make that contract explicit.

#### Lighter objects

`fwb` objects store `data` and the `statistic` closure, which captures its enclosing environment. *marginaleffects* keeps the whole object in `mfx@inferences`. Inside the package, `data` seems to be used only for `nrow()` (`fwb.array()`, `compute.ci.R`, `fwb.ci()`), so an option to store only `n` may be possible.

- Check: code outside *fwb* that treats the object as a `boot` object may expect `data`.

#### Developer vignette

Document what a package can rely on: the reproducibility contract, which object components are stable, how to pass arguments through, and how parallelism interacts with *futurize* and *progressify*. Low effort, and it would cover several of the items above until they are built.
