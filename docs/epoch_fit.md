# Piecewise population sizes: independent ECME module

## Experimental fast mode

Add `--fast` to `argly-epoch-fit` to opt in. The default exact ECME
implementation and the ratio CLI are unchanged. For example, from the project root:

```sh
build/argly-epoch-fit --fast \
  --input test_data/split_constant__m5_ori_seed1_A_only.trees \
  --sample-population "$(python3 -c 'print(",".join(["0"]*200))')" \
  --params 1400,3200,4000,0.1,0.5,0.5,10000,12000,10000 \
  --tree-num 12 --time-bounds 800,2300 --prob-bounds 0.001,0.5 \
  --threads 4 --restarts 4 --maxeval 80 --iterations 60 --output fast.tsv
```

This example chooses split times for a computational comparison. They are
not the generating parameters of this dataset. Choose times for your own
demography. The output columns and units are unchanged. The log reports how
many trees use compact storage. The cached scenario count includes a single
all-base record per compact tree.

- Requires admixed samples only. Supports constant N or separate fixed step
  grids, raw-count or manual boundaries, shared grids, fixed population
  sizes, `--truncate-below-time-bound`, `--evaluate-only` and batch inputs.
- Linear rates, movable cuts, expected-balance pilot grids and kernel output
  are unsupported. The C++ derivative and event-mass APIs require exact mode.
- Fewer than nine lineages at split use the regular exact cache. Larger trees
  keep the lineage of origin of each coalescence, interval totals and the
  all-base tail. No colouring table is built for these trees. The cache
  limit covers resident cache arrays. Scratch matrices require additional
  O(m²) space per worker for m split lineages.
- Each query builds a quadratic log density from the structured intervals.
  It integrates two principal directions by Gauss-Hermite quadrature
  (19 by 9 or 39 by 17 nodes) and retains products of up to two residual
  edge factors. The diagonal is absorbed exactly into the linear terms.
  The E-step integrates first and second posterior bit moments with those
  same corrections. It accumulates expected counts and unordered pair
  exposure separately for each population and epoch. Events at migration
  are assigned to the all-base tail, and epochs retain the (left,right] rule.
  At p=0 or 1 only the corresponding deterministic colouring contributes.
- A large leading eigenvalue (>8) on a compact tree with at most 16 lines,
  or an unstable quadrature mass on such a tree, triggers a bounded exact
  sum for that query. Invalid probabilities or an unstable integral beyond
  the fallback limit can stop the run. There is no certified error tolerance.
  Strong interactions (especially small sizes) can degrade accuracy.
  The convergence criterion is applied to the approximate likelihood.

Compare against exact mode on a tractable subset. Evaluate both modes at the
same T, p and epoch sizes to isolate approximation error from optimizer
variation. For this check preserve the ancestral N in `--params` and pass
the fitted sizes through `--base-sizes` and `--ghost-sizes`. Inspect the
expected coalescence counts and size bounds in the profile, especially for
the ghost population. A converged run can still have weak information on N.

## Estimating the population split

Use `--fast --split-bounds LO,HI` to fit the divergence time jointly with
migration time, admixture proportion and the selected population sizes.
Without `--split-bounds`, split1 remains fixed. For example:

```sh
build/argly-epoch-fit --fast --split-bounds 3000,5000 \
  --input test_data/split_constant__m5_ori_seed1_A_only.trees \
  --sample-population "$(python3 -c 'print(",".join(["0"]*200))')" \
  --params 1400,300,4000,0.1,0.5,0.5,10000,12000,10000 \
  --time-bounds 800,2300 --prob-bounds 0.001,0.5 \
  --tree-num 12 --threads 4 --restarts 2 --maxeval 50 --iterations 100 \
  --output joint.tsv
```

These example bounds exercise the code on a small subset. Use plausible
bounds for the population history being studied. All times are generations
before the present. The third entry of `--params` now supplies the initial
split, which must be in [LO,HI] with LO positive. The initial admixture
time must be strictly younger. The seventh entry is the fixed ancestral
diploid size and the default starting base size. Supply `--base-sizes` to
choose a different initial base profile.

- Grids are built once to HI. Explicit boundaries must end at HI, even
  when starting below HI. Raw diagnostics and quantiles use this full range.
  At each trial split S, the ancestor applies on (S,infinity). The base
  statistics stop at S and the ghost statistics cover only (T_adm,S].
  An event exactly at S is structured. An event at T_adm is all-base.
  The epoch table retains the original grid. Wholly older epochs have
  status `above_split`, zero statistics and an unused size. Partially
  covered epochs only accumulate over their active part.
- The upper migration bound must be below HI. The two search ranges can
  overlap. For each S the optimizer restricts T_adm to the feasible part
  of its interval below S. Omitted migration bounds allow 0 <= T_adm < S.
  Fix T_adm and p with equal lower and upper bounds, and use
  `--fixed-base --fixed-ghost` to fit S alone.
- The iteration TSV adds `T_split` after `improvement`. With
  `--evaluate-only` this is the supplied starting split. To recheck with
  the ordinary fixed-split evaluator, use the fitted split in `--params`,
  preserve ancestral N and clip the grids and fitted size arrays at S.
- The cache stores the branching order from HI. Each descending event
  gives one child a new index. A candidate S determines the active index
  range and the owner of every later event toward the present. This
  avoids rebuilding trees or storing a colouring table for every split.
  Below nine active lineages the conditional sum is exact. Otherwise
  the usual fast approximation and its fallback rules apply.
- NLopt searches the free coordinates jointly. After the restart budget,
  the routine checks the feasible split extremes and both sides of nearby
  event or epoch boundaries, then refines a free p at the winning times
  with a golden-section search and endpoint checks. These additional
  evaluations are outside `--maxeval`. This is a local refinement, not
  exhaustive search over every event. Compare starts, boundary hits and
  alternative solutions before interpreting a converged result.

`argly-epoch-fit` is a separate executable and C++ module. Its likelihood
cache and ECME loop are separate from the original tree cache and fit modes.
It reuses `Scenario_Computer`'s tree-classification helpers and NLopt. The
`argly --mode ratio` implementation also accepts the fitted N profiles through
its own CLI arguments.

## Build and run

```sh
make build/argly-epoch-fit
make test-epoch
```

Meson builds the executable too; `meson test -C builddir` runs the new tests.

```sh
./build/argly-epoch-fit --input full.arg \
  --sample-population 0,0,0,1 \
  --params 500,1000,2000,0.2,0.5,0.5,10000,12000,9000 \
  --base-epochs 3 --ghost-epochs 5 --tree-num 1000 \
  --time-bounds 100,900 --prob-bounds 0.001,0.999 \
  --N-bounds 100,1000000 --iterations 30 --restarts 20 --maxeval 100 \
  --output epoch-fit.tsv
```

The input population labels and parameters must correspond to the actual file.
For the repository's prepared 1000-tree benchmark, the tested command is:

```zsh
./build/argly-epoch-fit \
  --input benchmarks/results/cache_1000/selected_1000.trees \
  --sample-population "$(printf '2,%.0s' {1..199})2" \
  --params 1724.1379310344828,2093.103448275862,19275.862068965518,0.05,0.5,0.5,10000,10000,10000 \
  --admixed-index 2 --outgroup-index 0 \
  --epochs 5 --time-bounds 800,2000 --prob-bounds 0.001,0.2 \
  --N-bounds 1000,100000 --iterations 30 --maxeval 60 \
  --output /private/tmp/epoch-fit.tsv
```

For several tree sequences with the same model parameters and sample-node
population map, use a numbered prefix:

```sh
./build/argly-epoch-fit --path data --prefix chromosome_ --sim-count 50 \
  --sample-population 0,0,0,1 \
  --params 500,1000,2000,0.2,0.5,0.5,10000,12000,9000 \
  --tree-num 10000 --base-epochs 3 --ghost-epochs 5 \
  --output pooled-fit.tsv
```

This reads `data/chromosome_0.trees` through `data/chromosome_49.trees`.
`--path` is optional: `--prefix data/chromosome_ --sim-count 50` names the same
files. The `.trees` suffix is the default; `--suffix` changes it if the files use
another name. The suffix does not determine the file format: each input must
still be a tskit tree sequence. `--input` and the numbered batch options are
mutually exclusive. All files use the same `--sample-population` list indexed
by sample node ID and must agree on whether outgroup samples are present.
Only one input tree sequence is loaded at a time while building the combined
cache. The fit then treats the selected trees as one ensemble and reports a
single likelihood, parameter set and epoch profile.

In batch mode, `--tree-num K` is the total tree budget. It selects
`floor(K / file_count)` distinct, evenly spaced **tree indices** per file and
one extra index in each of the first `K % file_count` files. For 50 files and
`--tree-num 10000`, this is 200 trees per file, provided every file contains
at least 200 trees. A shorter file contributes all its trees, so the actual
total can then be below K. `K` must be at least the number of files. Without
`--tree-num`, all local trees of every file are used. The cache memory limit
applies to the combined
cache. Raw diagnostics and default count-balanced epoch boundaries still scan
all local trees of all files; expected-balanced boundaries use the combined
selected-tree ensemble.

`--params` uses the existing nine-value order. Without grid options, the model
estimates one constant Nbase and one constant Nghost on `[0,split1]`. Use
`--base-epochs K` and `--ghost-epochs L` independently to estimate K and L
piecewise-constant sizes. An omitted population count remains one. Both
populations are fitted by default; `--fixed-base` or `--fixed-ghost` keeps the
corresponding supplied profile fixed. The old `--fit-base` flag remains accepted
for compatibility but is no longer needed. `--base-sizes` and `--ghost-sizes`
supply starting values, youngest epoch first, with one value per population
epoch; omitted values start at the corresponding N in `--params`. All starting
sizes must lie within `--N-bounds`. Above split1, the ancestral contribution
still uses fixed Nbase from `--params`; below migration time all lineages use
the base profile. Split times are fixed.

`--linear-rates` instead fits a separate linear coalescence rate
`lambda(t)=1/(2N(t))` within each base and ghost epoch. `--base-sizes` and
`--ghost-sizes` give the starting N at the left edge; the optional
`--base-right-sizes` and `--ghost-right-sizes` give starting N at the right
edge. If omitted, right-edge sizes equal left-edge sizes. Both endpoints are
bounded by `--N-bounds`; adjacent epochs may have different endpoint rates.
The iteration TSV and `.epochs.tsv` contain both endpoint sizes. At an
interior time, interpolate the **rate** between endpoints and invert it to
obtain N. The model above `split1` remains the fixed ancestral Nbase.
`argly --mode ratio` currently accepts only piecewise-constant size profiles,
so the linear-rate fit cannot be passed to that CLI as a single N per epoch.

`--movable-cuts` fits two constant sizes and one interior cut in each original
epoch. The original base and ghost boundaries stay fixed. Optional
`--base-cuts` and `--ghost-cuts` supply one absolute starting time per epoch;
otherwise each cut starts at the midpoint. The left size comes from
`--base-sizes` or `--ghost-sizes`; the right size comes from the corresponding
`--*-right-sizes` option, defaulting to the left size. This mode is separate
from `--linear-rates`. The iteration table and `.epochs.tsv` include both sizes
and the cut time. Within an original epoch, times up to and including the cut
use `N_left`; later times use `N_right`. The main `argly --mode ratio` CLI does
not accept movable cuts directly.

`--base-movable-cuts` uses the same two-size cut model for base epochs, while
each ghost epoch has one constant size. It uses `--base-cuts` and
`--base-right-sizes`; `--ghost-cuts` and `--ghost-right-sizes` are not accepted.
The iteration table contains `Nbase_left_*`, `Nbase_right_*`, `base_cut_*`,
and `Nghost_*`. In `.epochs.tsv`, ghost rows leave `N_right` and `cut_time`
empty. This flag is separate from `--movable-cuts` and `--linear-rates`.

For a fixed E-step, each candidate cut partitions expected coalescence counts
and pair exposure. The two bounded size estimates follow `N=E/(2C)` on each
side. The profiled objective is convex in cumulative exposure between event
times, so the M-step checks event times and their immediately younger sides
instead of running a continuous optimizer. A cut can therefore sit extremely
close to one event; with few events a side often hits an `--N-bounds` limit.
The E-step stores temporal event masses and pair-exposure spans, which adds
temporary memory and sorting work. Prefix rebuilding still traverses the
existing cached steps; if a cut falls inside one step, its exposure integral
is split analytically at the cut. Tree topology and colouring scenarios are
not rebuilt when cuts move.

On each cached interval, the number of lineage pairs is constant. The rate
integral is exact: interval length times the mean of the endpoint rates.
Prefix recomputation therefore has the same asymptotic work as the constant
model. The E-step retains posterior event times and two basis-weighted exposure
components per epoch; the M-step maximizes the resulting concave objective by
bounded coordinate updates. Its extra work and memory depend on the number of
events in the selected trees. Linear rates should be compared with the
constant model using the same trees and grids; it has twice as many fitted
size parameters per epoch.

A typical run with adaptive cuts, a reproducible migration search, and a
post-fit smooth curve looks like this (replace the input labels and parameters
with values appropriate for your tree sequence):

```sh
./build/argly-epoch-fit --input data.trees \
  --sample-population 0,0,0,1 \
  --params 500,1000,2000,0.2,0.5,0.5,10000,12000,9000 \
  --base-epochs 3 --ghost-epochs 2 \
  --restarts 20 --restart-seed 5489 --threads 4 \
  --output fit.tsv --kernel-output fit.kernel.tsv
```

This writes `fit.tsv` (iterations), `fit.tsv.epochs.tsv` (fitted stepwise sizes
and information status), and `fit.kernel.tsv` (a descriptive smoothed curve).
For manually chosen cuts, replace the epoch counts with, for example,
`--base-boundaries 0,500,1200,2000 --ghost-boundaries 0,800,2000`.
Use `--threads 1` to compare with the serial tree loops; it does not change
the fitted model or the number of migration-search restarts.

With separate grids, adaptive boundaries are the default whenever a population
has more than one epoch and no explicit boundaries. The default
`--epoch-balance count` counts each coalescence at time `0 < t <= split1`
once in **every local tree in the input**, including outgroup-only events. This
scan runs before the ECME cache is built, even when `--tree-num` later limits
the trees used for likelihood fitting. These
same raw event counts supply quantiles for both grids; different requested
epoch counts can therefore give different cuts. The raw counts do not require
knowing which latent migration colouring occurred. This choice aims for an equal
number of observed coalescences per epoch, independently of the initial `T`,
`p` and `N`. It does not guarantee equal *population-specific expected* counts.

`--epoch-balance expected` retains the alternative posterior-weighted method.
It chooses each population's cuts from its expected coalescence counts under
the initial `T,p` and constant Nbase/Nghost in `--params`. Supplied starting
`--base-sizes` and `--ghost-sizes` apply after the boundaries are chosen.
For either adaptive method, cuts fall strictly between distinct event times.
Tied events cannot be split, so counts can only be approximately equal. More
epochs than distinct informative event times is an error. Boundaries remain
fixed through ECME; the expected counts can change as parameters change.

`--base-boundaries 0,t1,...,split1` and
`--ghost-boundaries 0,u1,...,split1` set the two grids manually. Their lengths
determine the corresponding epoch counts unless `--base-epochs` or
`--ghost-epochs` is also given, in which case the count must match. Values must
be finite and strictly increasing. A manual grid can be combined with an
adaptive grid for the other population. An internal boundary may coincide with
a coalescence or `split2`; a coalescence on that boundary belongs to the
younger interval `(left,right]`, not the older one.

`--epochs K` preserves the shared-grid mode: both populations get K equal-duration
epochs from 0 to split1, as before. `--epoch-boundaries t0,...,tK` replaces those
with K+1 explicit shared boundaries; it requires `--epochs` and cannot be
combined with separate epoch counts or boundaries. `--epoch-balance` applies
only to separate grids. Shared explicit boundaries obey the same endpoint and
ordering rules.

If the input tree sequence has no samples labelled with `--outgroup-index`,
`split2` in `--params` is a placeholder: it is excluded from the epoch cache
and does not bound migration time. The allowed range is then `0 <= T_adm < split1`,
including when `--time-bounds` is omitted. With outgroup samples, the usual
`0 <= T_adm < split2` condition remains.

With `--input`, `--tree-num K` selects trees containing the midpoints of K
equal genomic windows, with repeated trees counted once. If K is at least the
number of trees, all trees are used. With numbered files, K is divided among
files and selects tree indices as described above. Omitting this option selects
all trees from every input.
Scores are unweighted sums of local tree log likelihoods, as in the existing
fit modes.

`--evaluate-only` evaluates a supplied curve without fitting. `--time-bounds` and
`--prob-bounds` can fix a variable by specifying equal endpoints. Starts must lie
inside the bounds. Probability bounds default to `[1e-6,1-1e-6]` to avoid starting
with exactly zero posterior mass for a class of colourings. Explicit 0/1 endpoints
are supported, but EM can get stuck with zero posterior weights there.

## Truncate the tree below the migration search range

Pass `--time-bounds LO,HI --truncate-below-time-bound` to omit the likelihood
and sufficient statistics at times `t <= LO`. `LO` must be positive. For
example, `--time-bounds 500,2000 --truncate-below-time-bound` retains the
genealogy above 500 generations. Coalescences exactly at 500 are omitted, in
accord with the epoch convention `(left,right]` for the retained interval.
The topology below the cutoff is still read once to determine which lineages
are present at the cutoff; the epoch cache stores no time rows below it.

Without this flag, the cache already stores scenario prefixes only around the
allowed migration times, but it still stores scenario step counts down to
time zero, recomputes the scenario-zero likelihood tail on every size update,
and includes that tail in the base-population `E,C` used to estimate N. The
flag removes these contributions. Base epochs wholly below `LO` have zero
`E,C`, keep their initial size, and are reported as `no_information`; an epoch
crossing `LO` is estimated from its retained part only. Raw epoch diagnostics
also exclude times at or below `LO`. Automatic count-balanced boundaries use
only coalescences above `LO`; expected-balanced boundaries are currently
unavailable with this flag.

For a fixed size profile, the discarded tail is constant in `T_adm,p`, so in
the ordinary summed-tree objective it does not change their maximizer. When
`Nbase(t)` is estimated, the result is a different objective: sizes below
`LO` are no longer fitted. Absolute likelihood values from truncated and full runs should not be compared.

## Two cache levels

1. Each selected tree has a common descending array of boundaries: internal node
   times, split times and the union of both population grids. Each interval
   records the base and ghost epoch indices independently. Total lineages and
   coalescences are stored once per boundary; each colouring stores only its
   ghost counts. Base counts are recovered by subtraction. The ghost counts
   use one, two or four bytes each according to the number of samples, so the
   common case of at most 255 samples uses two bytes per colouring and boundary.
   Durations and epoch indices are shared across colourings.
2. Each colouring stores accumulated log likelihood only at the boundaries
   reachable by `--time-bounds`, plus the adjacent boundary needed for partial
   intervals. Above this range, the contributions are accumulated into the
   first stored prefix; below it, only the scenario-zero tail is accumulated.
   Prefixes are rebuilt when either N curve changes. Moving migration time
   within the specified bounds uses the neighbouring cached values and the
   partial interval; it does not rebuild the cache.

Intervals at a vertex/epoch boundary use the younger epoch's N for a coalescence
exactly on that boundary: event epochs have convention `(left_time,right_time]`.
A coalescence exactly at migration time belongs to the common all-base tail,
matching the existing cache. Sample times must be zero and trees must be binary
with a single root. Outgroup lineage handling and omission of its separate
likelihood match the current model.

The cache is in memory for the duration of this process. In separate-grid mode
with `--epoch-balance expected`, a one-epoch pilot cache is built to compute
expected coalescence-time masses, then released before building the final cache.
The default raw-count scan does not build a pilot cache. Fully manual grids
skip both boundary-selection passes; the initial window diagnostic still scans
the input trees once.
The number of interval records grows with the **sum** of distinct boundaries
of the two grids, not their Cartesian product. No persistent cache
format or changes to the existing on-disk cache were introduced. Building scans
the ARG and reports progress; `--cache-limit-mb` (default 1024 MiB, 0 disables it)
checks cache array storage before allocation. It does not cap the input tree
sequence, temporary construction arrays, allocator overhead or total RSS.

Tree-local ECME work uses up to eight CPU threads automatically (or fewer when
the machine has fewer cores). `--threads K` selects an explicit worker count;
`--threads 1` runs the tree loops serially. The automatic mode keeps small
caches serial to avoid thread startup overhead. After each N update, workers
rebuild prefixes for separate trees; E-step statistics are accumulated in
worker-local arrays and merged afterward. Candidate migration likelihoods are
computed independently per tree and summed in tree order. The tree cache is
shared rather than copied per worker. Random restarts of the migration search
still run sequentially. Memory-limit checks cover persistent cache arrays, not
temporary worker data.
Cache construction also avoids sorting an already time-ordered tree twice;
each candidate likelihood computes the population and migration log factors
once before traversing the cached scenarios. These are internal speedups with
no additional CLI options.

## Estimation

At each iteration, the E-step computes a normalized weight for each colouring
from the likelihood of the **whole tree**, with the current curve and migration
parameters. Common root and tail contributions cancel in these weights.

For each population, coalescences and pair-time exposure above migration time
are collected in the corresponding population's epochs and averaged over these weights, then summed over
trees. Base statistics also include the common tree segment below migration
time, where all lineages are base. At fixed migration parameters, the M-step sets

```
Npop[e] = expected_exposure[pop,e] / (2 * expected_coalescences[pop,e])
```

and clamps it to the supplied bounds. A positive exposure with zero expected
coalescences selects the upper bound. If both statistics are zero, the old value
is retained: that epoch contains no information about that population size at
this iteration. `--fixed-base` or `--fixed-ghost` skips the corresponding N update.

After rebuilding the second cache level, NLopt searches time and probability to
increase the **observed** full-tree likelihood with both N profiles fixed. Because this
step optimizes observed likelihood rather than the EM auxiliary function, the
algorithm is ECME. BOBYQA uses normalized coordinates; when just one migration
parameter is free, Nelder–Mead is used. Each ECME iteration runs 10 local searches
by default. `--restarts K` changes the number of searches (for example,
`--restarts 20`). Each search starts at an independent pseudorandom point sampled
uniformly within the supplied time and probability bounds; fixed coordinates
remain fixed. The sequence is reproducible with the default `--restart-seed 5489`;
change that seed to draw different starts. The current ECME point is also retained
as a candidate, without consuming one of the random searches. All searches share
the same tree and prefix caches and the same fixed N curves; the best evaluated
point is selected. A material decrease in likelihood raises an error; tiny
roundoff decreases roll back the iteration. `--maxeval` is **per restart**, so the
default search budget is up to 10 × 100 evaluations per ECME iteration.
`--iterations` limits outer iterations. Convergence uses absolute log-likelihood
improvement (`--tolerance`, default 1e-5).

This is still a local method. The restarts improve the conditional search over
time and probability at fixed N, but do not replace full ECME runs with different
starting N curves and migration parameters. There is no smoothing penalty; many short epochs
can yield weakly identified or boundary estimates. Local trees from one ARG are
correlated: the summed score follows existing behaviour and does not provide
independent-tree uncertainty estimates.

## Outputs and monitoring

`--output FILE` writes an iteration TSV with full log likelihood, time,
probability, improvement and all estimated N values. Without it the TSV goes to stdout.
`--kernel-output FILE` additionally writes a posterior-weighted Gaussian
estimate of `Nbase(t)` and `Nghost(t)` **once, after fitting**. It does not feed
the smoothed curve back into ECME. `--kernel-bandwidth H` sets the Gaussian
bandwidth in generations (default `split1/50`); `--kernel-points K` sets the
number of evenly spaced output times from 0 through `split1` (default 201).
The default bandwidth is only a plotting convenience; the shape of the curve
depends on this choice, so report the chosen value when using the estimate.
The final migration time is also inserted as an output point if absent.
The long-format TSV columns are `population,time,N_kernel,kernel_C,kernel_E,bandwidth,status`.
`kernel_C` is the posterior-weighted sum of coalescences multiplied by
`exp(-(event_time-time)^2/(2H^2))`; `kernel_E` applies that same kernel to
pair-time exposure, integrating it over each interval with constant lineage
counts. Their ratio gives `N_kernel = kernel_E/(2*kernel_C)`. The kernel is
unnormalized because its common factor cancels. `status` is `ok`, `low_events`
when `kernel_C<1`, `no_events`, `no_exposure`, or `below_migration`. The last
three statuses have `N_kernel=NA`; ghost points at or below the fitted
migration time are always `below_migration`. Near the time-domain edges the
kernel uses only available exposure and events, so the effective neighbourhood
is asymmetric. The output is a conditional descriptive estimate under the
fitted stepwise model, not a new ECME optimum. `--evaluate-only` also supports
this output using the supplied parameters.
At startup, stderr lists every input tree-sequence path in processing order.
It then reports cache progress and two memory checkpoints: `Cache built` after
all selected trees have been cached, and `Cache ready` after the first full
prefix calculation. Both show cache array size, current process RSS, and peak
RSS in MiB. It also reports each migration search, outer iterations, final
convergence status and elapsed time. Before the
first ECME iteration it also prints one diagnostic row per population and epoch:
`raw_C`, `raw_mean_K`, `raw_lineage_time`, `raw_pair_time`, `expected_C`, initial
size `N0`, and the idealized variance and standard deviation of its size
estimate. The `raw_*` fields are calculated once from the uncoloured local
trees across **all input trees**, including outgroup events, before ECME starts.
They are repeated for each population's time grid but are not population
specific. For a window of width `w`, `raw_lineage_time` is the sum of
`∫K(t)dt` over the trees, `raw_mean_K = raw_lineage_time/(tree_count × w)`,
and `raw_pair_time` is the sum of `∫K(t)(K(t)−1)/2 dt`. Thus the latter is
the raw pair-time exposure, not an expected population-specific exposure.
These fields characterize the supplied windows and are never recomputed on
ECME iterations. `raw_C` counts all coalescences in each time window.
`expected_C` is
the E-step expectation for that population across the selected fitting trees
at the initial `T,p,N` values. The report gives the mean raw and expected count
per epoch, plus the minimum and maximum raw counts. Events on a window's upper
boundary are included in that window.

The displayed proxy uses `ideal_var_N = N0^2 / expected_C` and
`ideal_sd_N = N0 / sqrt(expected_C)`; it prints infinity when `expected_C=0`.
For independent, fully assigned coalescent waiting times with a fixed number
of events, this follows from the variance of the sum of exponential waiting
times in `Nhat=E/(2C)`. Here the colouring is latent, epochs may censor waiting
times, and local trees of an ARG are dependent. Thus the reported variance is
an optimistic diagnostic, **not** an uncertainty estimate or confidence
interval for the ECME result.

With `--output FILE`, the final epoch table defaults to `FILE.epochs.tsv`.
`--profile-output PATH` overrides this or enables a profile without iteration
output. Shared-grid mode retains the original wide rows with both populations.
Separate-grid mode uses one row per population and epoch with columns
`population,epoch,left_time,right_time,N,expected_coalescences,exposure,status`.
To classify a sample with the fitted sizes, pass each population's
`left_time`/`right_time` boundaries and `N` values to `argly --mode ratio` as
`--base-boundaries`/`--base-sizes` and `--ghost-boundaries`/`--ghost-sizes`.
Keep the other model parameters consistent with the fit.
Statuses include:

- `below_migration`: this entire epoch is below the final migration time;
- `no_information`: both sufficient statistics for that population and epoch are zero;
- `fixed`: the population profile was held fixed;
- `upper_bound` / `lower_bound`: fitted N equals the corresponding fit bound;
- `active`: the epoch has information and its size is inside the bounds.

The first two statuses must not be interpreted as estimated historical sizes.
Expected counts may be fractional because they average over latent colourings.

## Verification

`epoch_test` compares constant curves to the existing cache at probabilities 0,
1 and interior values, several N values and migration times including exact node
and epoch boundaries. Variable curves are checked against an independent
two-tip closed form and numerical score derivatives. Distinct base/ghost grids
are checked against the legacy constant-size likelihood, their expected event
masses against E-step counts, and their score derivatives numerically. Tests also
check balanced boundaries, N-updates, full ECME monotonicity and the memory limit.

`Ensemble::derivatives()` and `derivatives_by_tree()` compute analytic
derivatives of the observed log likelihood with respect to migration time and
probability from the existing scenario and prefix cache. They require
`0<p<1` and a migration time strictly inside a cache interval; the time
derivative is not returned at an event or epoch boundary. The optimizer does
not use these APIs. Synthetic tests compare them with central differences,
Local plotting scripts under `docs/figures` show individual test trees and all
1000 trees of the benchmark input; that generated figure directory is ignored
by Git and is not part of this commit.
