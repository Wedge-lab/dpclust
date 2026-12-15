# DPClust branch `zero-copy-speedup`: speed-ups on top of `zero-copy`

Maintainer: Marian Love (Wedge lab) · Started: 14 December 2026

## Purpose and credit

This branch makes multi-sample DPClust much faster while keeping David Wedge's code and calculations.

**Most of the speed-ups are the work of Matthew Peterkort**, taken from his optimised version of DPClust and brought
into David's code one piece at a time. Each piece is a separate commit, tested against the `zero-copy` branch
before the next one was added. Where his version calculated something differently from David's code, the
calculation was brought back in line with David's, and this is recorded below. Changes that are ours are marked ML.

Principles:
- keep David's code, style and results; change as little as needed
- one purpose per commit; no reformatting or renaming
- every change tested: exact identity where the calculation is the same, agreement where random numbers differ

## Structure

| Point | Contents |
|---|---|
| branch `zero-copy` | official DPClust + R >= 4.2 compatibility + DCW zero-copy handling (see ZERO_COPY_CHANGES.md) |
| branch `zero-copy-speedup` | `zero-copy` + the commits below |

## Changes

| # | Commit | Change | Origin | Test | Effect on results |
|---|---|---|---|---|---|
| 1 | ad1448e | **Gibbs sampler in C++** (`src/dpclust_rcpp.cpp`, `subclone_dirichlet_gibbs_cpp`). `subclone.dirichlet.gibbs` keeps David's name, arguments and output (`S.i`, `V.h`, `pi.h`, `alpha`, `y1`, `N1`) and calls the C++. Build set-up: Rcpp, OpenMP (`src/Makevars`). | M. Peterkort; DCW zero-copy handling added to the C++ (ML): start range with zero-copy entries set to 0, position 1e-6 for clusters with no expected reads | runs on test data and P2 A/B/D | random numbers drawn differently from David's R sampler, so chains differ (see Reproducibility); `mutBurdens` no longer returned (unused); `S.i` stored as integers |
| 2 | 061f19e | Prints the number of OpenMP threads used by the sampler | ML | 1, 2 and 4 threads reported correctly | none |
| 3 | 7367759 | Optional `plot_pairwise_density` (default TRUE) in `DirichletProcessClustering`: FALSE skips the pairwise 2-D densities, their plots and the `_densityoutput.RData` files (each a full copy of `GS.data`) | ML | default unchanged | none (figures only) |
| 4 | a1a2c1a | `GS.data` saved with parallel compression (`.parallel_save`, `R/ParallelSave.R`): pigz/bgzip, falling back to the standard `save` | M. Peterkort | saved and reloaded with `load()`: identical | none |
| 5 | e573771 | **Assignment in the multi-sample summary in C++** (`assign_mutations_nd_cpp`) replaces the R loop in `multiDimensionalClustering` | M. Peterkort; **ties split equally between optima, as in David's loop** (ML; his version gave a tied vote to the first optimum) | summary-only rerun on the same sampler output: **identical** cluster table, assignments and probabilities | none |
| 6 | ffd973a | Matthew Peterkort credited: contributor in `DESCRIPTION`, header of the C++ file, R comments | ML | – | none |
| 7 | 484e0ec | Input files read with `data.table::fread` in `load.data` | M. Peterkort | the three P2 A/B/D input files: identical tables (values, types, names) | none |
| 8 | 192acae | The seven large output tables written with `data.table::fwrite` in `writeStandardFinalOutput` | M. Peterkort | real assignment table (62,930 rows, with NA and text columns): byte-identical file | none |
| 9 | 1b212e4 | `_DP_and_cluster_info` tables written with `data.table::fwrite` (single-sample, as in M. Peterkort's version; multi-sample likewise, ML) | M. Peterkort / ML | same values (at most a 1e-15 difference for numbers with long decimal expansions; see note) | none |
| 10 | d4651e0 | This change log (`SPEEDUP_CHANGES.md`) added: credits, tests and results | ML | – | none (documentation) |
| 11 | 45f8fb3 | **Medians and lower confidence intervals of the multi-sample density for all grid points at once** (`Gibbs.subclone.density.est.nd`): the order statistics are picked for every grid point with `matrixStats::rowOrderStats`, then combined exactly as `median` and `quantile` (type 7) do, instead of one grid point at a time. Adds `matrixStats` to Imports | ML | summary-only rerun on the same sampler output: all seven output files **identical** | none |

Note on `fwrite`: it writes numbers with full precision, while `write.table` rounds to 15 significant digits. Files can
therefore differ in the last digit for numbers with long decimal expansions; DPClust's assignment probabilities
(averages of votes over iterations) are written identically.

### Not taken from Matthew Peterkort's version

- reformatting and renaming throughout the package, his logging functions and command-line runner
- `data.table` rewrites of the CNA functions (`assign_cnas_to_clusters`, `get_cnas_cluster_probs`): logic changes, no test data
- `fread` in `read_gsdata_object` (passes `row.names`, which `fread` does not accept)
- random tie-breaking of the most likely cluster (`max.col`); David's `which.max` kept
- mutation-conflict penalties in the sampler (no conflict information used)
- the tie handling in `assign_mutations_nd_cpp` (see change 5)

## Reproducibility

The C++ sampler uses one Mersenne Twister random number generator per thread, each seeded from R's generator, so
`set.seed()` controls the run. **Runs are reproducible for a given seed and number of threads** (`OMP_NUM_THREADS`);
a different number of threads gives a different, equally valid chain. Record both with every run.

## Results

Test case: P2, samples A, B, D (LP2000352, LP2000353, LP2000356); 62,930 mutations; preparation with the carrier
rule and partial loss by LOH; 1,250 iterations, 250 burn-in, seed 123.

### Summary step only (same sampler output), 14 Dec 2026

| | Time | Peak memory |
|---|---|---|
| David's R assignment loop | 40 min 37 s | 8.2 GB |
| C++ assignment (change 5) | 13 min 13 s | 9.8 GB |

Cluster table, assignments and assignment probabilities identical. With Matthew Peterkort's original tie handling,
1,127 mutations (1.8%) differed in assignment probability (by up to 0.052) and 7 changed cluster.

### Whole clustering step: `zero-copy` against this branch, 14-15 Dec 2026

| | Clustering time | CPUs | Average CPU use | Peak memory |
|---|---|---|---|---|
| `zero-copy` | **11 h 8 min 28 s** | 1 | 99% | 11.1 GB |
| `zero-copy-speedup` | **13 min 43 s** | 8 | 134% | 9.3 GB |

About **49 times faster**. (The `zero-copy` run drew the pairwise density plots; the speed-up run skipped them.)

Agreement (different samplers, so different chains; clusters matched by shared mutations):

| Check | Result |
|---|---|
| Mutations | all 62,930 in both runs |
| Clusters | 10 in both |
| Adjusted Rand index | 0.952 |
| Mutations in mutually matched clusters | 97.4% |
| Positions of the 8 largest clusters | within 0.03 in every sample |

Differences were confined to a boundary between two neighbouring clusters (about 440 mutations between the trunk and
cluster 2, whose position in sample B was 0.30 against 0.20) and one very small cluster (29 against 71 mutations),
as expected between two independent chains.

### Where the remaining time went (profile of the summary step before change 11, 15 Dec 2026)

Of 801 s: multi-sample density (`Gibbs.subclone.density.est.nd`) 729 s (91%), of which about 528 s are the
1,000 per-iteration kernel density estimates (`ks::kde`, one after another) and about 190 s the median and
confidence interval at each grid point (one grid point at a time); C++ assignment 26 s.

### Summary step after change 11 (same sampler output), 15 Dec 2026

| | Summary time | Peak memory |
|---|---|---|
| after change 5 (C++ assignment) | 13 min 13 s | 9.8 GB |
| after change 10 (medians all at once) | 10 min 40 s | 8.2 GB |

All seven output files identical (confidence intervals, cluster info, assignments, optima).

## Planned

- the per-iteration density estimates in parallel (each computed exactly as now)
- stored-iteration thinning and memory planning (M. Peterkort)
- single-sample route: C++ assignment and the option to place excluded mutations back (M. Peterkort), tested on
  seven samples against `NF_fix_1`, `zero-copy` and Matthew Peterkort's original version

## Installing

```r
remotes::install_github("Wedge-lab/dpclust", ref = "zero-copy-speedup", lib = "<library folder>")
```
Needs a C++ compiler with OpenMP, and the R packages Rcpp, data.table and matrixStats. Set `OMP_NUM_THREADS` to the number of CPUs available to the job. 
