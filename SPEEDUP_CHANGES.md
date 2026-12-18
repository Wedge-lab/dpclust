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
| 1 | f4eaa29 | **Gibbs sampler in C++** (`src/dpclust_rcpp.cpp`, `subclone_dirichlet_gibbs_cpp`). `subclone.dirichlet.gibbs` keeps David's name, arguments and output (`S.i`, `V.h`, `pi.h`, `alpha`, `y1`, `N1`) and calls the C++. Build set-up: Rcpp, OpenMP (`src/Makevars`). | M. Peterkort; DCW zero-copy handling added to the C++ (ML): start range with zero-copy entries set to 0, position 1e-6 for clusters with no expected reads | runs on test data and P2 A/B/D | random numbers drawn differently from David's R sampler, so chains differ (see Reproducibility); `mutBurdens` no longer returned (unused); `S.i` stored as integers |
| 2 | 02a95a5 | Prints the number of OpenMP threads used by the sampler | ML | 1, 2 and 4 threads reported correctly | none |
| 3 | b752dad | Optional `plot_pairwise_density` (default TRUE) in `DirichletProcessClustering`: FALSE skips the pairwise 2-D densities, their plots and the `_densityoutput.RData` files (each a full copy of `GS.data`) | ML | default unchanged | none (figures only) |
| 4 | d427ccf | `GS.data` saved with parallel compression (`.parallel_save`, `R/ParallelSave.R`): pigz/bgzip, falling back to the standard `save` | M. Peterkort | saved and reloaded with `load()`: identical | none |
| 5 | b4a3b41 | **Assignment in the multi-sample summary in C++** (`assign_mutations_nd_cpp`) replaces the R loop in `multiDimensionalClustering` | M. Peterkort; **ties split equally between optima, as in David's loop** (ML; his version gave a tied vote to the first optimum) | summary-only rerun on the same sampler output: **identical** cluster table, assignments and probabilities | none |
| 6 | 9e02cd4 | Matthew Peterkort credited: contributor in `DESCRIPTION`, header of the C++ file, R comments | ML | – | none |
| 7 | 258978d | Input files read with `data.table::fread` in `load.data` | M. Peterkort | the three P2 A/B/D input files: identical tables (values, types, names) | none |
| 8 | 5b9f739 | The seven large output tables written with `data.table::fwrite` in `writeStandardFinalOutput` | M. Peterkort | real assignment table (62,930 rows, with NA and text columns): byte-identical file | none |
| 9 | 8abad9b | `_DP_and_cluster_info` tables written with `data.table::fwrite` (single-sample, as in M. Peterkort's version; multi-sample likewise, ML) | M. Peterkort / ML | same values (at most a 1e-15 difference for numbers with long decimal expansions; see note) | none |
| 10 | 0ea67cc | This change log (`SPEEDUP_CHANGES.md`) added: credits, tests and results | ML | – | none (documentation) |
| 11 | f9de361 | **Medians and lower confidence intervals of the multi-sample density for all grid points at once** (`Gibbs.subclone.density.est.nd`): the order statistics are picked for every grid point with `matrixStats::rowOrderStats`, then combined exactly as `median` and `quantile` (type 7) do, instead of one grid point at a time. Adds `matrixStats` to Imports | ML | summary-only rerun on the same sampler output: all seven output files **identical** | none |
| 12 | cbadabb | **Per-iteration density estimates in parallel** (`Gibbs.subclone.density.est.nd`): the same `kde()` call for each sampled iteration, run with `parallel::mclapply` on `OMP_NUM_THREADS` cores (1 if not set, as before), in batches of 10 per core, stored in the same order | ML | summary-only rerun on the same sampler output: all seven output files **identical**; complete run identical to the run with changes 1–10 | none |
| 13 | 0866a3a | **Assignment in the single-sample summary in C++** (`assign_mutations_1d_cpp`) replaces the R loop in `oneDimensionalClustering`. With one sample each mutation gets a single vote per iteration, so no ties arise | M. Peterkort | complete single-sample `RunDP` run (LP2000352, same seed and threads) before and after: all 10 output files **identical** | none |
| 14 | 5e36762 | **Optional `reassign_pruned_1d`** (default FALSE; `make_run_params`, passed by `RunDP` to `writeStandardFinalOutput`): for single samples, mutations whose cluster was removed as too small (`min_muts_cluster` / `min_frac_muts_cluster`) are placed in the remaining cluster they were nearest to in most sampled iterations (`get_mutation_preferences`). Only those mutations change; cluster numbers are kept; the placed mutations are listed in `<prefix>_reassignedPrunedMutations.txt` | M. Peterkort's `reassign_1d_na_mutations`, changed (ML) to fill in only the unassigned mutations (his replaced every mutation's probabilities) and to record them | single sample LP2000352: off, all 10 output files **identical** to before; on, the 2 mutations from two removed one-mutation clusters (CCF 1.74, 1.77) placed in the clonal cluster (likelihood 1), its size 20,777 → 20,779, no other line changed | none unless switched on |
| 15 | 9d61a56 | **Grid chunking for four or more samples** (`Gibbs.subclone.density.est.nd`): runs the same `kde()` call in parallel for each sampled iteration, one chunk of grid points at a time. Keeps each point's median and lower confidence limit without holding the full grid × iterations array in memory. `DPCLUST_GRID_CHUNK` defaults to 100,000 grid points; `OMP_NUM_THREADS` defaults to 1. The existing path is kept for fewer than four samples. | ML | P2, four samples: all 68,235 mutations and 15 clusters matched; adjusted Rand index 1. The pre-chunking five-sample run did not complete. | No differences in assignments or reported cluster positions in the four-sample test |
| 16 | b97c445 | **Optimum positions in the multi-sample summary** (`multiDimensionalClustering`, `R/AssignMutations.R`). Upstream bug (official master, lines 457–458): grid cell *p* (counting from 1) is at `range + (p − 1) × step`, but the optima were written as `range + p × step`, **one grid step too high in every sample**; the boundaries between clusters were placed from these positions, so boundary mutations were pushed towards lower-CCF clusters. Also `each = no.subsamples` corrected to `each =` number of optima (only correct before when all samples share the same grid range and step). Fix: `* (localMins - 1)`, `each = nrow(localMins)`, and `+ 1` in `peak.indices` and `step.indices` so the density is read from the same grid cells | ML | found with `check_local_optima.R` (pipeline `tools/`) on P8: all 14 optima 0.1 too high; summary-only rerun on the same P8 sampler output before and after (see Results) | **changes results**: P8, 48 of 80,818 mutations changed cluster, 47 of them to a higher cluster; clusters and their positions unchanged |

Later updates to this change log are committed separately and are not numbered.

Note on `fwrite`: it writes numbers with full precision, while `write.table` rounds to 15 significant digits. Files can
therefore differ in the last digit for numbers with long decimal expansions; DPClust's assignment probabilities
(averages of votes over iterations) are written identically.

### Not taken from Matthew Peterkort's version

- reformatting and renaming throughout the package, his logging functions and command-line runner
- `data.table` rewrites of the CNA functions (`assign_cnas_to_clusters`, `get_cnas_cluster_probs`): logic changes, no test data
- `fread` in `read_gsdata_object` (passes `row.names`, which `fread` does not accept)
- his random tie-breaking in the choice of most likely cluster during assignment (`max.col` in his assignment code);
  David's assignment kept. Note: the final step of `multiDimensionalClustering` and `oneDimensionalClustering`
  (upstream, unchanged here) still uses `max.col` with its default random tie-breaking after the clusters are sorted
- mutation-conflict penalties in the sampler (no conflict information used)
- the tie handling in `assign_mutations_nd_cpp` (see change 5)

## Reproducibility

The C++ sampler uses one Mersenne Twister random number generator per thread, each seeded from R's generator, so
`set.seed()` controls the run. **Runs are reproducible for a given seed and number of threads** (`OMP_NUM_THREADS`);
a different number of threads gives a different, equally valid chain. Record both with every run.

Confirmed end to end: two complete runs (14 and 15 Dec 2026) with the same inputs, seed and number of threads gave
identical cluster info and assignments.

## Results

Test case: P2, samples A, B, D (LP2000352, LP2000353, LP2000356); 62,930 mutations; preparation with the carrier
rule and partial loss by LOH; 1,250 iterations, 250 burn-in, seed 123.

### Whole clustering step: `zero-copy` against this branch, 14-15 Dec 2026

| | Clustering time | CPUs | Average CPU use | Peak memory |
|---|---|---|---|---|
| `zero-copy` | **11 h 8 min 28 s** | 1 | 99% | 11.1 GB |
| `zero-copy-speedup`, changes 1–10 (`speedup_full`) | **13 min 43 s** | 8 | 134% | 9.3 GB |
| `zero-copy-speedup`, changes 1–12 (`speedup_v2`) | **3 min 33 s** | 8 | 443% | under 24 GB (see note) |

With changes 1–12, about **190 times faster** than `zero-copy`. (The `zero-copy` run drew the pairwise density plots;
the speed-up runs skipped them.) The run with changes 1–12 gave cluster info and assignments **identical** to the run
with changes 1–10 (same inputs, seed 123, 8 threads).

Note on memory: with 8 parallel workers, Nextflow's `peak_rss` (84 GB) and Slurm's `MaxRSS` (78–79 GB) count memory
shared between the workers several times over. The summary-only rerun completed within a 24 GB limit
(job 26506096, `--mem=24G`), with identical outputs; the real peak is below 24 GB.

Agreement between `zero-copy` and the speed-up (different samplers, so different chains; clusters matched by shared
mutations):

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

### Summary step, step by step (same sampler output), 14-15 Dec 2026

| | Summary time | Peak memory |
|---|---|---|
| David's R (`zero-copy`) | 40 min 37 s | 8.2 GB |
| after change 5 (C++ assignment) | 13 min 13 s | 9.8 GB |
| after change 11 (medians all at once) | 10 min 40 s | 8.2 GB |
| after change 12 (densities in parallel, 8 cores) | 2 min 55 s | under 24 GB (see note above) |

All output files identical at every step (confidence intervals, cluster info, assignments, optima). With Matthew
Peterkort's original tie handling in change 5, 1,127 mutations (1.8%) differed in assignment probability (by up to
0.052) and 7 changed cluster.

### Where the time went before changes 11 and 12 (profile of the summary step, 15 Dec 2026)

Of 801 s: multi-sample density (`Gibbs.subclone.density.est.nd`) 729 s (91%), of which about 528 s were the
1,000 per-iteration kernel density estimates (`ks::kde`, one after another; now in parallel, change 12) and about
190 s the median and confidence interval at each grid point (one grid point at a time; now all at once, change 11);
C++ assignment 26 s.

### Single-sample run (RunDP), 15 Dec 2026

Sample LP2000352 (preparation from dpclust3p), all mutations clustered (no downsampling), 1,250 iterations,
250 burn-in, seed 123, 8 threads.

| | Run time | Peak memory |
|---|---|---|
| before change 13 (R assignment loop) | 1 min 27 s | 0.65 GB |
| after change 13 (C++ assignment) | 19 s | 0.61 GB |

All 10 output files identical (cluster info, consensus assignments, mutation likelihoods, removed mutations,
density, optima, assignment table). The run also exercises the `fread`/`fwrite` changes (7-9) in `RunDP`.

### Four-sample P2 run: before and after grid chunking (change 15)

Both runs included the same 68,235 mutations and produced 15 clusters. All 15 clusters matched one-to-one, with all
68,235 mutations (100%) in mutually matched clusters. The adjusted Rand index was 1, and the maximum reported cluster
position difference was 0 across the four samples. The five-sample run did not complete before chunking, so there is
no five-sample baseline for a before-and-after comparison.

### Optimum positions fix (change 16): P8, 18 Dec 2026

P8 (5 samples, LP6008051-DNA_B03 to F03), 80,818 mutations (mutations lost in some samples kept), original loss
rule, WGD-aware, seed 456, smoothing 0.03, 8 threads.

**Check before the fix** (`check_local_optima.R` on the baseline run): every sample has the same grid (−0.2 to 1.5,
step 0.1), so the `each =` construction had no effect on P8; for all 14 optima the density peak is at the written
cell, i.e. every written optimum was 0.1 too high in every sample.

**Summary-only rerun on the same sampler output**, before and after the fix:

| Check | Result |
|---|---|
| Optima | all 0.1 lower in every sample, at the density peaks |
| Clusters | 14 in both; positions unchanged (from the sampler) |
| Mutations that changed cluster | 48 of 80,818 (0.06%); 3 mutations had exact ties |
| Direction | 47 to a higher cluster, 1 to a lower |
| Main moves | 37 from cluster 10 (D03 only, ~0.94) to cluster 1 (clonal); 8 from cluster 14 (C03 only, ~0.33) to cluster 1 |
| Moved mutations | 42 of 48 present in all samples; most were ~50/50 between the two clusters before (e.g. cluster 10 → 1: ~0.5 before, 0.92–1.00 after) |

The effect is small on P8 because its clusters are far apart (near 0 or ~0.95 in each sample); it is expected to be
larger where subclonal clusters are close together, and smaller with fewer samples (grid step 0.05 with 4 samples).

## Planned

- stored-iteration thinning and memory planning (M. Peterkort), if larger cases need it
- comparison on seven samples against `NF_fix_1`, `zero-copy` and Matthew Peterkort's original version
- change 16 on P2 (subclonal clusters closer together)

## Installing

```r
remotes::install_github("Wedge-lab/dpclust", ref = "zero-copy-speedup", lib = "<library folder>")
```
Needs a C++ compiler with OpenMP, and the R packages Rcpp, data.table and matrixStats. Set `OMP_NUM_THREADS` to the
number of CPUs available to the job.