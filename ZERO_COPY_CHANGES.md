# DPClust branch `zero-copy`: changes from official master

Maintainer: Marian (Wedge lab)
Started: 13 December 2026

## Purpose

This branch makes multi-sample DPClust usable with mutations that have **zero copies in some samples**
(mutations lost through copy-number change), running in **R >= 4.2**.

It contains:
- R >= 4.2 compatibility fixes and plotting fixes (no effect on results)
- David Wedge's **DCW patches** for zero-copy mutations, taken as he wrote them (verified, see below)
- one plotting fix and one optional argument of our own

Not part of this branch (kept in separate scripts, outside the package):
- preparation of the DPClust input files (loss calling, copy-number handling)
- post-processing of the clustering results

## Structure

| Point | Commit | What it is |
|---|---|---|
| `origin/master` | d47e349 | official DPClust (starting point) |
| tag `compat-only` (= `NF_fix_1`) | b8ba354 | master + R >= 4.2 compatibility + plotting tweaks (no change to results) |
| branch `zero-copy` | (latest) | `compat-only` + DCW zero-copy handling + PDF fix + `stop_after_gibbs` |

## Installing

```r
remotes::install_github("Wedge-lab/dpclust", ref = "zero-copy", lib = "<library folder>")
```
Record the exact commit used for each analysis: `git log -1 --format="%H"` in a clone,
or `packageDescription("DPClust")$RemoteSha` after installing from GitHub.

## 1. Base: `compat-only` (commits a390e4a, b8ba354)

| # | File | Change | Class | Effect on results |
|---|------|--------|-------|-------------------|
| 1 | R/LoadData.R (4 lines) | `if (!is.na(x))` -> `any(...)` / `all(...)` / length check | R >= 4.2 compatibility | None for NA (optional features: `most.similar.mut`, `conflict.array`, `sampling.selection`) |
| 2 | R/SampleMutations.R (2 lines) | as 1 | R >= 4.2 compatibility | None without mutation subsampling |
| 3 | R/DensityEstimator.R, `Gibbs.subclone.density.est` | `if (is.na(indices))` -> `if (all(is.na(indices)))` | R >= 4.2 compatibility | None |
| 4 | R/DirichletProcessClustering.R, `RunDP` | `any(!is.na(cndatafiles))`, `all(is.na(dataset$full.data))` | R >= 4.2 compatibility | None without CN co-clustering or subsampling |
| 5 | R/DirichletProcessClustering.R, `writeStandardFinalOutput` | `any(!is.na(most.similar.mut))` | R >= 4.2 compatibility | None without subsampling |
| 6 | R/PlotDensities.R (4 `png()` calls) | `type = "cairo"` | plotting on a cluster without a display | None (plotting only) |
| 7 | R/DirichletProcessClustering.R, `RunDP` | `_DirichletProcessplot_with_cluster_locations.png` no longer deleted | output files | None (one plot kept); optional, can be reverted |
| 8 | R/DirichletProcessClustering.R, `DirichletProcessClustering` | single-sample plot `x.max` from cluster positions (+0.5, rounded up to 0.5, between 1.5 and 3) instead of 1.5 | plotting | None (`plot1D` only draws the figure); optional, can be reverted |
| 9 | R/DirichletProcessClustering.R | blank lines and indentation | whitespace | None |

Note on 1-5: when the optional features are used (the objects are vectors), old R looked only at the first
element (with a warning); these versions look at all elements. Official DPClust stops with an error in
R >= 4.2 in that situation.

## 2. DCW zero-copy handling (commit ______)

Origin: David Wedge's DCW patches (2017; edits dated 080417, 100417, 190512, 200512), written so that
mutations with zero copies in a sample can run through multi-sample DPClust. The same changes are in
commit 97d15c8 (July 2023, "Incorporating differences with the triplet pipeline"), which is not on master.

The package functions were replaced by David's DCW versions:

| File | Function | DCW change | Effect on results |
|---|---|---|---|
| R/subclone_Dirichlet_Gibbs_sampler_nD_binomial.R | `subclone.dirichlet.gibbs` | zero-copy entries set to 0 when setting start ranges; expected allele fractions floored at 1e-6; position 1e-6 (instead of 0) when a cluster has no expected reads in a sample; stop if a position is NaN; extra progress printing | None when no mutation has zero copies or zero depth; otherwise needed to run at all |
| R/DensityEstimator.R | `Gibbs.subclone.density.est` (2-D, pairwise plots) | Inf/NaN -> NA and `na.rm = TRUE` when setting ranges; loop written out | Plots only |
| R/DensityEstimator.R | `Gibbs.subclone.density.est.nd` (multi-sample density used for the final clusters) | Inf/NaN -> NA and `na.rm = TRUE` when setting ranges; **per-sample grid range `burden[,n]` instead of `burden[,1]`** | **Can change multi-sample results even without zero-copy mutations:** master sets every sample's range from sample 1, cutting off CCFs outside it (bug). DCW fixes this |
| R/DensityEstimator.R | `Gibbs.subclone.density.est.1d` (single sample) | DCW version (plot file opened at the start, extra printing) | Single-sample plots only |
| R/PlotDensities.R | `plotnD` | rows with NA dropped; `na.rm = TRUE` in ranges | Plots only |

Style: David's versions call `bkde`, `bkde2D`, `kde`, `levelplot`, `lpoints`, `panel.abline` and
`panel.levelplot` without package prefixes; all are imported in NAMESPACE (KernSmooth, ks, lattice).

### Verification

Each function was compared with David's original DCW function (comments removed, formatting normalised):

| Function | Result |
|---|---|
| `subclone.dirichlet.gibbs` | identical |
| `Gibbs.subclone.density.est.nd` | identical |
| `Gibbs.subclone.density.est` | identical apart from `all(is.na(indices))` (R >= 4.2) and calling `plotnD` instead of `plotnD.DCW` (inside the package, `plotnD` is the DCW version) |
| `Gibbs.subclone.density.est.1d` | identical apart from `type = "cairo"` |
| `plotnD` | identical apart from `type = "cairo"` |

## 3. Final PDF in `multiDimensionalClustering` (commit ______)

| File | Change | Effect on results |
|---|---|---|
| R/AssignMutations.R, `multiDimensionalClustering` | Mutations without a finite position in a sample (zero copies give Inf/NaN) are left out of each pairwise panel, with a note of how many, instead of being set to 0 (which gave an infinite axis and crashed the final plot). Two commented-out `legend()` lines removed | None on clusters (plotting only); stops the crash that otherwise ends the run before the output is written |

## 4. Optional `stop_after_gibbs` (commit ______)

| File | Change | Effect on results |
|---|---|---|
| R/DirichletProcessClustering.R, `DirichletProcessClustering` | new argument `stop_after_gibbs = FALSE`; when TRUE, returns the sampler output (`GS.data`) without density estimation and assignment, for very large runs where the summary is done separately | None unless switched on |

## Summary of effects on results

| Change | Effect |
|---|---|
| Compatibility and plotting (sections 1, 3) | none |
| DCW zero-copy handling (section 2) | none without zero-copy or zero-depth mutations; required with them |
| DCW per-sample range in the multi-sample density (section 2) | **can change multi-sample clusters**: corrects master's use of sample 1's range for all samples |
| `stop_after_gibbs` (section 4) | none unless used |

## Testing

| Date | Test | Result |
|---|---|---|
| 13 Dec 2026 | DCW functions in this branch compared with David's originals, function by function | identical apart from R >= 4.2 compatibility and `cairo` (see Verification) |
| 13 Dec 2026 | Branch code compared with the copy used for our analyses (`DPClust_Davidchanges`) | identical |
| | Equivalence test: `compat-only` vs `zero-copy`, inputs without zero-copy mutations (same seed) | planned: sampler output identical; clusters identical except where the range fix matters |
| | Equivalence test: official + DCW patches sourced vs `zero-copy`, inputs with zero-copy mutations | planned: identical |

## Change history

| Date | Commit | Description |
|---|---|---|
| | a390e4a | R >= 4.2 compatibility (`if (is.na(...))`) |
| | b8ba354 | cairo plotting; one plot kept; single-sample plot axis |
| 13 Dec 2026 | ______ | DCW zero-copy handling (D. Wedge, 2017) |
| 13 Dec 2026 | ______ | `multiDimensionalClustering`: final PDF leaves out points without a finite position |
| 13 Dec 2026 | ______ | `DirichletProcessClustering`: optional `stop_after_gibbs` |
| 13 Dec 2026 | ______ | change log |