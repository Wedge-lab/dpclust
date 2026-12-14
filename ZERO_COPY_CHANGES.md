# DPClust branch `zero-copy`: changes from official master

Maintainer: Marian (Wedge lab) · Started: 13 December 2026 · Current commit: b7b7353

## Purpose

This branch lets multi-sample DPClust run with mutations that have **zero copies in some samples**
(mutations lost through copy-number change), in **R >= 4.2**, while keeping the clustering as in official DPClust.

It contains, relative to master:
1. R >= 4.2 compatibility fixes and plotting tweaks (no effect on results)
2. David Wedge's **DCW patches** for zero-copy mutations, taken as he wrote them (verified)
3. a fix so the final multi-sample PDF does not crash on zero-copy mutations
4. an optional `stop_after_gibbs` argument (off by default)

Input preparation (loss calling, copy-number handling) and post-processing are separate scripts, not part of the package.

It gives **identical results** to official DPClust with the DCW patches sourced in (see Testing).

## Structure

| Point | Commit | Contents |
|---|---|---|
| `origin/master` | d47e349 | official DPClust |
| tag `compat-only` (= branch `NF_fix_1`) | b8ba354 | master + R >= 4.2 compatibility + plotting tweaks |
| branch `zero-copy` | b7b7353 | `compat-only` + DCW zero-copy handling + PDF fix + `stop_after_gibbs` + this change log |

## Installing

```r
remotes::install_github("Wedge-lab/dpclust", ref = "zero-copy", lib = "<library folder>")
```
Record the commit used for each analysis: `packageDescription("DPClust")$RemoteSha` after installing,
or `git log -1 --format="%H"` in a clone.

## 1. Compatibility and plotting (`compat-only`: a390e4a, b8ba354)

| File / function | Change | Effect on results |
|---|---|---|
| R/LoadData.R (4 lines), R/SampleMutations.R (2 lines) | `if (!is.na(x))` -> `any()` / `all()` / length check | none (optional features only: `most.similar.mut`, `conflict.array`, `sampling.selection`) |
| R/DensityEstimator.R, `Gibbs.subclone.density.est` | `if (is.na(indices))` -> `if (all(is.na(indices)))` | none |
| R/DirichletProcessClustering.R, `RunDP`, `writeStandardFinalOutput` | `any()` / `all()` in `if` conditions | none (CN co-clustering and subsampling only) |
| R/PlotDensities.R (4 `png()` calls) | `type = "cairo"` | none (plots on a cluster without a display) |
| R/DirichletProcessClustering.R, `RunDP` | `_DirichletProcessplot_with_cluster_locations.png` kept, not deleted | none (optional, can be reverted) |
| R/DirichletProcessClustering.R, `DirichletProcessClustering` | single-sample plot x-axis from the cluster positions (between 1.5 and 3) instead of a fixed 1.5 | none (plot only; optional, can be reverted) |
| R/DirichletProcessClustering.R | blank lines, indentation | none |

Official DPClust stops with an error in R >= 4.2 when the `if` conditions above receive more than one value.

## 2. DCW zero-copy handling

Origin: David Wedge's DCW patches (2017; edits dated 080417, 100417, 190512, 200512). The same changes are in
commit 97d15c8 (July 2023, "Incorporating differences with the triplet pipeline"), which is not on master.
The package functions below were replaced by David's versions.

| Function | DCW change | Effect on results |
|---|---|---|
| `subclone.dirichlet.gibbs` (sampler) | zero-copy entries set to 0 for the start range; expected allele fractions floored at 1e-6; position 1e-6 (not 0) for a cluster with no expected reads in a sample; stop if a position is NaN | none without zero-copy or zero-depth mutations; needed to run with them |
| `Gibbs.subclone.density.est.nd` (multi-sample density, used for the final clusters) | Inf/NaN -> NA and `na.rm = TRUE` in ranges; **each sample's grid range from its own data (`burden[,n]`) instead of sample 1's (`burden[,1]`)** | **can change multi-sample results, even without zero-copy mutations:** fixes a bug in master, which cuts off CCFs outside sample 1's range |
| `Gibbs.subclone.density.est` (2-D density, pairwise plots) | Inf/NaN -> NA and `na.rm = TRUE` in ranges | plots only |
| `Gibbs.subclone.density.est.1d` (single sample) | DCW version | single-sample plots only |
| `plotnD` | rows with NA dropped; `na.rm = TRUE` in ranges | plots only |

David's versions call `bkde`, `bkde2D`, `kde`, `levelplot`, `lpoints`, `panel.abline` and `panel.levelplot` without
package prefixes; all are imported in NAMESPACE.

Verified function by function (comments removed, formatting normalised): the sampler and the multi-sample density
are **identical** to David's originals; the other three differ only by `all(is.na(indices))`, `type = "cairo"`, and
calling `plotnD` instead of `plotnD.DCW` (inside the package, `plotnD` is the DCW version).

## 3. Final PDF fix

| Function | Change | Effect on results |
|---|---|---|
| `multiDimensionalClustering` (R/AssignMutations.R) | mutations without a finite position in a sample (zero copies give Inf/NaN) are left out of each pairwise panel, with a note of how many, instead of being set to 0 (which gave an infinite axis and crashed the plot before the output was written); two commented-out `legend()` lines removed | none on clusters (plotting only) |

## 4. Optional `stop_after_gibbs`

| Function | Change | Effect on results |
|---|---|---|
| `DirichletProcessClustering` | `stop_after_gibbs = FALSE`; when TRUE, returns the sampler output (`GS.data`) without density estimation and assignment (for very large runs, with the summary done separately) | none unless switched on |

## Testing

### Equivalence test: `zero-copy` vs official + DCW patches sourced (13 Dec 2026): **PASS**

| | Route A | Route B |
|---|---|---|
| DPClust | `zero-copy` branch, library `lib_zero_copy` | tag `compat-only` (b8ba354), library `lib_compat` |
| Sourced into DPClust | nothing | DCW patch files (`subclone_Dirichlet_Gibbs_sampler_nD_binomial_DCW.R`, `plotnD.DCW.R`) and `multiDimensionalClustering_PDFfix.R` |
| Clustering script | `runDP_clustering_on_samples_10_12_26.R` | `runDP_David_sourcedPatches_10_12_26b.R` |

- Inputs: case P2, 5 samples, 69,128 mutations including zero-copy mutations; one preparation output
  (`multisampleDPC_INPUT_12_12_26_carrierLossLOH.R`) shared by both routes
- Settings: 200 iterations, 50 burn-in, seed 123, concentration 1, max 30 clusters; each script loads its library explicitly
- Compared (`compare_patched_vs_sourced.R`): sampler output per iteration (`S.i`, `pi.h`, `V.h`, `alpha`) and every text output
- **Result: 12 of 12 identical**

### Other checks (13 Dec 2026)

- DCW functions in the branch compared with David's originals: identical apart from compatibility and `cairo` (section 2)
- Branch code compared with the copy used for earlier analyses (`DPClust_Davidchanges`): identical

## Summary of effects on results

| Change | Effect |
|---|---|
| Compatibility and plotting (sections 1, 3) | none |
| DCW zero-copy handling (section 2) | none without zero-copy or zero-depth mutations; required with them |
| DCW per-sample density range (section 2) | can change multi-sample clusters (bug fix) |
| `stop_after_gibbs` (section 4) | none unless used |

## Change history

| Date | Commit | Description |
|---|---|---|
| | a390e4a | R >= 4.2 compatibility (`if (is.na(...))`) |
| | b8ba354 | cairo plotting; one plot kept; single-sample plot axis (tag `compat-only`) |
| 13 Dec 2026 | b7b7353 | DCW zero-copy handling, PDF fix, `stop_after_gibbs`, change log |