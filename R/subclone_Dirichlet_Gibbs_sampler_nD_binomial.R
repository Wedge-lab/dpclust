#
# DPClust core algorithm
#
# ML 14_12_26: the Gibbs sampler runs in C++ (src/dpclust_rcpp.cpp: Matthew Peterkort's optimised sampler from the speed-up
# version of DPClust, with the DCW zero-copy handling). This function keeps David's name, arguments and output
# (S.i, V.h, pi.h, alpha, y1, N1) and passes the work to subclone_dirichlet_gibbs_cpp.
# Not returned: mutBurdens (the last iteration's expected allele fractions), which nothing downstream uses.
# num_threads: number of OpenMP threads for the sampler (NA = all available, or OMP_NUM_THREADS if set).
subclone.dirichlet.gibbs <- function(mutCount, WTCount, totalCopyNumber=array(1,dim(mutCount)), normalCopyNumber=array(2,dim(mutCount)), copyNumberAdjustment=array(1,dim(mutCount)), C=30, cellularity=rep(1,ncol(mutCount)), iter=1000, conc_param=1, cluster_conc=10, num_threads=NA) {
  # the C++ code needs numeric matrices
  as_double_matrix = function(x) { x = as.matrix(x); storage.mode(x) = "double"; x }
  mutCount = as_double_matrix(mutCount)
  WTCount = as_double_matrix(WTCount)
  totalCopyNumber = as_double_matrix(totalCopyNumber)
  normalCopyNumber = as_double_matrix(normalCopyNumber)
  copyNumberAdjustment = as_double_matrix(copyNumberAdjustment)
  cellularity = as.double(cellularity)

  cpp_threads = ifelse(is.na(num_threads), -1L, as.integer(num_threads))
  n_threads = tryCatch(omp_thread_count_cpp(cpp_threads), error = function(e) NA)
  print(paste("OpenMP threads used by the sampler:", ifelse(is.na(n_threads) | n_threads < 1, "1 (OpenMP not available)", n_threads)))

  print(paste("Gibbs sampler (C++):", nrow(mutCount), "mutations,", ncol(mutCount), "samples,", iter, "iterations"))
  res = subclone_dirichlet_gibbs_cpp(mutCount, WTCount, totalCopyNumber, normalCopyNumber, copyNumberAdjustment,
                                     C, cellularity, iter, conc_param, cluster_conc,
                                     TRUE,                                              # keep all fields needed downstream
                                     cpp_threads,
                                     integer(0),                                        # store every iteration, as before
                                     integer(0), integer(0), numeric(0),                # no mutation conflicts
                                     function(msg) print(msg))                          # progress messages
  return(list(S.i=res$S.i, V.h=res$V.h, pi.h=res$pi.h, alpha=res$alpha, y1=mutCount, N1=mutCount+WTCount))
}
