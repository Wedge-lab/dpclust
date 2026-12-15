# ML 14_12_26: faster saving of large objects (from Matthew Peterkort's speed-up version of DPClust).
# R writes the object uncompressed into a pipe and pigz (or bgzip) compresses it on several cores.
# The file is an ordinary gzip-compressed .RData file and loads with load() as before.
# If neither tool is found, it falls back to R's normal (single-core) compressed save.
# num_threads: compression threads (NA = OMP_NUM_THREADS if set, otherwise 4).
.parallel_save = function(list_to_save, file_name, num_threads = NA) {
  if (is.na(num_threads)) {
    num_threads = suppressWarnings(as.integer(Sys.getenv("OMP_NUM_THREADS", "4")))
    if (is.na(num_threads) || num_threads < 1) num_threads = 4
  }
  caller_env = parent.frame()
  tools = list(list(cmd="pigz", args="-6 -p %d"), list(cmd="bgzip", args="-@ %d -c"))
  for (tool in tools) {
    path = Sys.which(tool$cmd)
    if (path != "" && file.access(path, 1) == 0) {
      print(paste("Saving", file_name, "with", tool$cmd, "(", num_threads, "threads )"))
      con = pipe(paste(shQuote(path), sprintf(tool$args, num_threads), ">", shQuote(file_name)), "wb")
      on.exit(close(con))
      save(list=list_to_save, file=con, compress=FALSE, envir=caller_env)
      return(invisible(TRUE))
    }
  }
  print(paste("Saving", file_name, "with R's standard compression (pigz/bgzip not found)"))
  save(list=list_to_save, file=file_name, compress=TRUE, envir=caller_env)
  invisible(FALSE)
}
