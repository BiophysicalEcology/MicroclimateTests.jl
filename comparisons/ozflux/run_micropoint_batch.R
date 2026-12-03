# run_micropoint.R at each of several sites in one R session, as a user running micropoint over
# many sites would: R and micropoint load once.
#
# Usage: Rscript run_micropoint_batch.R <outdir> [<outdir> ...]

script <- file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))),
                    "run_micropoint.R")
for (outdir in commandArgs(trailingOnly = TRUE)) {
  site <- new.env()
  site$outdir <- outdir
  tryCatch(sys.source(script, envir = site),
           error = function(e) cat(sprintf("micropoint failed in %s: %s\n", outdir, conditionMessage(e))))
}
