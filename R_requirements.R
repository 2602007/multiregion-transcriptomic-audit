# User-invoked installation only. Run from the release root in a disposable R library.
options(repos=c(CRAN="https://cloud.r-project.org"))
args=commandArgs(TRUE)
if (length(args)>1L || !all(args %in% c("--full","--review"))) stop("Use --review or --full")
dest=file.path(getwd(),".r-library")
dir.create(dest,showWarnings=FALSE)
.libPaths(c(dest,.libPaths()))
if ("--full" %in% args) {
  if(!requireNamespace('renv',quietly=TRUE))install.packages('renv',lib=dest)
  renv::restore(project=getwd(),library=dest,lockfile="renv.lock",prompt=FALSE)
} else {
  if(!requireNamespace("statmod",quietly=TRUE))install.packages("statmod",lib=dest)
}
stopifnot(requireNamespace("statmod",quietly=TRUE))
cat("statmod",as.character(packageVersion("statmod")),"\n")
