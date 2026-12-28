read_exclusions <- function(eligible) {
  path <- Sys.getenv("MADRC_EXCLUSIONS")
  if (!startsWith(path, "/") || !file.exists(path))
    stop("Set MADRC_EXCLUSIONS to an absolute private file path")
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  if (length(x) != 2L || anyDuplicated(x) || !all(grepl("^[1-9][0-9]{0,8}$", x)))
    stop("Expected two distinct positive integer keys, one per line")
  keys <- as.integer(x)
  if (!all(keys %in% eligible)) stop("Exclusion keys must belong to the eligible set")
  keys
}
