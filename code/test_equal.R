arg <- grep("^--file=", commandArgs(), value = TRUE)
stopifnot(length(arg) == 1L)
path <- sub("^--file=", "", arg[[1]])
# R can encode spaces in --file on Unix.
if (!file.exists(path)) path <- gsub("~+~", " ", path, fixed = TRUE)
root <- dirname(dirname(normalizePath(path, mustWork = TRUE)))
setwd(file.path(root, "scripts", "01_seaad_primary"))
source("code/test_equal.R", chdir = FALSE)
