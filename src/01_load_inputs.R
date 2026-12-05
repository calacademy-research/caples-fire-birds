# 01_load_inputs.R  (sourced by 02, 03, 06 and 07; not run on its own)
# Rebuilds the JAGS `data` list from the CSVs in input/pointcount/.
stopifnot("run from the package folder (the one containing README.md): start R there, or use setwd()" = file.exists("README.md"))
dims <- read.csv("input/pointcount/_dims.csv", stringsAsFactors = FALSE)
read_one <- function(r) {
  stem <- if (nzchar(r$element)) paste0(r$object, ".", r$element) else r$object
  d <- read.csv(file.path("input/pointcount", paste0(stem, ".csv")), check.names = FALSE)   # keep column names such as "2018"
  if (r$class == "data.frame") return(d)
  dm <- as.integer(strsplit(r$dims, "x")[[1]])
  if (length(dm) == 1 && !grepl("x", r$dims)) return(d$value)           # vector / scalar
  idx <- as.matrix(d[paste0("i", seq_along(dm))]); a <- array(NA, dm); a[idx] <- d$value
  if (nzchar(r$dimnames)) dimnames(a) <- lapply(strsplit(r$dimnames, ";")[[1]], function(s) strsplit(s, "\\|")[[1]])
  a
}
objs <- list()
for (k in seq_len(nrow(dims))) {
  r <- dims[k, ]
  if (nzchar(r$element)) objs[[r$object]][[r$element]] <- read_one(r) else objs[[r$object]] <- read_one(r)
}
list2env(objs, envir = globalenv()); rm(objs, dims, read_one, k, r)
