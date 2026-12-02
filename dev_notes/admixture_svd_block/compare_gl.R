# Compares the results of A and B saved by bench_gl.R, and summarises the
# times (median and range of the runs, in seconds).
# Usage: Rscript compare_gl.R <output dir>
out <- commandArgs(trailingOnly = TRUE)[1]
a <- readRDS(file.path(out, "results_A.rds"))
b <- readRDS(file.path(out, "results_B.rds"))
for (nm in c("f", "xb", "xtb")) {
  cat(nm, "identical:", identical(a[[nm]], b[[nm]]),
      " max abs diff:", max(abs(a[[nm]] - b[[nm]])), "\n")
}
for (nm in c("z", "u", "f")) {
  cat("svd", nm, "identical:", identical(a$sv[[nm]], b$sv[[nm]]),
      " max abs diff:", max(abs(a$sv[[nm]] - b$sv[[nm]])), "\n")
}
tm <- utils::read.csv(file.path(out, "times.csv"))
print(tm)
for (v in c("A", "B")) {
  s <- tm[tm$version == v, c("freq", "xb", "xtb", "svd")]
  cat(v, "\n")
  print(sapply(s, function(x) {
    c(median = stats::median(x), min = min(x), max = max(x))
  }))
}
