# Summarises bench_k10.sh: one row per build (A = 0.3.0, B = 0.3.0.9004,
# F = fastmixture2 2.3.0) and start, with medians over the seeds of the
# whole-process wall time and of the fit time (the gt_radmix() call; for
# fastmixture2 the initialisation and optimiser times of its log), the
# ratio to A paired by seed, the iterations, and the log-likelihood below
# the best of all runs.
#
# Usage: Rscript summarise_k10.R <results dir>
args <- commandArgs(trailingOnly = TRUE)
res <- normalizePath(args[1])
runs <- utils::read.csv(file.path(res, "runs.csv"))
rad <- utils::read.csv(file.path(res, "radmix.csv"))
rad$init <- sub("^hgdp_k10_4P_", "", rad$case)

fm2_row <- function(f) {
  log <- readLines(f)
  num <- function(pattern) {
    line <- grep(pattern, log, value = TRUE)[1]
    as.numeric(sub(".*: *([-0-9.]+).*", "\\1", line))
  }
  runtime <- grep("^\t[A-Za-z/ ]+: [0-9.]+ s$", log, value = TRUE)
  tag <- sub("\\.K10\\.s[0-9]+\\.log$", "", basename(f))
  parts <- strsplit(tag, "_")[[1]]
  data.frame(
    build = "F", init = parts[2],
    seed = as.integer(sub("s", "", parts[3])),
    rep = as.integer(sub("r", "", parts[4])),
    fit_s = sum(as.numeric(sub(".*: ([0-9.]+) s$", "\\1", runtime))),
    loglik = num("Final log-likelihood"),
    n_iter = num("^\tIterations"),
    n_rejected = NA_real_
  )
}
fm2 <- do.call(rbind, lapply(
  list.files(file.path(res, "fm2"), "\\.log$", full.names = TRUE), fm2_row
))
fits <- rbind(
  data.frame(
    build = rad$build, init = rad$init, seed = rad$seed, rep = rad$rep,
    fit_s = rad$seconds, loglik = rad$loglik, n_iter = rad$n_iter,
    n_rejected = rad$n_rejected
  ),
  fm2
)
all <- merge(runs, fits, by = c("build", "init", "seed", "rep"))
best <- max(all$loglik)
all$below_best <- best - all$loglik

first <- all[all$rep == 1, ]
ref <- first[first$build == "A", c("init", "seed", "wall_s", "fit_s")]
names(ref)[3:4] <- c("wall_a", "fit_a")
first <- merge(first, ref, by = c("init", "seed"))
first$wall_ratio <- first$wall_s / first$wall_a
first$fit_ratio <- first$fit_s / first$fit_a

rng <- function(x, d = 1) {
  sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"),
          stats::median(x), min(x), max(x))
}
tab <- do.call(rbind, lapply(
  split(first, list(first$init, first$build), drop = TRUE),
  function(d) {
    data.frame(
      init = d$init[1], build = d$build[1], seeds = nrow(d),
      wall_s = rng(d$wall_s), fit_s = rng(d$fit_s),
      wall_ratio = sprintf("%.3f", stats::median(d$wall_ratio)),
      fit_ratio = sprintf("%.3f", stats::median(d$fit_ratio)),
      iter = stats::median(d$n_iter),
      rejected = stats::median(d$n_rejected),
      below_best = rng(d$below_best, 2),
      peak_mb = stats::median(d$peak_mb)
    )
  }
))
tab <- tab[order(tab$init, tab$build), ]
print(tab, row.names = FALSE)

cat("\nRepeats of seed 1 (same build and start), relative difference:\n")
rep2 <- all[all$rep == 2, c("build", "init", "seed", "wall_s", "fit_s",
                            "loglik")]
rep1 <- all[all$rep == 1, c("build", "init", "seed", "wall_s", "fit_s",
                            "loglik")]
both <- merge(rep1, rep2, by = c("build", "init", "seed"),
              suffixes = c("_1", "_2"))
both$wall_diff <- round(100 * (both$wall_s_2 / both$wall_s_1 - 1), 1)
both$same_ll <- both$loglik_1 == both$loglik_2
print(both[, c("build", "init", "wall_s_1", "wall_s_2", "wall_diff",
               "same_ll")], row.names = FALSE)
cat("\nLoad before the runs:", range(all$load_before), "\n")
cat("Best log-likelihood:", format(best, nsmall = 2), "\n")
utils::write.csv(all, file.path(res, "all_runs.csv"), row.names = FALSE)
