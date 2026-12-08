# Summarises the benchmark of the stacked admixer branches against dev
# (dev_notes/radmix_stack_bench_2026-12): reads fits.csv and the Q matrices
# written by fit_one.R, and writes summary.md and cases.csv next to them.
#
# Usage: Rscript summarise.R <results dir> [<data dir>]
# (the data dir holds the true Q of the simulated likelihoods, gl_*_truth.rds)
#
# For each case (data, K, cores, options) and build:
#   seconds   median over the seeds of rep 1 (min-max)
#   ratio     median over the seeds of the time of the build / that of A
#             with the same seed (paired)
#   s/iter    median seconds per iteration, and its paired ratio to A
#   iter, rejected, damped: medians over the seeds
#   dLL       median log-likelihood of the build minus that of A (same seed)
#   hits      seeds (rep 1) within `tol` of the best log-likelihood of the
#             case over every run of every build, and the expected time to
#             the best (admixer's measure): mean seconds / fraction of hits.
#             tol = max(1, 1e-7 |best|): fits stop when the relative change
#             falls below rtol = 1e-8, so runs that reach the same maximum
#             end a few units apart (1e-8 |LL| is 1 unit on HGDP, 3 on the
#             AADR), while distinct maxima here are thousands of units apart
# Noise: |rep 2 - rep 1| / rep 1 for the first seed of each case and build.
args <- commandArgs(trailingOnly = TRUE)
res_dir <- args[1]
data_dir <- if (length(args) > 1) args[2] else NA_character_
fits <- utils::read.csv(file.path(res_dir, "fits.csv"))
fits$case <- factor(fits$case, levels = unique(fits$case))
out <- new.env()
out$md <- character(0)
emit <- function(...) out$md <- c(out$md, paste0(...))
fmt_ratio <- function(x) ifelse(is.na(x), "", sprintf("%.3f", x))

rep1 <- fits[fits$rep == 1, ]
ref <- rep1[
  rep1$build == "A",
  c("case", "seed", "seconds", "n_iter", "loglik")
]
names(ref)[3:5] <- c("seconds_a", "n_iter_a", "loglik_a")
rep1 <- merge(rep1, ref, by = c("case", "seed"), all.x = TRUE)
rep1$ratio <- rep1$seconds / rep1$seconds_a
rep1$s_iter <- rep1$seconds / pmax(rep1$n_iter, 1)
rep1$s_iter_ratio <- rep1$s_iter / (rep1$seconds_a / pmax(rep1$n_iter_a, 1))
rep1$dll <- rep1$loglik - rep1$loglik_a
best <- stats::aggregate(loglik ~ case, fits, max)
names(best)[2] <- "best_ll"
rep1 <- merge(rep1, best, by = "case")
rep1$tol <- pmax(1, 1e-7 * abs(rep1$best_ll))
rep1$hit <- rep1$loglik >= rep1$best_ll - rep1$tol

by_case <- split(rep1, list(rep1$case, rep1$build), drop = TRUE)
cases <- do.call(rbind, lapply(by_case, function(d) {
  data.frame(
    case = d$case[1], build = d$build[1], version = d$version[1],
    n_seeds = nrow(d),
    seconds = stats::median(d$seconds), min_s = min(d$seconds),
    max_s = max(d$seconds), ratio = stats::median(d$ratio),
    ratio_min = min(d$ratio), ratio_max = max(d$ratio),
    s_iter = stats::median(d$s_iter),
    s_iter_ratio = stats::median(d$s_iter_ratio),
    iter = stats::median(d$n_iter), rejected = stats::median(d$n_rejected),
    damped = stats::median(d$n_damped), dll = stats::median(d$dll),
    dll_min = min(d$dll), dll_max = max(d$dll),
    hits = sum(d$hit), exp_time_best = mean(d$seconds) / mean(d$hit),
    peak_mb = max(d$peak_mb)
  )
}))
cases <- cases[order(cases$case, cases$build), ]
utils::write.csv(cases, file.path(res_dir, "cases.csv"), row.names = FALSE)

emit("# Benchmark of the stacked admixer branches against dev")
emit("")
emit("Builds: ", paste(unique(paste0(fits$build, " = ", fits$version)),
                       collapse = ", "), ". ", nrow(fits), " fits, ",
     format(min(as.POSIXct(fits$date))), " to ",
     format(max(as.POSIXct(fits$date))), "; 1-min load before the fits: ",
     sprintf("%.2f-%.2f", min(fits$load_before), max(fits$load_before)), ".")
emit("")
emit("Times are medians over the seeds (min-max); ratios are paired with A ",
     "(same seed), median (min-max); dLL is the log-likelihood minus that ",
     "of A (same seed), median (min-max); hits are seeds within ",
     "max(1, 1e-7 |LL|) units of the best log-likelihood of the case; ",
     "expected = mean time / fraction of hits.")
emit("")
emit("| case | build | seeds | seconds | ratio to A | s/iter ratio | iter ",
     "| rejected | damped | dLL | hits | expected s | peak MB |")
emit("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(cases))) {
  r <- cases[i, ]
  emit(sprintf(
    paste(
      "| %s | %s | %d | %.2f (%.2f-%.2f) | %s | %s | %g | %g | %s | %s",
      "| %d/%d | %s | %d |"
    ),
    r$case, r$build, r$n_seeds, r$seconds, r$min_s, r$max_s,
    if (r$build == "A") "" else sprintf("%.3f (%.3f-%.3f)", r$ratio,
                                        r$ratio_min, r$ratio_max),
    if (r$build == "A") "" else fmt_ratio(r$s_iter_ratio),
    r$iter, r$rejected, ifelse(is.na(r$damped), "", format(r$damped)),
    if (r$build == "A") "" else sprintf("%.2f (%.2f, %.2f)", r$dll,
                                        r$dll_min, r$dll_max),
    r$hits, r$n_seeds,
    ifelse(is.finite(r$exp_time_best), sprintf("%.1f", r$exp_time_best),
           "inf"),
    r$peak_mb
  ))
}

# run-to-run noise
rep2 <- fits[fits$rep == 2, c("case", "build", "seed", "seconds", "loglik")]
if (nrow(rep2) > 0) {
  both <- merge(rep2, fits[fits$rep == 1, c("case", "build", "seed",
                                            "seconds", "loglik")],
                by = c("case", "build", "seed"), suffixes = c("_2", "_1"))
  both$rel <- abs(both$seconds_2 - both$seconds_1) / both$seconds_1
  emit("")
  emit("## Run-to-run noise (seed repeated, same build)")
  emit("")
  emit(sprintf(
    paste(
      "%d pairs: median |difference| %.1f%%, 90%% quantile %.1f%%,",
      "max %.1f%% (%s); identical log-likelihoods in %d of %d."
    ),
    nrow(both), 100 * stats::median(both$rel),
    100 * stats::quantile(both$rel, 0.9), 100 * max(both$rel),
    paste(both$case[which.max(both$rel)], both$build[which.max(both$rel)]),
    sum(both$loglik_2 == both$loglik_1), nrow(both)
  ))
}

# thread invariance: the Q of the first seed of the HGDP cases at K = 10 and
# 20, for each build, on every set of cores
qdir <- file.path(res_dir, "q")
emit("")
emit("## Thread invariance (seed 1, rep 1)")
emit("")
for (k in c(5, 10, 20)) {
  for (b in c("A", "B", "C")) {
    files <- list.files(qdir, full.names = TRUE, pattern = sprintf(
      "^hgdp_k%d_(1P|8P|8E|all24)_%s_s1_r1\\.rds$", k, b
    ))
    if (length(files) < 2) next
    qs <- lapply(files, function(f) readRDS(f)$q)
    same <- vapply(qs[-1], identical, logical(1), qs[[1]])
    emit(sprintf("- K = %d, %s: %s: %s", k, b,
                 paste(sub(sprintf("_%s_s1_r1.rds", b), "",
                           basename(files)), collapse = ", "),
                 if (all(same)) "identical Q" else "Q DIFFER"))
  }
}

# accuracy of Q on the simulated likelihoods
if (!is.na(data_dir)) {
  gl_rows <- rep1[grepl("^gl_", rep1$case), ]
  if (nrow(gl_rows) > 0) {
    perms <- function(n) {
      if (n == 1) return(matrix(1))
      sub <- perms(n - 1)
      do.call(rbind, lapply(seq_len(n), function(i) {
        cbind(i, matrix(setdiff(seq_len(n), i)[sub], nrow = nrow(sub)))
      }))
    }
    acc <- vapply(seq_len(nrow(gl_rows)), function(i) {
      r <- gl_rows[i, ]
      d <- sub("^gl_([^_]+)_.*", "\\1", r$case)
      q_true <- readRDS(file.path(data_dir, paste0("gl_", d,
                                                   "_truth.rds")))$q
      q <- readRDS(file.path(qdir, sprintf("%s_%s_s%d_r1.rds", r$case,
                                           r$build, r$seed)))$q
      pp <- perms(ncol(q))
      min(apply(pp, 1, function(x) sqrt(mean((q[, x] - q_true)^2))))
    }, numeric(1))
    gl_rows$rmse <- acc
    a <- stats::aggregate(rmse ~ case + build, gl_rows, stats::median)
    emit("")
    emit("## Accuracy of Q on the simulated likelihoods (RMSE to the true Q,",
         " median over seeds)")
    emit("")
    emit("| case | build | RMSE |")
    emit("|---|---|---|")
    for (i in seq_len(nrow(a))) {
      emit(sprintf("| %s | %s | %.4f |", a$case[i], a$build[i], a$rmse[i]))
    }
  }
}
writeLines(out$md, file.path(res_dir, "summary.md"))
message("summary.md and cases.csv written in ", res_dir)
