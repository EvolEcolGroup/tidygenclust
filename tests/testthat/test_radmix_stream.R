# Streaming of data larger than the memory (src/radmix_geno_access.h,
# "Streaming larger-than-memory data", and src/radmix_kernels.cpp,
# "Streaming"): the passes walk the loci in chunks, prefetch the next one
# and alternate their direction, with results bit-identical to those of the
# usual layout. Tiny chunks (chunk_bytes) force many of them.

# the data with streaming on, in chunks of about `chunk_bytes` bytes
stream_data <- function(dat, chunk_bytes = 1) {
  dat$stream <- TRUE
  dat$chunk_bytes <- chunk_bytes
  dat
}

# every pass of the kernels, as a list of results, on data `dat` (with
# individuals `fixed` fixed, or none)
all_passes <- function(dat, q, p, fixed = NULL) {
  list(
    loglik = radmix_loglik_cpp(dat, q, p, 2),
    deviance = radmix_deviance_cpp(dat, q, p, 2),
    em = radmix_em_cpp(dat, q, p, 2),
    grad_q = radmix_grad_q_cpp(dat, q, p, 2),
    grad_p = radmix_grad_p_cpp(dat, q, p, 2),
    update_q = radmix_update_q_cpp(dat, q, p, 2, fixed),
    update_q_loglik = radmix_update_q_loglik_cpp(dat, q, p, 2, fixed),
    update_p = radmix_update_p_cpp(dat, q, p, 2)
  )
}

sim <- radmix_simulate_admixed(n = 150, m = 1100, k = 3, seed = 3)
sim_gt <- radmix_test_gt(sim$genotypes)
dat <- radmix_prepare(sim_gt)

test_that("streaming passes are identical (Q side in segments)", {
  # 150 individuals: 3 blocks, so the Q side splits the loci into segments
  # (4 of 275 loci)
  expect_identical(radmix_q_segments_cpp(150, 1100), 4L)
  # K = 8 also streams the register-blocked Hessians of both sides
  for (k in c(3, 8)) {
    qp <- radmix_ref_start(150, 1100, k, seed = 1)
    ref <- all_passes(dat, qp$q, qp$p)
    # chunks of one block of loci (and one segment), of two segments, and
    # of all the loci
    for (cb in c(1, 150 * 640, 1e9)) {
      expect_identical(all_passes(stream_data(dat, cb), qp$q, qp$p), ref)
    }
  }
  qp <- radmix_ref_start(150, 1100, 3, seed = 1)
  # a supervised analysis (fixed individuals) and a training view of
  # cross-validation
  fixed <- rep(c(TRUE, FALSE, FALSE), 50)
  expect_identical(
    all_passes(stream_data(dat), qp$q, qp$p, fixed),
    all_passes(dat, qp$q, qp$p, fixed)
  )
  cv <- list(mode = "train", fold = 2, n_folds = 5, seed = 11)
  expect_identical(
    all_passes(stream_data(radmix_set_cv(dat, cv)), qp$q, qp$p),
    all_passes(radmix_set_cv(dat, cv), qp$q, qp$p)
  )
})

test_that("streaming passes are identical (Q side in one segment)", {
  skip_on_cran()
  # 8200 individuals (more than MIN_Q_TASKS blocks): one segment, so a
  # streaming Q side carries the sums of each block from chunk to chunk;
  # 201 loci give chunks of 64 loci and an odd last one
  set.seed(5)
  n <- 8200
  m <- 201
  g <- matrix(stats::rbinom(n * m, 2, 0.3), n, m)
  g[sample(length(g), 2000)] <- NA
  big <- radmix_prepare(radmix_test_gt(g))
  expect_identical(radmix_q_segments_cpp(n, m), 1L)
  fixed <- seq_len(n) %% 7 == 0
  # the Q side in chunks for data in memory (chunk_q), in tiny chunks
  chunks <- big
  chunks$chunk_q <- TRUE
  chunks$chunk_bytes <- 1
  # K = 8: the blocked Hessians of the Q side are flushed at the end of each
  # chunk, at the same loci as in one run over all of them
  for (k in c(2, 8)) {
    qp <- radmix_ref_start(n, m, k, seed = 2)
    ref <- all_passes(big, qp$q, qp$p)
    expect_identical(all_passes(stream_data(big), qp$q, qp$p), ref)
    expect_identical(all_passes(chunks, qp$q, qp$p), ref)
    ref_fixed <- all_passes(big, qp$q, qp$p, fixed)
    expect_identical(all_passes(stream_data(big), qp$q, qp$p, fixed), ref_fixed)
    expect_identical(all_passes(chunks, qp$q, qp$p, fixed), ref_fixed)
  }
})

test_that("streaming passes are identical for genotype likelihoods", {
  gl <- radmix_test_gl(radmix_simulate_gl(sim$genotypes))
  for (k in c(3, 8)) {
    qp <- radmix_ref_start(150, 1100, k, seed = 4)
    # without locus_bytes, a chunk holds chunk_bytes loci (here 70)
    expect_identical(
      all_passes(stream_data(gl, 70), qp$q, qp$p),
      all_passes(gl, qp$q, qp$p)
    )
  }
})

test_that("fits that stream are identical to those that do not", {
  fit <- function(stream, k = 3, max_iter = 1000) {
    withr::local_options(
      tidygenclust.radmix_stream = stream,
      tidygenclust.radmix_chunk_mb = 1e-4
    )
    gt_radmix(sim_gt, k = k, seed = 1, n_cores = 2, max_iter = max_iter)
  }
  expect_identical(fit(TRUE), fit(FALSE))
  # K = 7: Newton steps with the blocked Hessians of both sides
  expect_identical(fit(TRUE, 7, 10), fit(FALSE, 7, 10))
})

test_that("streaming is chosen from the size of the data", {
  withr::local_options(tidygenclust.radmix_stream = NULL)
  # these data are small: no streaming, but the Q side in chunks (when it
  # has one segment)
  s <- radmix_stream_mode(dat)
  expect_false(s$stream)
  expect_true(s$chunk_q)
  expect_identical(s$data_bytes, 150 * 1100)
  expect_identical(s$chunk_bytes, radmix_chunk_q_mb() * 2^20)
  # the options force streaming, or the usual layout, and set the size of
  # the chunks
  withr::local_options(tidygenclust.radmix_stream = FALSE)
  s <- radmix_stream_mode(dat)
  expect_false(s$stream)
  expect_false(s$chunk_q)
  withr::local_options(
    tidygenclust.radmix_stream = TRUE,
    tidygenclust.radmix_chunk_mb = 2
  )
  s <- radmix_stream_mode(dat)
  expect_true(s$stream)
  expect_false(s$chunk_q)
  expect_identical(s$chunk_bytes, 2 * 2^20)
  withr::local_options(tidygenclust.radmix_chunk_mb = -1)
  expect_error(radmix_stream_mode(dat), "radmix_chunk_mb")
  # a numeric NA used to fail in if() with an obscure error
  for (bad_mb in list(NA, NA_real_, NaN, "2", c(1, 2))) {
    withr::with_options(
      list(tidygenclust.radmix_chunk_mb = bad_mb),
      expect_error(
        radmix_stream_mode(dat),
        "option 'tidygenclust.radmix_chunk_mb' must be a positive number"
      )
    )
  }
  # Inf is a single chunk of all the loci
  withr::with_options(
    list(tidygenclust.radmix_chunk_mb = Inf),
    expect_identical(radmix_stream_mode(dat)$chunk_bytes, Inf)
  )
  # values of the streaming option other than TRUE, FALSE and NULL used to
  # turn streaming off but leave the chunks in memory on
  withr::local_options(tidygenclust.radmix_chunk_mb = NULL)
  for (bad_stream in list("yes", NA, 1, c(TRUE, TRUE))) {
    withr::with_options(
      list(tidygenclust.radmix_stream = bad_stream),
      expect_error(
        radmix_stream_mode(dat),
        "option 'tidygenclust.radmix_stream' must be TRUE, FALSE or NULL"
      )
    )
  }
  # the memory available is a positive number of bytes
  expect_gt(radmix_mem_available(), 0)
  # a source of genotype likelihoods without locus_bytes has no known size
  gl <- radmix_test_gl(radmix_simulate_gl(sim$genotypes[1:5, 1:5]))
  expect_identical(radmix_data_bytes(gl), NA_real_)
  gl$locus_bytes <- 20
  expect_identical(radmix_data_bytes(gl), 100)
})

test_that("missing cgroup files give no limit, without warnings", {
  # the file that gives the cgroup of the process, and the mount point of
  # the cgroup file systems, in a temporary directory
  root <- withr::local_tempdir()
  cgroup <- file.path(root, "cgroup")
  # cgroup v2, a process in the root cgroup "0::/", which has no memory.max
  # (missing files used to give warnings, which reached gt_radmix())
  writeLines("0::/", cgroup)
  expect_no_warning(avail <- radmix_cgroup_available(cgroup, root))
  expect_identical(avail, Inf)
  # cgroup v1 without the memory files, and no file for the cgroup
  writeLines("4:memory:/user.slice", cgroup)
  expect_no_warning(avail <- radmix_cgroup_available(cgroup, root))
  expect_identical(avail, Inf)
  expect_no_warning(avail <- radmix_cgroup_available(tempfile(), root))
  expect_identical(avail, Inf)
  # with the files: the limit minus the memory used outside the page cache
  writeLines("0::/", cgroup)
  writeLines("1000", file.path(root, "memory.max"))
  writeLines("600", file.path(root, "memory.current"))
  writeLines(c("anon 400", "file 100"), file.path(root, "memory.stat"))
  expect_identical(radmix_cgroup_available(cgroup, root), 500)
})
