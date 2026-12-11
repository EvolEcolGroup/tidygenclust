# Prepares the called-genotype data sets of the benchmark of the stacked
# admixer branches against dev (dev_notes/radmix_stack_bench_2026-12):
#   hgdp      1,043 x 130,943, the benchmark set of the HGDP article
#   eur       379 x 54,051, OpenADMIXTURE.jl's EUR_subset
#   aadr_full 5,242 x 379,851, the ADMIXTURE set of tidygenf's Southern Arc
#             article (pseudohaploid individuals marked, LD pruned as there)
#   aadr_sub  1,000 random individuals x 100,000 random loci of aadr_full
# Each is saved as a gen_tibble (<name>.gt) with its own backing file.
#
# Usage: Rscript make_data_gt.R <data dir>
# Environment: HGDP_BED (the article's hgdp_bench.bed), AADR_GT (tidygenf's
#   southern_arc_1240k.gt), N_CORES (8).
args <- commandArgs(trailingOnly = TRUE)
data_dir <- normalizePath(args[1])
hgdp_bed <- path.expand(Sys.getenv(
  "HGDP_BED",
  "~/git/tidygenclust/vignettes/articles/data/hgdp/hgdp_bench.bed"
))
aadr_gt_file <- path.expand(Sys.getenv(
  "AADR_GT", "~/project_temp/claude/tidygenf/aadr/southern_arc_1240k.gt"
))
n_cores <- as.integer(Sys.getenv("N_CORES", "8"))
out <- function(name) file.path(data_dir, name)
done <- function(name) file.exists(paste0(out(name), ".gt"))
describe <- function(x, name) {
  ploidy <- table(tidypopgen::indiv_ploidy(x))
  message(
    name, ": ", nrow(x), " individuals x ", tidypopgen::count_loci(x),
    " loci; ploidy ", paste(names(ploidy), ploidy, sep = ":", collapse = " ")
  )
}

# HGDP
if (!done("hgdp")) {
  hgdp <- tidypopgen::gen_tibble(hgdp_bed,
    backingfile = out("hgdp"), quiet = TRUE
  )
  tidypopgen::gt_save(hgdp, quiet = TRUE)
  describe(hgdp, "hgdp")
}

# EUR_subset of SnpArrays.jl (as data-raw/radmix/download_eur_subset.R)
if (!done("eur")) {
  base_url <- "https://github.com/OpenMendel/SnpArrays.jl/raw/master/data/"
  for (ext in c("bed", "bim", "fam")) {
    utils::download.file(paste0(base_url, "EUR_subset.", ext),
      out(paste0("EUR_subset.", ext)),
      mode = "wb", quiet = TRUE
    )
  }
  eur <- tidypopgen::gen_tibble(out("EUR_subset.bed"),
    backingfile = out("eur"), quiet = TRUE
  )
  tidypopgen::gt_save(eur, quiet = TRUE)
  describe(eur, "eur")
}

# The AADR set of the Southern Arc article (chunks pseudohaploid and prune)
if (!done("aadr_full")) {
  sa_gt <- tidypopgen::gt_load(aadr_gt_file)
  admixture_gt <- tidypopgen::gt_pseudohaploid(sa_gt) |>
    dplyr::filter(.data$admixture) |>
    tidypopgen::select_loci_if(tidypopgen::loci_ld_prune(
      .data$genotypes,
      window_size = 200, step_size = 25, thr_r2 = 0.4, n_cores = n_cores
    ))
  admixture_gt <- tidypopgen::gt_update_backingfile(admixture_gt,
    backingfile = out("aadr_full"), quiet = TRUE
  )
  tidypopgen::gt_save(admixture_gt, quiet = TRUE)
  describe(admixture_gt, "aadr_full")
}

# 1,000 random individuals x 100,000 random loci of it
if (!done("aadr_sub")) {
  aadr <- tidypopgen::gt_load(paste0(out("aadr_full"), ".gt"))
  set.seed(1)
  keep_ind <- sort(sample(nrow(aadr), 1000))
  keep_loci <- seq_len(tidypopgen::count_loci(aadr)) %in%
    sample(tidypopgen::count_loci(aadr), 100000)
  aadr_sub <- aadr |>
    dplyr::filter(dplyr::row_number() %in% keep_ind) |>
    tidypopgen::select_loci_if(keep_loci)
  aadr_sub <- tidypopgen::gt_update_backingfile(aadr_sub,
    backingfile = out("aadr_sub"), quiet = TRUE
  )
  tidypopgen::gt_save(aadr_sub, quiet = TRUE)
  describe(aadr_sub, "aadr_sub")
}
message("make_data_gt done")
