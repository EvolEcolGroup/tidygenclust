# Preparation of the data analysed in the article evaladmix.Rmd (in the
# parent directory of this script):
# - the whole HGDP, filtered and LD pruned with r^2 adjusted for population
#   structure, written to data/hgdp/hgdp_evaladmix.bed (not part of the
#   repository) and analysed in the second part of the article (by the
#   script code/evaladmix_hgdp.R);
# - six of its populations, typed at 10,000 of these loci, stored in the
#   repository as a PLINK bed file (data/evaladmix/hgdp_subset.bed) so that
#   the first part of the article can analyse them when it is built.
# It also writes the principal components used for the pruning, and the
# loci kept with and without the adjustment, to data/evaladmix. The article
# shows the code of the chunks of this script (the sections that start with
# a "## ---- label" line, read with knitr::read_chunk()).
#
# The adjusted pruning needs tidypopgen 1.1.0.9028 or later (the argument
# pca of loci_ld_clump()). Run this script once, from the directory of the
# article (vignettes/articles); the number of cores can be set with the
# environment variable EVALADMIX_CORES (8 by default):
#
#   cd vignettes/articles
#   Rscript code/evaladmix_data.R

## ---- data-setup ----
library(tidypopgen)
hgdp_dir <- file.path("data", "hgdp")
results_dir <- file.path("data", "evaladmix")
dir.create(hgdp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, showWarnings = FALSE)
n_cores <- as.integer(Sys.getenv("EVALADMIX_CORES", "8"))
# the backing files of the gen_tibbles used to prepare the data (removed at
# the end); gen_tibble() would rename them if they already existed
gt_dir <- file.path(hgdp_dir, "gt_evaladmix_prepare")
unlink(gt_dir, recursive = TRUE)
dir.create(gt_dir)

## ---- data-download ----
# the HGDP data (1,043 individuals typed at about 650k loci), as in the
# article "Benchmarking gt_radmix()" (files already downloaded by the script
# of that article are not downloaded again). Each file is downloaded under
# a temporary name, so that an interrupted download is not mistaken for a
# complete file when the script is run again
zenodo_url <- "https://zenodo.org/records/15582364/files/"
hgdp_files <- c(
  "hgdp650.qc.hg19.bed", "hgdp650.qc.hg19.bim", "hgdp650.qc.hg19.fam"
)
options(timeout = max(3600, getOption("timeout")))
for (file in hgdp_files) {
  path <- file.path(hgdp_dir, file)
  if (!file.exists(path)) {
    download.file(paste0(zenodo_url, file), paste0(path, ".part"), mode = "wb")
    file.rename(paste0(path, ".part"), path)
  }
}

## ---- data-filter ----
hgdp <- gen_tibble(
  file.path(hgdp_dir, "hgdp650.qc.hg19.bed"),
  backingfile = file.path(gt_dir, "hgdp_raw"),
  quiet = TRUE
)
# loci with less than 5% of missing genotypes, as recommended in the manual
# of ADMIXTURE, and polymorphic
hgdp <- hgdp |>
  select_loci_if(loci_missingness(genotypes) < 0.05) |>
  select_loci_if(loci_maf(genotypes) > 0)
hgdp <- gt_update_backingfile(
  hgdp,
  backingfile = file.path(gt_dir, "hgdp_filtered"),
  quiet = TRUE
)
# the population and region of each individual (stored with the article
# "Benchmarking gt_radmix()")
individuals <- read.csv(
  file.path("data", "admixture_benchmark", "individuals.csv")
)
hgdp <- hgdp |> left_join(individuals, by = "id")

## ---- data-pca ----
# a PCA of all the filtered loci; its first 10 components describe
# population structure (see the article), and are used to adjust r^2 below
hgdp_pca <- gt_pca(hgdp, k = 10, n_cores = n_cores)

## ---- data-prune ----
# LD clumping with the thresholds of the manual of ADMIXTURE (as plink
# --indep-pairwise 50 10 0.1), but with r^2 adjusted for population
# structure: each locus is regressed on the 10 principal components, and
# r^2 is computed between the residuals (Bercovich et al. 2025)
hgdp_pruned <- hgdp |>
  select_loci_if(
    loci_ld_clump(
      genotypes,
      thr_r2 = 0.1, size = 50, use_positions = FALSE,
      pca = hgdp_pca, n_pca = 10, n_cores = n_cores
    )
  )
# without the population and region, which code/evaladmix_hgdp.R adds back
# from individuals.csv
gt_as_plink(
  hgdp_pruned |> select(-c(population, region)),
  file = file.path(hgdp_dir, "hgdp_evaladmix.bed")
)

## ---- data-compare ----
# the loci that the same clumping would keep without the adjustment, and,
# for each locus, F_ST among the 7 regions (the variance of the allele
# frequencies of the regions over pbar (1 - pbar), regions weighted
# equally), to compare the loci kept with and without the adjustment
kept_adjusted <- loci_names(hgdp) %in% loci_names(hgdp_pruned)
kept_unadjusted <- loci_ld_clump(
  hgdp$genotypes,
  thr_r2 = 0.1, size = 50, use_positions = FALSE, n_cores = n_cores
)
# one row per locus, one column per region
freq <- unclass(
  hgdp |>
    group_by(region) |>
    loci_alt_freq(type = "matrix")
)
pbar <- rowMeans(freq)
fst <- rowMeans((freq - pbar)^2) / (pbar * (1 - pbar))
locus_decile <- dplyr::ntile(fst, 10)
# fst_decile 0 is all the loci
loci_kept <- tibble::tibble(
  fst_decile = 0:10,
  fst_max = c(max(fst), tapply(fst, locus_decile, max)),
  loci = c(length(fst), tabulate(locus_decile, 10)),
  kept_unadjusted = c(
    sum(kept_unadjusted), tapply(kept_unadjusted, locus_decile, sum)
  ),
  kept_adjusted = c(
    sum(kept_adjusted), tapply(kept_adjusted, locus_decile, sum)
  )
)
# the scores of the individuals on the principal components, to show which
# structure they describe
pca_scores <- augment(hgdp_pca, data = hgdp) |>
  select(id, population, region, .fittedPC1:.fittedPC10)

## ---- data-save ----
write.csv(loci_kept, file.path(results_dir, "hgdp_loci_kept.csv"),
  row.names = FALSE
)
write.csv(
  pca_scores |> mutate(across(starts_with(".fitted"), \(x) signif(x, 4))),
  file.path(results_dir, "hgdp_pca_all.csv"),
  row.names = FALSE
)

## ---- subset-select ----
# three populations, one per continent, as YRI, CEU and CHB in the example
# of Garcia-Erill and Albrechtsen (2020), and three populations with
# ancestry that these three describe poorly or not at all: the Uygur (with
# ancestry from both western and eastern Eurasia), the Mozabite (from North
# Africa) and the Maya (Native Americans, with some European ancestry, as
# MXL in their example)
populations <- c("Yoruba", "French", "Han", "Uygur", "Mozabite", "Maya")
# (without the phenotype of the fam file of the HGDP, "control" for all)
hgdp_subset <- hgdp_pruned |>
  filter(population %in% populations) |>
  mutate(population = factor(population, levels = populations)) |>
  arrange(population) |>
  select(-any_of("phenotype"))
# 10,000 loci sampled at random, to keep the bed file small
set.seed(1)
loci_sampled <- sort(sample.int(count_loci(hgdp_subset), 10000))
hgdp_subset <- hgdp_subset |> select_loci(all_of(loci_sampled))

## ---- subset-write ----
# the population is written as the family ID of the fam file, and is read
# back into the column population by gen_tibble()
gt_as_plink(
  hgdp_subset,
  file = file.path(results_dir, "hgdp_subset.bed")
)
message(
  "HGDP: ", nrow(hgdp), " individuals, ", count_loci(hgdp),
  " loci after filtering, ", count_loci(hgdp_pruned), " after pruning (",
  sum(kept_unadjusted), " without the adjustment)"
)
unlink(gt_dir, recursive = TRUE)
