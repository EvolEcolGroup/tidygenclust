# Preparation of the small dataset analysed in the first part of the article
# evaladmix.Rmd (in the parent directory of this script): six populations of
# the HGDP, typed at 10,000 loci, stored in the repository as a PLINK bed
# file (data/evaladmix/hgdp_subset.bed) so that the article can analyse them
# when it is built. The article shows the code of the chunks of this script
# (the sections that start with a "## ---- label" line, read with
# knitr::read_chunk()).
#
# The script starts from the HGDP data of the benchmark of gt_radmix()
# (data/hgdp/hgdp_bench.bed, filtered and LD pruned), written by
# code/admixture_benchmark_data.R, which must be run first. Run this script
# once, from the directory of the article (vignettes/articles):
#
#   cd vignettes/articles
#   Rscript code/evaladmix_data.R

## ---- subset-read ----
library(tidypopgen)
# the backing files of the gen_tibble used to prepare the data (removed at
# the end); gen_tibble() would rename them if they already existed
gt_dir <- file.path("data", "hgdp", "gt_evaladmix_subset")
unlink(gt_dir, recursive = TRUE)
dir.create(gt_dir)
hgdp <- gen_tibble(
  file.path("data", "hgdp", "hgdp_bench.bed"),
  backingfile = file.path(gt_dir, "hgdp"),
  quiet = TRUE
)
# the population and region of each individual (written by the benchmark)
individuals <- read.csv(
  file.path("data", "admixture_benchmark", "individuals.csv")
)
hgdp <- hgdp |> left_join(individuals, by = "id")

## ---- subset-select ----
# three populations, one per continent, as YRI, CEU and CHB in the example
# of Garcia-Erill and Albrechtsen (2020), and three populations with
# ancestry that these three describe poorly or not at all: the Uygur (with
# ancestry from both western and eastern Eurasia), the Mozabite (from North
# Africa) and the Maya (Native Americans, with some European ancestry, as
# MXL in their example)
populations <- c("Yoruba", "French", "Han", "Uygur", "Mozabite", "Maya")
hgdp_subset <- hgdp |>
  filter(population %in% populations) |>
  mutate(population = factor(population, levels = populations)) |>
  arrange(population)
# 10,000 loci sampled at random, to keep the bed file small
set.seed(1)
loci_kept <- sort(sample.int(count_loci(hgdp_subset), 10000))
hgdp_subset <- hgdp_subset |> select_loci(all_of(loci_kept))

## ---- subset-write ----
# the population is written as the family ID of the fam file, and is read
# back into the column population by gen_tibble()
dir.create(file.path("data", "evaladmix"), showWarnings = FALSE)
gt_as_plink(
  hgdp_subset,
  file = file.path("data", "evaladmix", "hgdp_subset.bed")
)
unlink(gt_dir, recursive = TRUE)
