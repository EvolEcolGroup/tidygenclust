# Moving `gt_admixture()` from tidypopgen into tidygenclust

`gt_admixture()` wraps the ADMIXTURE binary. It lives in tidypopgen
(`R/gt_admixture.R`), but tidygenclust installs the binary
(`tgc_admixture_install()`, in the conda environment `ctidygenclust`, which
tidypopgen looks for by name), and the other clustering methods
(`gt_radmix()`, `gt_adamixture()`, `gt_fastmixture()`) are in tidygenclust.
The plan moves the wrapper in three phases, without breaking code that
calls either package. Phase 1 (the re-export) is PR #54.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| Re-export first, move later | move directly with a deprecation in tidypopgen | costs nothing (tidypopgen is already in Imports); code and docs can use `tidygenclust::gt_admixture()` before the move; identical object, so no masking message | 2026-11-28 | Andrea |
| Only the wrapper moves (`gt_admixture()` and `admixture_loci_order()`) | move the `gt_admix` class and its methods too | `gt_admix`, `q_matrix()`, the autoplot/summary/tidy/augment/c methods and `gt_admix_reorder_q()` are the shared container that all of tidygenclust's methods build on | 2026-11-28 | Claude, proposed |
| Deprecated tidypopgen copy keeps its code (frozen) | forward to `tidygenclust::gt_admixture()` | forwarding needs tidypopgen to suggest tidygenclust (a cycle, as tidygenclust imports tidypopgen), and recurses forever with a Phase-1 tidygenclust whose function is the re-export | 2026-11-28 | Claude, proposed |
| Re-export with no version bump | bump to 0.2.0.9001 | 0.2.0 not yet submitted | 2026-11-28 | Andrea |

## How it works

**Phase 1 (PR #54).** `R/tidygenclust-package.R` re-exports
`tidypopgen::gt_admixture` (`@importFrom` + `@export`), like
`theme_distruct()` and `scale_fill_distruct()`. Checked: the object is
identical to tidypopgen's, and attaching both packages prints no masking
message for it. The reference index (`_pkgdown.yml`) lists
`tidypopgen::gt_admixture` under ADMIXTURE: pkgdown links it to
tidypopgen's page, marked "from tidypopgen" (the re-export itself is only
in the internal `reexports` topic). On `main` through #55, in 0.2.0.

**Before Phase 2.** `gt_admixture()` calls two tidypopgen internals, which
tidygenclust cannot reach on CRAN (no `:::`):

- `.gt_autosomes_only()` (`R/gt_chromosome_types.R`, tidypopgen dev): drops
  the non-autosomal loci, with a message. tidypopgen should export a helper
  for it; `gt_radmix()` needs it too (below).
- `.group_of_rows()` (`R/group_helpers.R`): the group of each row, with
  labels for several grouping variables; small enough to rewrite in
  tidygenclust.

`gt_as_plink()` and `q_matrix()` are already exported.

**Phase 2: the move, in this order.**

1. A tidygenclust release with its own `gt_admixture()` (same name and
   arguments) and without the re-export; it requires the tidypopgen version
   that exports the autosome helper. The conda-environment lookup can then
   use tidygenclust's own name of the environment. In `_pkgdown.yml`,
   replace `tidypopgen::gt_admixture` by `gt_admixture`. Move
   `test_gt_admixture.R` and `test_gt_admixture_conda.R` from tidypopgen.
2. After that release is on CRAN, a tidypopgen release adds
   `lifecycle::deprecate_warn("x.y.0", "gt_admixture()",
   "tidygenclust::gt_admixture()")` to its copy. tidypopgen cannot drop the
   function before step 1: tidygenclust's NAMESPACE imports it, and CRAN's
   reverse-dependency check would fail. In this phase the two functions
   differ, so attaching both packages prints a masking message; the one
   attached last runs.

**Phase 3: removal (one or two releases later).** `deprecate_stop()`, then
delete it. In tidypopgen:

- `test_gt_admix_methods.R` builds its objects with five calls to
  `gt_admixture()` (skipped without ADMIXTURE): build them from
  `q_matrix()` of fixed Q matrices instead.
- The a03 vignette and its precomputed output
  (`data-raw/create_a03_admixture_output.Rmd`): point them to tidygenclust
  or to `gt_radmix()`.
- `reticulate` can leave Suggests (only `gt_admixture.R` uses it).

## Open questions

- `gt_radmix()` does not drop non-autosomal loci, while tidypopgen dev's
  `gt_admixture()` does: use the exported autosome helper in `gt_radmix()`
  too (and in `gt_adamixture()` and `gt_fastmixture()`?).
- Grouping: `gt_admixture()` accepts several grouping variables (labels from
  `.group_of_rows()`), `gt_radmix()` stops on them (`gt_single_group()`).
  Decide one behaviour when the code moves.
- Which tidypopgen release exports the autosome helper, and under what name.
