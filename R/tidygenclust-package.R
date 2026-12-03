#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib tidygenclust, .registration = TRUE
#' @importFrom Rcpp sourceCpp
## usethis namespace: end
NULL

#' @importFrom dplyr .data

# re-export the generics for which tidygenclust (and tidypopgen) provide
# methods, and the distruct theme and scale used by the structure plots, so
# that they can be used without attaching the other packages

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics augment
#' @export
generics::augment

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot

#' @importFrom tidypopgen theme_distruct
#' @export
tidypopgen::theme_distruct

#' @importFrom tidypopgen scale_fill_distruct
#' @export
tidypopgen::scale_fill_distruct

# re-export gt_admixture(), the wrapper of the ADMIXTURE binary that
# tgc_admixture_install() installs (documented in tidypopgen), so that it is
# available as tidygenclust::gt_admixture(); if it later moves into
# tidygenclust (see dev_notes/admixture_move.md), code that calls it from
# tidygenclust will keep working

#' @importFrom tidypopgen gt_admixture
#' @export
tidypopgen::gt_admixture
