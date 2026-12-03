#' Versions of the optional tools installed by `tidygenclust`
#'
#' Returns the version of each optional tool installed by
#' [tgc_tools_install()]: `fastmixture`, `ADMIXTURE` and `ADAMIXTURE`.
#'
#' @returns A list with the elements `fastmixture`, `admixture` and
#'   `adamixture`: the version reported by each tool (a character string), or
#'   `NA` if the tool is not installed or its version cannot be read.
#' @examples
#' \donttest{
#' tgc_tools_version()
#' }
#' @export

tgc_tools_version <- function() {
  # run a command in the conda environment of a tool, returning NA if the
  # tool is not installed
  tool_output <- function(tool, cmd, args) {
    if (!tgc_tool_installed(tool)) {
      return(NA)
    }
    # the output lines of the command (a non-zero exit status gives a
    # warning, which is also turned into NA)
    tryCatch(
      reticulate::conda_run2(
        cmd = cmd,
        args = args,
        envname = tgc_tool_env(tool),
        echo = FALSE,
        intern = TRUE
      ),
      error = function(e) NA,
      warning = function(w) NA
    )
  }

  # fastmixture prints its version (e.g. "v1.3.0") on a single line
  fast_ver <- tool_output("fastmixture", "fastmixture", "--version")
  # ADMIXTURE prints a banner before its version number, which is the last
  # line of the output
  adm_ver <- tool_output("admixture", "admixture", "--version")
  # the command line of ADAMIXTURE has no --version, so ask its python module
  ada_ver <- tool_output(
    "adamixture", "python",
    c("-c", shQuote("import adamixture; print(adamixture.__version__)"))
  )
  # the last line of the outputs of ADMIXTURE and ADAMIXTURE (NA stays NA)
  list(
    fastmixture = fast_ver,
    admixture = adm_ver[length(adm_ver)],
    adamixture = ada_ver[length(ada_ver)]
  )
}
