# Install optional tools for `tidygenclust`

The core functionality of `tidygenclust` is native:
[`gt_radmix()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_radmix.md)
and
[`gt_clumppling()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_clumppling.md)
need neither Python nor conda. A few additional features rely on
external tools, which are optional and are only installed on request:

- `fastmixture`, a python package used by
  [`gt_fastmixture()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_fastmixture.md);

- `ADMIXTURE`, used by
  [`tidypopgen::gt_admixture()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_admixture.html);

- `ADAMIXTURE`, a python package used by
  [`gt_adamixture()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/gt_adamixture.md).

## Usage

``` r
tgc_tools_install(
  tools = c("fastmixture", "admixture", "adamixture"),
  reset = FALSE,
  fastmixture_hash = "1f03a8980be4872341e5faca9d6f2dfc7ccbfe35",
  adamixture_version = "1.9.6",
  conda_yaml = "auto",
  ci_install = FALSE
)
```

## Arguments

- tools:

  a character vector with the tools to install, any of "fastmixture",
  "admixture" and "adamixture" (defaults to all three).

- reset:

  boolean; if `TRUE`, the conda environment is removed and created
  again, and the tools that it held are installed again. Only use it to
  repair a broken environment (defaults to `FALSE`).

- fastmixture_hash:

  a string with the hash of the commit of the github repository of
  `fastmixture` to install (defaults to the latest tested version).

- adamixture_version:

  a string with the version of `ADAMIXTURE` to install from PyPI
  (defaults to the latest tested version).

- conda_yaml:

  the conda yaml file used to create the environment: "auto" (the
  default) for the latest snapshot tested on this operating system (in
  the `env_snapshots` folder of the package), `NULL` to let conda
  install the latest available packages, or the path of a yaml file. The
  tools that are not in `tools` are left out of the yaml file, as is
  `fastmixture`, which is always installed from github. On osx (not
  supported at the moment), a second value gives the yaml file of the
  separate environment of `ADMIXTURE`, `cadmixture86` (a single path is
  only used for `ctidygenclust`).

- ci_install:

  boolean; if `TRUE`, the snapshots used with `conda_yaml = "auto"` are
  taken from the `inst/env_snapshots` folder of the source of the
  package, in the working directory (e.g. on continuous integration),
  rather than from the installed package (defaults to `FALSE`).

## Value

NULL (invisibly)

## Details

We use `reticulate` to install them in a conda environment,
`ctidygenclust`.

The optional tools are only available on Linux at the moment. On
Windows, they can be used through the Windows Subsystem for Linux (WSL).
On macOS, the OpenMP library of the python tools conflicts with the one
used by R packages such as `bigstatsr`, which crashes the R session.

`tgc_tools_install()` creates the conda environment with the chosen
`tools`. If the environment already exists, it only adds the tools that
are not installed yet (alternatively, use
[`tgc_fastmixture_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_fastmixture_install.md),
[`tgc_admixture_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_admixture_install.md)
and
[`tgc_adamixture_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_adamixture_install.md)
to add a tool to an existing environment).
[`tgc_tools_version()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_tools_version.md)
reports the tools that are installed.

The conda environment is created from a yaml file with the versions of
all the packages that have been tested on each operating system (see
`conda_yaml`), including `ADMIXTURE` (from bioconda); `fastmixture` is
then installed from its github repository, and `ADAMIXTURE` from PyPI,
with `pip`. By default, each tool is installed in the latest version
tested with `tidygenclust`; other versions can be chosen with
`fastmixture_hash` and `adamixture_version`, but they might not work. If
the installation fails with the tested yaml file, try
`conda_yaml = NULL`, which lets conda install the latest available
packages.

## Examples

``` r
if (FALSE) { # \dontrun{
# installs software in a conda environment (only on Linux at the moment):
# all the tools
tgc_tools_install()

# or, alternatively, only fastmixture (other tools already in the
# environment are kept)
tgc_tools_install(tools = "fastmixture")
} # }
```
