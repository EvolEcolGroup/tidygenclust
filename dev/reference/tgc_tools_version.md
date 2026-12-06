# Versions of the optional tools installed by `tidygenclust`

Returns the version of each optional tool installed by
[`tgc_tools_install()`](https://evolecolgroup.github.io/tidygenclust/dev/reference/tgc_tools_install.md):
`fastmixture`, `ADMIXTURE` and `ADAMIXTURE`.

## Usage

``` r
tgc_tools_version()
```

## Value

A list with the elements `fastmixture`, `admixture` and `adamixture`:
the version reported by each tool (a character string), or `NA` if the
tool is not installed or its version cannot be read.

## Examples

``` r
# \donttest{
tgc_tools_version()
#> $fastmixture
#> [1] "v1.3.0"
#> 
#> $admixture
#> [1] "1.3.0"
#> 
#> $adamixture
#> [1] "1.9.6"
#> 
# }
```
