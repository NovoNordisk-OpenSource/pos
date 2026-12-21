# Contributing to {pos}

## Code philosophy

It is a priority that closed-form solutions remain simple and math-close
rather than maximally accurate. This means functions should have
no/minimal if-else logic, input checks, etc. This ensures it remains
educational, transparent, and copy-paste friendly into submissions.

It is also a priority to keep the feature list to things that are simple
to implement, so it is easy to navigate and use. For advanced use (e.g.,
3+samples, correlated input parameters, etc.), users can explore the
code to understand the “principle” - then do custom implementations.

The test suite includes checks against external packages and simulation.
Please ensure such checks for new contributions too.

## Commit prefixes

**ENH**: New or improved features in the R package. No need to add
“TEST” if associated tests are included in commit. **REF**: Refactor,
including changing API without changing features. **DOC**: Documentation
in the package itself, including roxygen, README, etc. **TEST**: Changes
to test suite **SITE**: Pkgdown site (anything in `vignettes/` folder)
**PKG**: R packaging like DESCRIPTION, .Rbuildignore, etc. **GH**:
Github workflows, .gitignore, CONTRIBUTING, etc.

Prefixes can be combined, so `DOC/SITE` is an update that spans roxygen
and pkgdown site.

## Helpful calls during development

``` r

# TEST
devtools::test()

# Run all examples
rcmdcheck::rcmdcheck(args = c("--no-tests", "--no-vignettes", "--as-cran"), env = c("_R_CHECK_DONT_RUN_EXAMPLES_" = "true"), error_on = "error")
# Or to check outputs/plots: devtools::run_examples(run_donttest = TRUE, run_dontrun = TRUE)

# CHECK
# Check without tests
devtools::document()
rcmdcheck::rcmdcheck(args = c("--no-tests", "--no-examples"))

# Check URLs in package (not site)
urlchecker::url_check()

# LINT (uses .lintr)
lintr::lint_package()

# Render README.Rmd
rmarkdown::render("README.Rmd", output_format = "github_document")

# Render site
pkgdown::build_site(lazy = FALSE)

# Build manual
devtools::build_manual(path = "dev")
```

## AI reviews

See `dev/prompt-*.md` for some review prompts used during development.

Think critically about suggestions. While they often point to real
issues, not all issues are worth fixing, and there are often better ways
than AI suggests.

## Releasing to CRAN

Checklist before releasing to CRAN: \* Update DESCRIPTION, including
version number \* Run everything above \* Push to github and pass tests.
\* Check win-builder: `devtools::check_win_devel()` and
`devtools::check_win_release()` \* Submit to CRAN:
`devtools::submit_cran()` \* Tag commit on github once CRAN releases.
