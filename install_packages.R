# Run from the repository root: Rscript install_packages.R
if (!requireNamespace("renv", quietly = TRUE)) {
  stop("Start R from the repository root to bootstrap renv through .Rprofile.")
}
renv::restore(prompt = FALSE)
