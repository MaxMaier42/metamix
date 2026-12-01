# Regenerate the C++ sources from the Stan programs and recompile the package.
# Run from the package root:  Rscript scratch/recompile.R
rstantools::rstan_config()
pkgbuild::compile_dll(debug = FALSE)
cat("installed copy of metamixr in the library:", requireNamespace("metamixr", quietly = TRUE), "\n")
