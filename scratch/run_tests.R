# Run the test suite on the package source.
#   Rscript scratch/run_tests.R        fast + quick tests (the slow tier is skipped)
#   Rscript scratch/run_tests.R slow   all tests including the slow tier
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0 && args[1] == "slow") {
  Sys.setenv(METAMIX_SLOW_TESTS = "true")
}
devtools::test(reporter = "summary")
