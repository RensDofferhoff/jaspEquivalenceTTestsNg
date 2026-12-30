#' Module descriptor for `jaspEquivalenceTTestsNg` (auto-discovered by `RNgRunner/runner_ng.R`).
#' @export
MODULE <- jaspNg::jasp_module(
  name    = "jaspEquivalenceTTestsNg",
  version = "0.1.0",
  analyses = list(
    EquivalenceIndependentSamplesTTest         = EquivalenceIndependentSamplesTTest,
    EquivalencePairedSamplesTTest              = EquivalencePairedSamplesTTest,
    EquivalenceOneSampleTTest                  = EquivalenceOneSampleTTest,
    EquivalenceBayesianIndependentSamplesTTest = EquivalenceBayesianIndependentSamplesTTest,
    EquivalenceBayesianPairedSamplesTTest      = EquivalenceBayesianPairedSamplesTTest,
    EquivalenceBayesianOneSampleTTest          = EquivalenceBayesianOneSampleTTest
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
