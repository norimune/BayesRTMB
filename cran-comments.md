## Test environments

* Local Windows 11 x86_64-w64-mingw32, R 4.5.3: installation, code and
  documentation checks, examples, vignettes, and the HTML manual passed.
  The local TeX setup did not complete the PDF manual check and left a
  temporary TeX file. The PDF manual built separately from the same tarball
  using available fonts and `R CMD Rd2pdf --no-index`.
* win-builder R-release, Windows Server 2022 x86_64, R 4.6.2:
  0 errors, 0 warnings, 0 notes, including the PDF and HTML manual checks.
* win-builder R-devel, Windows Server 2022 x86_64, R-devel (2026-11-17 r90926):
  0 errors, 0 warnings, 0 notes, including the PDF and HTML manual checks.

## Reverse dependencies

There are no known CRAN reverse dependencies.

## Submission notes

This is a bug-fix update from BayesRTMB 0.5.0 to 0.5.1. We are submitting
this update soon after 0.5.0 because the issues could silently produce
incorrect marginal likelihoods or Bayes factors in affected models.

The update corrects bridge sampling for simplex parameters and mapped
fits, fixes Jacobian adjustments for constrained parameters, and reports
bridge sampling non-convergence as an error. It also rejects unsupported
element-wise fixing instead of silently using a different fixed value.
