# Final technical review: vc_derivative

Reviewed validation, finite stencils and quotients, formulas, representable
spacing, sensitivity comparisons, output structure, dependencies, documentation
and analytical/boundary/invalid-input regressions. No blocking defect found.

Added regressions for rounded displacements, the unbounded endpoint derivative
of sqrt at zero, and a large additive offset that causes false numerical
stability. This last regression intentionally documents a limitation rather
than asserting that sensitivity checks certify accuracy.

R 4.6.1: 10 test blocks, 93 passing expectations; no failures/skips/unexpected
warnings. R CMD build succeeded. R CMD check --no-manual
--no-build-vignettes vectorialcalculus_2.0.0.9000.tar.gz: Status OK
(0 errors, 0 warnings, 0 notes). Full source archive, installed tests and
examples checked; PDF manual generation not performed. Logs are adjacent.

Remaining issues: heuristic steps, cancellation and aliasing can evade all
checks; no rigorous error bound or differentiability proof; only Windows/R
4.6.1 tested at this review. These limitations are documented, not hidden.

The author subsequently approved adding secants, tangents, differentials and
interactive visualization. No later curricular family is authorized.
