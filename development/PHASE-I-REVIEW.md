# Phase I: academic review guide

## Implemented scope
Real scalar function exploration; finite numerical limits; first derivatives;
secants/tangents; differentials and finite changes; Taylor orders 1/2;
critical-point candidates and local extrema criteria; concavity and smooth/
singular changes; Newton-Raphson and eight separate interactive plot families.
This is the complete functional scope authorized for Phase I. Phase II does
not start automatically. Academic and human visual acceptance remain pending.

## Suggested analytical review cases
- sin(x)/x at zero: compatible limit 1, without evaluating the missing point.
- abs(x)/x: incompatible left/right limits. 1/x: unresolved, not a fabricated infinity.
- x^3-3x: local maximum (-1,2), local minimum (1,-2).
- x^3: stationary nonextremum and smooth concavity change at zero.
- x^4: second-derivative criterion inconclusive at zero, but consistent
  first-derivative sign evidence supports a minimum.
- abs(x): possible nonsmooth minimum; never a stationary label.
- Constants: flat/ambiguous sampled regions, not an isolated extremum proof.
- x^6: retain an isolated numerical root even inside a low-derivative band;
  classification may require a larger neighborhood to resolve signs.
- x*abs(x) and the real cube root: continuous concavity change with unresolved
  differentiability is separated from smooth inflection candidates.
- 1/x and sign(x)+x^3: no asserted inflection through a discontinuity.
- Box volume x*(10-2*x)^2 on [0,5]: local maximum x=5/3, value 2000/27;
  endpoints are separately sampled, not interior critical points.
- Newton on x^2-2 and cos(x)-x: known numerical roots; exact initial roots,
  small slopes, cycles, invalid domain trials and iteration limits are distinct.

## Numerical policies to evaluate academically
- Every classification is conditional numerical evidence. Finite grids and
  sampled signs cannot prove smoothness, completeness, extrema or inflections.
- Stationary/nonsmooth/flat/unresolved candidates stay distinct. Near-zero
  second curvature alone never forces an extremum classification.
- Concavity regions are sample spans. Smooth inflections require contracting
  continuity evidence, stable first derivatives and consistent curvature signs.
  Singular/unresolved changes are a separate table, allowing review of the
  preferred academic definition without claiming an unproved tangent exists.
- The unchanged first-derivative engine can conservatively flag stationary
  points. Classification uses the stored stable estimate plus neighborhood
  evidence without pretending its side-agreement flag was a smoothness proof.
- Taylor's direct second-difference engine is reused, never differentiated
  numerically again. Step/tolerance/radius choices remain scale dependent.
- Newton is undamped and unbracketed. Numerical success is a documented
  residual/step stopping event, not a global convergence theorem. A supplied
  derivative is trusted mathematically after finite scalar validation.

## Graphics and recovery
Source inst/examples/visual-validation.R from the next/ RStudio project.
It verifies geometry/analytical references, exports an HTML menu and exposes
all eight widgets. Inspect legibility, hover, legends, Taylor range control
and Newton playback personally; no human visual inspection is claimed.
The original shrinking-step secant animation remains in the intact 1.0.5
reference but is not replicated in the new secant plot. Newton playback is
recovered with genuine computed frames and safe zero/single-step behavior.
The 47-export preservation/destination table is in CAPABILITIES.md.


## Software verification result
The final archive passes R CMD check (0 errors/warnings/notes) after R CMD
build; 553 expectations across 46 blocks pass on R 4.6.1. Base/recommended-
library calculations also pass on R 4.4.2. Search refinement logs expose
iteration failures and nonzero residual rejections instead of losing them.
The complete evidence and unexecuted checks are recorded in STATUS.md.
