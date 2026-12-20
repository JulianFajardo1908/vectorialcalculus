# Phase II: integral calculus ready for academic evaluation

Historical Phase II completion snapshot. The later continuity work and first
Phase III block extend the package without changing these accepted integral
engines; current scope/counts are in STATUS.md and PHASE-III.md.

The implemented scope covers the four authorized families for one variable.
Phase III is not started. This is numerical/pedagogical software, not a
certified integration or symbolic theorem-proving system. See STATUS.md for
actual build/check/test results and ISSUES.md for all retained limitations.

## Public inventory (16 functions)

| Family | Calculation | Interactive visualization |
| --- | --- | --- |
| A: tagged sums | vc_partition, vc_riemann, vc_riemann_convergence | vc_plot_riemann |
| B: quadrature | vc_integrate, vc_integral_compare | vc_plot_integral |
| C: accumulation/FTC | vc_accumulation, vc_fundamental | vc_plot_accumulation |
| D: applications | vc_area, vc_revolution, vc_arc_length, vc_surface_area | vc_plot_area, vc_plot_revolution |

The 18 accepted Phase I functions are retained, making 34 package exports.
Calculations require base/recommended R; Plotly remains optional for graphics.
All interfaces support direct calls and native pipes in their first argument.

## Verification

| Completed family | Cumulative passing expectations | Final built-archive check |
| --- | ---: | --- |
| A | 583 | 0 errors, warnings, notes |
| B | 674 | 0 errors, warnings, notes |
| C | 788 | 0 errors, warnings, notes |
| D | 914 | 0 errors, warnings, notes |

Final D run: 914 passed, 0 failed, 0 warnings, 0 skipped, R 4.6.1 on Windows 11
x64. R CMD build was followed by R CMD check --no-manual --no-build-vignettes
on the archive. The initial namespace NOTE for tail was fixed with base
indexing; the rebuilt archive and full installed suite then passed cleanly.
Logs are integral-A/B/C/D-check.log and integral-D-build.log in this directory.
No prior R implementation file changed in the D archive; preservation evidence
is in integral-D-preservation.txt. Manual PDF, exact R 4.1, non-Windows and
human rendered visual checks were not executed.

## Mathematical references and distinctions

- Integral x^2 on [0,2] = 8/3; sin on [0,pi] = 2; identity on [-1,1] = 0.
- With lower zero, accumulation of x^2 is x^3/3; identity gives x^2/2,
  including negative upper limits where orientation reverses negative heights.
- Geometric area of identity on [-1,1] = 1, not abs(signed integral) = 0.
- Cone y=x, x in [0,1], about horizontal zero: V=pi/3. Shell region
  y in [0,1-x], x in [0,1], about vertical zero gives the same V.
- Unit sphere via y=sqrt(1-x^2), x in [-1,1]: V=4*pi/3.
- Annular cylinder with radii 2 and 1 and length 1: V=3*pi.
- Graph length y=x on [0,1]: sqrt(2); cone lateral area pi*sqrt(2),
  and total with its nonzero end disk pi*(sqrt(2)+1).

Endpoint Riemann sums are not Darboux infimum/supremum sums. Refinement and
Richardson/QUADPACK estimates are diagnostic, not certified error bounds.
FTC comparisons explicitly account for amplification of estimated quadrature
uncertainty and retain inconclusive results; continuity is not numerically
proved. Geometric quantities use sorted bounds, while vc_integrate preserves
orientation. Washer radii handle axis-straddling segments. Shell intervals
must stay on one side of their axis to avoid overlap. Curve/surface quadrature
retains derivative diagnostics separately; supplied derivatives are assumptions.

## RStudio and browser review

Open next.Rproj and install plotly if needed. From its project directory:

```r
source("inst/examples/integral-review.R")
names(integral_review$plots)
print(integral_review$plots$area)
print(integral_review$plots$cone)
print(integral_review$plots$sphere)
print(integral_review$plots$shells)
print(integral_review$plots$annulus)
export_integral_review()
browseURL(normalizePath("integral-review/index.html"))
```

The eleven named widgets are riemann, trapezoid, simpson, adaptive,
accumulation, signed_accumulation, area, cone, sphere, shells and annulus.
Play/sliders show Riemann refinement, moving accumulation limits and revolution
sections. Rotate/zoom 3D solids. Hover reports stored estimates/diagnostics.
Keep generated asset directories with HTML files. Export reruns never delete
old assets. Geometry/analytical assertions do not replace human visual review.
Human inspection should compare rings, radii, holes, caps, axes and profiles
with the analytical cases and verify labels/legends/controls at multiple frames.

## Recovery and remaining work

Riemann signed rectangles/refinement and solid_of_revolution_y's volume,
lateral area, optional end disks, 3D coordinates and profile controls are
recovered with independent math/graphics and explicit assumptions. Washer,
shell, area and graph-length capabilities extend the previous interfaces.
All original 47 functions remain unchanged; unrelated spatial/vector APIs are
preserved for later curricular phases, not claimed to be ported.

Permanent Phase I pending items: human inspection of eight widgets; original
shrinking-step secant animation; exact R 4.1/other OS checks; possible higher
Taylor orders. Phase II human inspection of eleven examples also remains open.
Other limits: certified Darboux/error bounds, infinite bounds, automatic
singularity/crossing/topology discovery, overlapping-shell union handling and
arbitrary full solid boundary areas are absent. PDF manual and other-platform
checks remain unexecuted. Academic evaluation is the next step, not automatic
multivariable development.
