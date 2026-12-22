<!-- Archived README of version 2.0 (the functions it describes are now the internal .vc2_* engine). -->

# University calculus: differential, integral and multivariable

> **Version 3.0 is under construction on this branch.** The package is being
> reorganized around a few S3 objects that chain with `|>`: scalar fields,
> vector fields, parametrized curves and surfaces, plus regions and vectors.
> Every exported name uses the `vc_` prefix. The 107 functions of version 2.0
> are now the internal engine (`vectorialcalculus:::.vc2_*`) and keep all their
> tests; the examples further down still describe that engine. See NEWS.md for
> what each stage adds.
>
> ```r
> library(vectorialcalculus)
> f <- vc_scalar_field(\(x, y) x^2 + y^2)
> f |> vc_evaluate(at = c(1, 2))
>
> T <- vc_region_x(c(0, 1), lower = 0, upper = \(x) x)
> vc_measure(T)
> vc_boundary(T)          # positively oriented, piecewise vc_curve
>
> r <- vc_curve(\(t) c(cos(t), sin(t), t), t_range = c(0, 2 * pi))
> r |> vc_evaluate(at = pi)
> ```
>
> Messages are in English; for Spanish use
> `options(vectorialcalculus.lang = "es")`.

The reconstruction covers the core capabilities of all 47 original
functions and adds Green, Stokes and Gauss. The package has 107 public
functions. See [development status](development/STATUS.md) for the
validation results and pending reviews.

The [source archive sent to CRAN](development/releases/vectorialcalculus_2.0.0.tar.gz)
and the [function inventory in Spanish](development/releases/inventario-vectorialcalculus-2.0.pdf)
are available here. Download the repository and open the
[review menu](project-review/index.html) in a browser to use the interactive
examples. The [reference manual](project-review/manual.pdf) is also included.

## One project: continuity with vectorialcalculus 1.0.5

Open vectorialcalculus.Rproj and use this single entry point:

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
project_review$comparisons
```

The common menu connects Phases I-II, the first multivariable block, original
Riemann/secant/gradient examples and recovered decreasing-step secants.
Seventy-one numerical comparisons load the
unaltered original source in an isolated environment; a CSV maps all 47 old
exports to their recovery status. It does not install, rename, alias or attach
the old package over the new one. The original 1.0.5 source is kept in legacy/v1.0.5/.
The new central secant is the true chord through both endpoints, correcting
the old center-anchored display. Matching scalar slopes alone would not verify
that geometry. Actual frames and endpoint equations are tested separately.

The package now has 107 public functions. Phase IV covers curve sampling,
length, Frenet directions, curvature, signed torsion and osculating geometry.
Original/new interfaces
are linked by mathematical procedures rather than automatic name substitution.
See development/CONTINUITY.md. Rendered human widget review is still pending.

Version 2.0 now lives at the repository root. The original package
(1.0.5, 47 exports) is preserved unaltered in legacy/v1.0.5/. Phase I is accepted for continued
development. Phase II families A-D are implemented for academic evaluation;
human visual review remains pending. The first Phase III block is implemented;
the local-model, derivative-matrix and stationary-candidate blocks are also
implemented, followed by Newton for square systems and equality-constrained
Lagrange assessment, Cartesian/polar double integration and Cartesian/cylindrical/spherical triple integration. Phase IV begins with spatial parametric curves. Sampling preserves parameter
order and plotting uses stored coordinates. Arc length integrates speed with
supplied velocities or numerical Jacobians. The Frenet block computes a
right-handed tangent, principal normal and binormal at one parameter and
plots the available directions on stored curve samples. The curvature and
torsion block adds vc_curvature_torsion and vc_plot_curvature_torsion.
Osculating rings and ribbons reuse the frame and curvature and have separate
stored-geometry plots.
The vector field block adds sampled arrows, Jacobian-based divergence and
curl, and fixed-step RK4 trajectories with a separate stored-data display.
Line integration covers scalar densities and oriented work in the plane or
space. The stored-data display includes a signed curtain for planar scalar fields.
Surface integration includes area, signed scalar density and oriented flux.
Rectangular parameter patches and ruled surfaces have separate sampling and
stored-geometry displays.
Green's circulation theorem compares oriented boundary work with the
integral of planar rotation on a strip between two graphs.
Stokes compares oriented boundary work with curl flux on a rectangular
parameter patch in space.
Gauss compares the sum of the six outward face fluxes with the integrated
divergence of a field on an axis-aligned box.

## Phase III block A: partials, gradients and direct directional restrictions

```r
for (file in list.files("R",pattern="[.]R$",full.names=TRUE)) source(file)
f <- function(v)v[1]^2+2*v[2]^2
g <- f |> vc_gradient(c(1,1))
f |> vc_partial(c(1,1),coordinate=2)      # 4
d <- f |> vc_directional(c(1,1),c(3,4),gradient=g) # 4.4
g |> vc_plot_gradient(f=f)
d |> vc_plot_directional(f=f)
source("inst/examples/project-review.R")
browseURL(project_review$index)
```

The point/vector interface is explicit: wrap f(x,y) as function(v)f(v[1],v[2]).
Coordinate and line restrictions reuse vc_derivative. Even stable coordinate
partials do not prove total differentiability; directional derivatives are
therefore evaluated independently. Optional gradient dot products are diagnostic
comparisons. Full assumptions, recovered routes, tests and remaining topics are
in development/PHASE-III.md. The shared menu now includes 47 widgets and thirty-four
numerical comparisons with original source; human rendered review stays pending.

## Phase III block B: total differential candidates and affine models

```r
f <- function(v)v[1]^2+2*v[2]^2
a <- f |> vc_linearization(c(1,1),dx=c(.1,.2))
a$differential(c(.1,.2))   # 1
a$model(c(1.1,1.2))       # 4; actual function value is 4.09
a$comparison             # scales 1, 1/2, 1/4 and normalized remainders
a |> vc_plot_linearization(f=f,show_normal=TRUE)
source("inst/examples/project-review.R")
browseURL(project_review$index)
```

One scalar-field model handles arbitrary dimension, so a separate tangent-plane
calculation wrapper is unnecessary. In two domain dimensions its graph is the
candidate plane. Full gradient diagnostics, normal/implicit coefficients and
precision statuses are retained; coefficients can be unavailable while the
centered model remains usable. Probes preserve requested and actual increments,
domain failures, collapsed coordinates and nonfinite diagnostics. No finite
direction/scale sample proves total differentiability. A counterexample with
stable partials and nonvanishing normalized remainders is included in the menu.

The new view recovers original total_differential_nd, tangent_plane3d and
plot_surface_with_tangents capabilities: surface, affine plane, actual coordinate
sections, candidate tangents, optional unit normal and finite-change playback.
The original two-tangent surface mesh was found transposed on an asymmetric
field; the common comparison page and legacy-findings.csv explain the correction.
Original files remain unchanged. See development/PHASE-III.md and ISSUES.md.

## Phase III block C: Jacobians and direct Hessians

```r
F <- function(v)c(first=v[1]^2+v[2],second=v[2]*v[3])
J <- F |> vc_jacobian(c(1,2,3))  # two output rows, three input columns
f <- function(v)v[1]^2+v[1]*v[2]+2*v[2]^2
H <- f |> vc_hessian(c(1,1),h=.01)
H$estimate
H$table
J |> vc_plot_matrix()
H |> vc_plot_matrix()
source("inst/examples/project-review.R")
browseURL(project_review$index)
```

Jacobian components use the accepted first-derivative engine with cached full
vector evaluations. Scalar outputs give a one-row matrix; outputs must retain
dimension and names across the stencil. Hessian diagonals reuse the direct
three-point Taylor engine; mixed entries use four corners with actual rectangle
widths. Both retain initial/half/quarter estimates and diagnostics. No gradients
are numerically differentiated to obtain the Hessian. The shared matrix view
uses consistent colors across refinements, hover step/diagnostic details and
unresolved-entry markers. Selected level values and annotations update together.
Hessian symmetry is imposed, not proof of C2 smoothness or existence/equality of
ordered mixed partials. Near-zero entries/large offsets can fail conservative
roundoff checks. No extremum, eigenvalue classification or critical-point search
is performed. The embedded original Hessian is compared without its optimizer.

## RStudio: calculations and interactive review

Open vectorialcalculus.Rproj. Calculations use only base/recommended R packages. Plotly is
optional for graphics; install it if needed with install.packages("plotly").
To use the source without installing over version 1.0.5:

```r
for (file in list.files("R", pattern="[.]R$", full.names=TRUE)) source(file)
```

For the eight Phase I examples and local HTML export (automated geometry
checks; human rendered visual review remains pending):

```r
source("inst/examples/visual-validation.R")
browseURL(visual_review$files[["index"]])
# Or show individual widgets in RStudio's Viewer:
print(visual_review$plots$critical_points)
print(visual_review$plots$concavity)
print(visual_review$plots$newton)
print(visual_review$plots$limit)
```

The same list includes secant, tangent, differential and taylor. Interactive
sourcing creates visual-review/index.html, eight HTML files and their local
asset folders under getwd(). Keep those folders with the HTML files. The
script checks analytical references and plotted coordinates before exporting.
For noninteractive or explicit export locations:

```r
run_visual_validation(display=FALSE, export_dir="visual-review")
```

Automated geometry checks are not human visual inspection. Inspect labels,
hover, legend toggles, zoom, Taylor's range slider, and Newton's play/pause
and step slider. Zero/single-step Newton results are intentionally static.

## Function inventory

| Calculation | Purpose | Separate visualization |
| --- | --- | --- |
| vc_limit | Finite one-/two-sided probes without evaluating x0 | vc_plot_limit |
| vc_derivative | Forward, backward and central differences with sensitivity | Secant/tangent plots |
| vc_secant | Slope and line through two function points | vc_plot_secant |
| vc_tangent | Approximate tangent retaining derivative diagnostics | vc_plot_tangent |
| vc_differential | Compare dy, finite delta_y and remainder | vc_plot_differential |
| vc_taylor | Orders 1/2, local polynomial, sampled signed/absolute error | vc_plot_taylor |
| vc_critical_points | Interval search, residual checks, candidate merging | vc_plot_critical_points |
| vc_classify_critical | Conditional second-derivative/neighborhood-sign evidence | Candidate search plot |
| vc_concavity | Curvature evidence, regions, smooth/singular change candidates | vc_plot_concavity |
| vc_newton | Root iteration, accepted/rejected steps, termination reasons | vc_plot_newton |

All results are plain lists/data frames, not a new object hierarchy. Functions
accept deterministic scalar f, without requiring vectorization. Native |> is
supported. Consult generated function help for every argument/output/assumption.

## Analytical examples and interpretation

```r
f <- function(x) x^3-3*x
critical <- f |> vc_critical_points(interval=c(-2,2))
critical$points                   # maximum near -1; minimum near 1
critical$refinements              # residual checks and refinement failures
vc_classify_critical(function(x)x^4,0)  # first-sign evidence, not f''=0 alone
vc_classify_critical(abs,0)        # nonsmooth candidate, never stationary
vc_classify_critical(function(x)1,0)   # flat/inconclusive, not a forced label
vc_concavity(function(x)x^3,c(-1,1))$inflections
vc_concavity(function(x)x^4,c(-1,1))$inflections  # no change of concavity

volume <- function(x)x*(10-2*x)^2
volume |> vc_critical_points(interval=c(0,5)) # local maximum x=5/3, V=2000/27

root_function <- function(x)x^2-2
root_function |> vc_newton(x0=1)  # numerical root near sqrt(2)
vc_newton(function(x)x^2,0)       # initial numerical root, no slope required
vc_newton(function(x)x^3-2*x+2,0)$status # detected cycle, not convergence

function_to_probe <- function(x)sin(x)/x
function_to_probe |> vc_limit(x0=0) # compatible finite value near 1
exp |> vc_taylor(x0=0,order=2,x=c(-.2,0,.2)) # P2 approximately 1+x+x^2/2
```

An interval scan is not a complete list of critical points or a global optimum
proof. Boundary samples are separate from interior candidates. Low-derivative
bands may contain high-order isolated roots, which are retained rather than
silently discarded. Nonsmooth candidates are distinct from stationary ones.
Second-derivative evidence is conditional on smoothness/stationarity. When it
is near zero, only consistent stable first-derivative neighborhood signs may
support another criterion; otherwise classification remains inconclusive.

Curvature signs label sampled spans, not proved concavity intervals. A zero
second difference is not an inflection. Smooth and singular/unresolved
continuous concavity changes are reported separately, supporting academic
review of inflection conventions. Known gaps and discontinuities are not
bridged by a claimed inflection. Finite probes cannot prove continuity.

Newton has no implicit damping, bracketing fallback or global convergence
guarantee. An initial residual within f_tol is accepted before a slope is
requested. Later convergence needs a small residual and relative step, or an
exactly zero computed residual. Small steps alone are stagnation. Cycles,
small/unreliable slopes, invalid trials and max_iter have separate statuses.
The last accepted iterate remains available after failure. f_tol and slope
thresholds use numerical units, so problem scaling is the user's responsibility.

## Numerical limitations and verification

First derivatives reuse the existing engine; second derivatives use direct
three-point differences, never differentiation of an approximate derivative.
The three-step sensitivity tests and roundoff indicator are heuristics, not
rigorous bounds. A conservative flag can fail at a smooth stationary point or
a constant function; failed diagnostics remain visible. Limits, stationary
points, extrema, inflections and roots are numerical evidence, never proofs.
Cancellation, offsets, underflow, oscillations and finite sampling can evade
checks. h, h2, radius, n and tolerances should match the problem scale.

The calculation code has no contributed-package dependency. stats is shipped
with R. testthat and roxygen2 are development tools, and Plotly is optional.
Use separate sessions/libraries if comparing installed 1.0.5 and 2.0.0 versions.

```r
testthat::test_local()
roxygen2::roxygenise()
```

From an output directory: R CMD build /path/to/next, then R CMD check
--no-manual vectorialcalculus_2.0.0.9000.tar.gz. Development records contain
actual test counts, check logs, unexecuted checks and the legacy recovery map.
R >=4.1.0 syntax is targeted; exact R 4.1 and non-Windows verification remain
pending. No performance claim is made without a reproducible benchmark.


## Phase II family A (integral module in progress)

```r
source("inst/examples/integral-review.R")
print(integral_review$plot)
integral_review$result$table
```

Run from vectorialcalculus.Rproj with plotly installed. The script shows x^2 on [0,2],
refining midpoint sums toward 8/3. Its comments include optional HTML export.
vc_partition supports explicit breaks; vc_riemann returns signed per-cell
contributions; vc_riemann_convergence records mesh and optional reference error.
vc_plot_riemann uses stored sums, separate positive/negative fills, edge styling,
labels and frame controls. No left/right sum is named a Darboux bound.
Phase I visual/cross-platform/animation/Taylor
pending items are preserved in development records.

## Phase II family B: signed numerical quadrature

vc_integrate(f, interval, method="trapezoid") also supports "simpson" and
"adaptive". Fixed rules return the 2*n-cell result, its node/weight table and
a Richardson diagnostic from n and 2*n cells. Simpson requires even n.
Adaptive integration reuses stats::integrate and retains failures in status,
message and tolerance_met. All methods allow reversed/equal finite bounds.
Neither estimated errors nor tolerance_met certify accuracy or integrability.

```r
(function(x)x^2) |> vc_integral_compare(c(0,2),reference=8/3) |> getElement("table")
source("inst/examples/integral-review.R")
print(integral_review$plots$trapezoid)
print(integral_review$plots$simpson)
print(integral_review$plots$adaptive)
integral_review$comparison$table
export_integral_review()
browseURL(normalizePath("integral-review/index.html"))
```

Open vectorialcalculus.Rproj first. The script now retains the Riemann animation and adds
three quadrature widgets. Fixed-rule geometry uses stored nodes; adaptive fill
shows a sampled function, not the hidden QUADPACK mesh. Plotly supports colors,
opacity, line width, labels and axis scales. Human visual review remains pending.

## Phase II family C: accumulation and the fundamental theorem

```r
f <- function(x)x^2
limits <- seq(-1,2,length.out=13)
a <- f |> vc_accumulation(x=limits,lower=0)
q <- f |> vc_fundamental(x=limits,lower=0)
a$table                         # compare with limits^3/3
q$table                         # compare numerical A'(x) with f(x)
a |> vc_plot_accumulation(f=f,fundamental=q)

source("inst/examples/integral-review.R")
print(integral_review$plots$accumulation)
print(integral_review$plots$signed_accumulation)
export_integral_review()
browseURL(normalizePath("integral-review/index.html"))
```

The same RStudio script/menu now contains six widgets. Move the accumulation
slider or play the animation: the top panel shades f between the fixed lower
and selected upper limits; the bottom shows stored A(x) samples and the signed
ordinate from zero to A(x). For identity, A(x)=x^2/2 with lower=0, even when
x<0: orientation reverses the negative heights. Heights above/below zero have
separate colors. Controls include opacity, line style/width, labels, x range,
frame timing and static/animated display; axes are linear for signed regions.

vc_accumulation integrates independently at each x using family B. The FTC
exploration reuses vc_derivative and propagates estimated quadrature errors
through the finite-difference coefficients at three scales. An unresolved
diagnostic yields inconclusive, even when estimates agree. A consistent result
does not prove continuity or the theorem hypotheses. Near boundaries use
one-sided differences deliberately; they are not two-sided evidence. Very
small steps can amplify integration uncertainty. No new mandatory dependencies.

## Phase II family D: geometric applications

```r
identity |> vc_area(c(-1,1),breaks=0) # area 1; signed integral 0
identity |> vc_revolution(c(0,1))    # disk/washer cone: pi/3
(function(t)1-t) |> vc_revolution(c(0,1),axis="vertical") # shells: pi/3
identity |> vc_arc_length(c(0,1))    # sqrt(2)
identity |> vc_surface_area(c(0,1),df=function(t)1,end_caps=TRUE)

source("inst/examples/integral-review.R")
print(integral_review$plots$area)
print(integral_review$plots$cone)
print(integral_review$plots$sphere)
print(integral_review$plots$shells)
print(integral_review$plots$annulus)
export_integral_review()
browseURL(normalizePath("integral-review/index.html"))
```

The common review menu contains eleven integral widgets. Volume plots allow
camera rotation/zoom, axis/profile/cap switches, profile angles, colors,
transparencies, scene controls and optional section-ring playback/slider.
For variable="x", horizontal rotation uses washers; vertical uses shells.
For variable="y" these roles reverse. Boundary g defaults to zero; for the
region between f and a shifted parallel axis, supply g explicitly equal to
that axis. Washers handle regions straddling the axis without double counting.
Shell intervals crossing their axis are rejected; opposite shells may overlap.

Areas/volumes/lengths use sorted bounds and are nonnegative. Area returns both
integral(abs(f-g)) and integral(f-g); the latter is distinct from oriented
vc_integrate. Known intersections/corners can be supplied as interior breaks.
Curve applications accept df or reuse vc_derivative; quadrature tolerance
does not account for numerical derivative uncertainty. Sensitivity diagnostics
are retained separately. Surface areas exclude caps unless end_caps=TRUE;
those caps are end disks for a single graph-to-axis solid, not general annuli.
Every estimate remains numerical evidence, not a certified geometric measure.
See development/PHASE-II-REVIEW.md for the full inventory and limitations.

## Multivariable stationary candidates

Block D milestone: 49 public functions, 40 widgets and 24 comparisons.
The current Newton-system block updates the totals below.

```r
f <- function(v)v[1]^2+2*v[2]^2
r <- f |> vc_stationary_points(rbind(c(.1,.2),c(-.2,.1)),assume_c2=TRUE)
r$table
r |> vc_plot_stationary(f=f)
# Assess an independently chosen point:
f |> vc_classify_stationary(c(0,0),assume_c2=TRUE)
```

C2 regularity is an explicit caller assumption, never a result of finite probes.
Labels remain conditional numerical assessments; degenerate or failed Hessian
tests stay inconclusive. Search history records objective evaluations, not
Newton iterations or a descent flow. No completeness or convergence is promised.
Original multistart/Hessian ideas are recovered with deterministic explicit
starts and independent calculation/graphics. Boundary/constrained extrema,
Lagrange, Newton for systems and multiple integration are not part of this block.

## Newton for square systems

Block E milestone: 51 public functions, 44 widgets, 28 comparisons and two
original grid findings. Current Lagrange totals are below.

```r
f <- function(v)c(v[1]^2+2*v[2]^2-1,v[1]-2*v[2])
r <- f |> vc_newton_system(c(.8,.2))
r$estimate  # (2,1)/sqrt(6)
r$iterations
r |> vc_plot_newton_system(f=f)
```

Numerical Jacobians reuse vc_jacobian unchanged; an analytic matrix function
can be supplied as jacobian. Optional step halvings retain all rejected trials.
Initial roots do not require Jacobian evaluation. Small steps alone do not imply
convergence. Inspect status, full Jacobian diagnostics and trials on failure.
No global convergence, regularity, root existence or uniqueness is guaranteed.
The original newton_raphson2d recurrence is compared directly; its asymmetric
contour orientation finding is labeled on the side-by-side review page.
The new view uses correct y-row/x-column meshes. Human rendered QA is pending.

## Equality constraints and Lagrange multipliers

Block F milestone: 53 public functions; shared menu 47 widgets, 34 numerical
comparisons and four explicit original mathematical/geometry findings.

```r
f <- function(v)sum(v^2)
g <- function(v)sum(v)-1
r <- f |> vc_lagrange(g,c(.5,.5),assume_c2=TRUE,hessian_h=.01)
r$classification  # conditional minimum
r$lambda          # approximately 1, using L = f - lambda*g
r |> vc_plot_lagrange(f=f,g=g)
```

This assesses a supplied candidate, not a constrained search. Feasibility,
stationarity, numerical constraint rank and declared C2 hypotheses precede a
reduced tangent-Hessian test. Degenerate and singular cases remain inconclusive.
Direct SVD estimates multipliers; previous derivative engines are unchanged.
The bordered matrix is retained for study, without the original universal minor
sign rule. Original missed-maximum and infeasible-minimum examples are documented
in the common findings CSV; original code is intact. All labels are finite
numerical evidence, never certificates or global results. Human QA is pending.
## Phase III block G: Cartesian double integration (2026-11-04)

Added vc_double_integrate and separate vc_plot_double_integral; 55 public
functions. Type I (order="yx") and type II (order="xy") regions use a scalar
field of one x,y vector and scalar boundary functions. Both fixed rules reuse
vc_integrate unchanged, retaining complete outer and cached inner diagnostics.
Outer reversed bounds negate the signed result. Inner bounds must be ordered
at every sampled section; equal widths skip field evaluations. Equal outer
bounds skip all function evaluations, without claiming nearby integrability.

The combined error indicator adds outer refinement error to absolute finest
outer weights times inner error estimates. All slice tolerance flags are also
required. This is heuristic: aliasing can yield zero estimated error despite
nonzero actual error. Tests explicitly retain that counterexample. No Fubini,
integrability or region-topology certificate is inferred. Known singularities
and disconnected sections require justified decomposition. Nested adaptive
quadrature, polar integration and Phase IV remain subsequent work.

Graphics consume stored boundary sections only; no field/boundary evaluation
or quadrature is repeated. Physical x,y axes are preserved for either order.
Straight boundary segments approximate curved graphs. This is a domain view,
not a surface/volume plot or full rendering parity claim with legacy graphics.
The common menu adds the same triangle in both orders and a curved region;
two direct comparisons execute unchanged original integrate_double_xy with
32-cell Simpson grids, matching the new finest grids. Prior findings retained.

From vectorialcalculus.Rproj:
```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-double_type1"]])
print(project_review$plots[["phase3-double_type2"]])
print(project_review$plots[["phase3-double_curved"]])
```

Human visual/academic review, exact R 4.1/other OS and higher scalar Taylor
orders remain pending. All original functions and earlier engines preserved.


## Phase III block H: polar double integration (2026-11-04)

Added vc_polar_integrate and separate vc_plot_polar_integral: 57 public
functions. A Cartesian scalar field f(v) is evaluated at (r*cos(theta),
r*sin(theta)) and multiplied by the Jacobian r. The unchanged Cartesian
nested engine retains full inner/outer diagnostics and heuristic error
propagation. Angles are in radians; reversed angles negate the integral.
Sampled radii must be nonnegative and ordered; angular span may not exceed
2*pi, preventing repeated coverage. Caller justifies boundaries between nodes
and change-of-variables/integrability hypotheses. No automatic singularity
extension at r=0: sampled field values must remain finite.

Independent graphics transform stored sections only; polygon chords approximate
curved boundaries. Full annuli retain the inner hole using reversed inner
boundary traversal and an angular seam. No new field evaluations or quadrature.
The common menu adds disk, asymmetric sector and annulus examples (53 widgets).
Original polar source is unchanged and audited: its Simpson coefficient vectors
contain n+2 entries for n+1 nodes, triggering recycling warnings. A unit disk
with n_theta=n_r=4 returns 49*pi/36 instead of pi. This is a fifth explicit
finding, not copied behavior or an equality comparison. The existing 36 scalar
comparisons and 47-export map remain intact.

```r
r <- (function(v)1) |> vc_polar_integrate(c(0,2*pi),function(t)0,function(t)1)
r$estimate # pi
r |> vc_plot_polar_integral()
source("inst/examples/project-review.R")
print(project_review$plots[["phase3-polar_annulus"]])
```

Human visual/academic review, exact R 4.1/other OS and higher scalar Taylor
orders remain pending. Triple integration and adaptive nested quadrature are
subsequent work; Phase IV remains unauthorized. No original source modified.

## Phase III block I: Cartesian triple integration (2026-11-04)

vc_triple_integrate and separate vc_plot_triple_integral add two interfaces,
59 public functions total. The field accepts physical x,y,z; order is inner
to outer, any permutation of xyz. Middle bounds take the outer scalar; inner
bounds take one vector in outer,middle order. Default order zyx recovers the
original integrate_triple_general region. Explicit wrappers adapt its two-
argument inner-boundary functions. Unchanged vc_integrate and
vc_double_integrate engines retain full cached diagnostics at all three levels.
Absolute finest outer weights propagate double-slice error indicators; combined
errors remain heuristic. All slice flags also gate the reported tolerance.

Outer reversal negates the result. Sampled reversed middle/inner bounds are
rejected; equal widths skip deeper functions. Finite sampling never proves
Fubini hypotheses, integrability, correct boundary order between nodes or
region topology. Known singularities and disconnected fibers need justified
decomposition. Signed integrals are not necessarily geometric volumes.
Cost/storage grow cubically; defaults use eight initial cells per coordinate.
Cylindrical/spherical transformations and adaptive nested rules remain future
work. No Phase IV implementation is included.

Graphics transform stored inner fibers to physical x,y,z without re-evaluating
functions. They are not a watertight boundary or a full solid mesh. The optional
base projection recovers the original xy-domain representation for zyx and
labels the corresponding coordinates for other orders. It includes degenerate
fibers, so it is not a certified projection of positive-volume support. Straight
segments approximate sampled boundary graphs. Human rendered QA remains open.

The common menu adds tetrahedron sections, its base projection and an asymmetric
box: 56 widgets / 38 numeric comparisons / 47-map / 5 retained findings. Two
comparisons execute unchanged original integrate_triple_general at matching
four-cell Simpson grids. Original code and previous engines remain unchanged.

```r
r <- (function(v)1) |> vc_triple_integrate(c(0,1),function(x)0,function(x)1-x,
  function(v)0,function(v)1-sum(v),n_outer=2,n_middle=2,n_inner=2)
r$estimate # 1/6
r |> vc_plot_triple_integral()
r |> vc_plot_triple_integral(view="projection")
```

Human visual/academic review, exact R 4.1/other OS and higher scalar Taylor
orders remain pending. This block does not declare Phase III complete.

## Phase III block J: cylindrical triple integration (2026-11-04)

vc_cylindrical_integrate and vc_plot_cylindrical_integral add two interfaces:
61 public functions. The field accepts physical Cartesian x,y,z. Engine
coordinates are theta,r,z, with radians and height functions taking one vector
in theta,r order. Jacobian r is applied explicitly; unchanged triple, double
and scalar quadrature engines retain full diagnostics and heuristic errors.
Nonnegative sampled radii and an angular span at most 2*pi avoid negative
radius and repeated angular coverage. Angular reversal changes sign. All
sampled fields must be finite, including the axis; no singularity extension.
Caller justifies bounds between samples and change-of-variables/integrability.

Stored vertical fibers are mapped to Cartesian space. Optional base views use
the polar-domain renderer, preserving annular holes. Degenerate height fibers
remain in the base envelope; it is not a certified positive-volume-support
projection. No function reevaluation or quadrature in graphics. Fibers are not
a watertight mesh or full parity with original face/wireframe rendering.

The common review adds cylinder, variable-height cup and annular-base views:
59 widgets / 40 scalar comparisons / 47-map / 5 retained findings. Two direct
comparisons execute unchanged solid_cylindrical3d adaptive volume calculations
for a cylinder and variable-height cup. Its automatic bound swapping is not
copied: sampled reversed bounds remain errors. Old source remains intact.

```r
r <- (function(v)1) |> vc_cylindrical_integrate(c(0,2*pi),function(t)0,
  function(t)1,function(v)0,function(v)2,n_outer=4,n_middle=2,n_inner=2)
r$estimate # 2*pi
r |> vc_plot_cylindrical_integral()
r |> vc_plot_cylindrical_integral(view="projection")
```

One consolidated human visual/academic review remains scheduled at the end of
development; all earlier pending items stay open. Exact R 4.1/other OS and
higher scalar Taylor checks remain pending. Spherical coordinates and adaptive
nested quadrature are subsequent work. No Phase IV or publication.

## Phase III block K: spherical triple integration (2026-11-04)

vc_spherical_integrate and vc_plot_spherical_integral add two interfaces:
63 public functions. Explicit convention: theta is azimuth, phi is polar angle
from positive z, all angles radians. Engine coordinates theta,phi,rho map to
(rho*sin(phi)*cos(theta),rho*sin(phi)*sin(theta),rho*cos(phi)); Jacobian is
rho^2*sin(phi). Exact phi endpoints 0/pi have zero transverse sine. Fields
always receive physical x,y,z in one vector. Polar bounds depend on theta;
radial bounds receive one theta,phi vector. The unchanged triple/double/scalar
engines retain all diagnostics and heuristic error indicators.

Azimuth span is at most 2*pi, with reversal changing sign. Sampled polar angles
must lie in [0,pi], and radii must be nonnegative and ordered. Equal widths
skip deeper functions. Caller justifies ordering between nodes, integrability
and change-of-variables hypotheses. Finite fields are required at every sampled
point, even at zero Jacobian; no automatic origin/pole singularity extension.
Finite sampling and tolerance flags do not certify the integral. Default polar
resolution is 16 initial cells because sin(phi) requires numerical quadrature.
Intermediate nonfinite Jacobians/weighted fields are errors, not hidden zeros.

Independent graphics use stored radial endpoints only, transformed to physical
x,y,z, without new evaluations or quadrature. Shell fibers preserve the empty
core. Coincident pole fibers can overlap; no watertight boundary mesh is claimed.
Common review adds sphere, upper-hemisphere z moment and shell: 62 widgets /
40 retained original/new numerical comparisons / 47-map / 5 retained findings.
Audit correction (2026-11-04): solid_spherical3d DOES exist in the original
47 exports, with volume and surface representations. Block K used analytical
references; direct original comparisons were omitted then and added in the
separate Phase III audit. Original shell-surface graphics remain unrecovered. All original source and previous engines remain unchanged.

```r
r <- (function(v)1) |> vc_spherical_integrate(c(0,2*pi),function(t)0,
  function(t)pi,function(v)0,function(v)1,n_outer=2,n_middle=16,n_inner=2)
r$estimate # approximately 4*pi/3
r |> vc_plot_spherical_integral()
```

ONE consolidated human visual/academic review remains scheduled at the end,
with all prior pending items. Exact R 4.1/other OS, higher scalar Taylor and
adaptive nested quadrature remain pending. Phase III is not declared complete;
its inventory needs a separate audit before closure. No Phase IV or publication.

## Phase III block L: implicit related rates (2026-11-04)

vc_related_rates and vc_plot_related_rates add two APIs, 65 public functions.
The scalar constraint g takes one coordinate vector; rates follow point order,
with NA for missing entries. The unchanged vc_gradient result is retained.
Caller-declared total differentiability, feasibility, all raw gradient flags,
a denominator margin and computed residual gate a solved rate. A numerical
candidate is separate from an accepted estimate; unresolved rates remain NA.
The margin combines a user scale factor and empirical derivative refinement/
side differences. The rate indicator propagates those empirical differences,
not rigorous errors. Input-rate uncertainty is not modeled. Scale/offset and
conservative zero-partial flags can require informed step/tolerance choices.

One missing rate uses the implicit first-order chain rule. Multiple missing
rates stay underdetermined; a numerically zero coefficient with nonzero known
contribution yields first_order_inconsistent evidence. Small nonzero coefficients
are denominator_unresolved, not declared zero. Fully supplied rates can be
assessed without division. These are conditional local diagnostics, never
existence/nonexistence proofs for a differentiable path. Stable coordinate
partials cannot prove total differentiability; a counterexample is tested.
Time dependence uses an explicit time coordinate with supplied rate one.

Separate 2D graphics reuse stored gradient/velocity values and sample only the
constraint field for contours. Unresolved velocities are omitted. Segments are
local vectors, not integrated paths; no complete constraint-curve claim.
The shared menu adds ladder, explicit-time and denominator-unresolved examples:
65 widgets / 42 scalar comparisons / 47-map / 5 retained findings. Two numeric
comparisons execute unchanged original related_rates_grad. Missing-rate NA
replaces the redundant solve_for interface; no silent name/signature remapping.

```r
g <- function(v)sum(v^2)-25
r <- g |> vc_related_rates(c(x=4,y=3),c(-1,NA),assume_differentiable=TRUE)
r$estimate # approximately 4/3
r |> vc_plot_related_rates(g=g,vector_scale=.2)
```

Heritage coverage advances to 19 of 47 cores recovered, 6 partial, 22 without
core replacement; within Phase III, 14 core / 6 partial / 2 missing. The two
missing cores are double Riemann sums and prisms. Regions/solid faces and
stationary 3D surfaces remain partial recovery work. ONE final consolidated
human review stays pending; exact R 4.1/other OS and prior higher scalar Taylor
items remain open. No Phase IV or publication.

## Phase III block M: double Riemann partitions and prisms (2026-11-04)

Four new APIs: vc_partition2d, vc_riemann2d, vc_riemann2d_convergence and
vc_plot_riemann2d; 69 public functions. Scalar partitions are reused unchanged
for regular/custom product grids; results retain cell indices, widths, area,
diameter mesh, actual sample tables, values and signed contributions. Rules:
midpoint, lower_left, upper_right, sample_min, sample_max and sample_mean.
Statistics sample a finite regular grid in each cell (sample_n=1: corners).
They are not true cell extrema or certified Darboux bounds; a missed-interior-
maximum counterexample is regression-tested. Means have no single tag and
store NA tag coordinates. Refinement retains all results and optional analytical
errors, without claiming a limit or integrability proof.

Optional nonrectangular y-boundaries define an explicitly sampled domain
indicator on a user-supplied bounding box. Outside values are zero without
calling f; sampled ordering and box coverage are checked. Full rectangular cell
areas remain: boundary prisms approximate the zero extension, not exact clipped
pieces or a certified region enclosure. inside_fraction is a sample-count
fraction, never a geometric area fraction. Caller justifies boundary behavior
between samples and Riemann integrability of the zero extension. Reversed or
out-of-box sampled boundaries are rejected; no silent boundary sorting.

Independent graphics consume stored signed heights only, with explicit zero
baseline and triangular faces. Negative prisms contribute negatively. No field
reevaluation or quadrature in the view. Styles, surface overlay and exact legacy
clipping algorithms are not claimed as duplicated. Nonrectangular treatment is
an explicit alternative rather than copying endpoint-intersection clipping.

Common menu adds asymmetric rectangle, signed heights and indicator-region
views: 68 widgets / 48 scalar comparisons / 47-map / 5 retained findings.
Six direct original comparisons cover riemann_sum_2d_plot corner/midpoint sums
and riemann_prisms3d sampled min/max/mean on the same rectangle. Existing
quadrature engines, originals and all earlier implementation files untouched.

```r
r <- (function(v)v[1]-2*v[2]) |> vc_riemann2d(c(0,2),c(0,1),nx=4,ny=4)
r$table
r |> vc_plot_riemann2d()
vc_riemann2d_convergence(function(v)sum(v^2),c(0,1),c(0,1),reference=2/3)$table
```

Coverage now 21 of 47 original cores recovered, 6 partial, 20 unrecovered
(all Phase IV). Phase III: 16 core / 6 partial / 0 missing core operations.
This is NOT complete parity or Phase III closure: standalone region grids,
thin patches, solid faces/surfaces and stationary 3D surface remain pending.
ONE final human visual/academic review, exact R 4.1/other OS, higher scalar
Taylor and adaptive nested quadrature remain open. No Phase IV or publication.

## Phase III block N: standalone planar regions and plates (2026-11-04)

vc_region and vc_plot_region add two public APIs, 71 total. Independent sampling
reuses vc_partition unchanged, including custom breaks. Sections retain exact
sampled lower/upper values; the grid has u rows/x columns, finite stored x,y,
and explicit strip data. n_u counts subdivisions (n_u+1 rows), not old n_u
point counts. Boundaries must be ordered at sampled x; they are not silently
swapped. Equal heights are retained as degenerate sections. A single graph
interval per x is supported; disconnected sections need decomposition.

Views consume stored data only. 2D reuses the accepted sampled-domain renderer;
3D maps the grid to a plane_z chosen independently of calculation. This is a
zero-thickness plate, not scalar-field height, volume or area computation.
Optional stored sections form the 3D strip grid. Linear/bilinear interpolation
is not exact curved geometry, nor a between-node ordering/topology proof.
A crossing missed between sampled endpoints is regression-tested. Boundary
errors, unrepresentable widths and nonfinite coordinates fail explicitly.

Common review adds triangle, curved plate at z=2 and custom-strip domain:
71 widgets / 52 scalar comparisons / 47-map / 5 retained findings. Four direct
comparisons execute unchanged xy_region and region_xyz0 boundary/partition
outputs at matched sample counts. 3D x/y matrix orientation, constant display
height, signed display height and grid on/off behavior are tested separately.
Original style arguments/aliases are not copied wholesale; no human visual
parity certification. Previous implementation files and originals unchanged.

```r
r <- vc_region(function(x)x^2,sqrt,c(0,1),n=12,n_u=8)
r$sections
r |> vc_plot_region()
r |> vc_plot_region(view="3d",plane_z=2)
```

Coverage: 23 of 47 original cores recovered, 4 partial, 20 Phase IV unrecovered.
Phase III: 18 core / 4 partial / 0 missing operations. Region/plate heritage
xy_region and region_xyz0 now have their core recovered. Remaining partials:
critical_points_2d 3D surface, and Cartesian/cylindrical/spherical solid face
or surface representations. Phase III is NOT closed. ONE consolidated final
human review remains pending, with exact R 4.1/other OS, prior higher scalar
Taylor and adaptive nested quadrature. No Phase IV or publication.

## Phase III block O: Cartesian solid faces (2026-11-04)

vc_solid_cartesian and vc_plot_solid_cartesian add two APIs, 73 total. Sampling
reuses vc_region unchanged for the base grid. Bottom/top scalar functions take
one x,y vector; finite ordered heights are checked at base nodes. Faces x_min,
x_max,y_lower,y_upper,z_lower,z_upper retain explicit x/y/z matrices and exact
shared sampled endpoints. Different face grids have their own parameter axes;
no global transpose convention is imposed incorrectly. Degenerate sections and
heights remain present. Custom x partitions are supported through vc_region.
No volume/area, normals or internal slices are calculated by geometry sampling.

Independent Plotly rendering supports faces, wireframe or both, named face
selection, opacity and wire stride. Wire rows/columns retain the final endpoint
even with a stride larger than the grid. No boundary reevaluation or quadrature
in graphics. Interpolation can miss between-node crossings/folds; shared sampled
seams do not prove exact closure, manifold structure or valid orientation.
No arbitrary disconnected sections or certified watertight mesh claimed.
Original solid_xyz3d slice arguments are reserved/ignored; no inactive slice
arguments or hidden bound swapping are copied into the new API.

The common review adds box faces+wire, wedge faces and curved-boundary wire:
74 widgets / 56 scalar comparisons / 47-map / 5 retained findings. Two original
solid_xyz3d grid-volume results are compared with unchanged vc_triple_integrate
using a unit field. Two scalar face-coordinate comparisons and full upper-face
x/y/z array equality assertions connect the original sampled geometry at matched
point counts. These are programmatic comparisons, not human rendered parity.
Old point counts map to new subdivisions+1. Styling controls are not identical.

```r
s <- vc_solid_cartesian(function(x)0,function(x)1,function(v)0,function(v)2,
  c(0,3),n=2,n_u=2,n_v=3)
s$faces
s |> vc_plot_solid_cartesian(mode="both")
```

Coverage: 24 of 47 original cores recovered, 3 partial, 20 Phase IV unrecovered.
Phase III: 19 core / 3 partial / 0 missing core operations. Remaining partials:
cylindrical/spherical solid surfaces and the stationary 3D surface. Phase III
is not closed. ONE consolidated human review stays pending, with exact R 4.1/
other OS, higher scalar Taylor and adaptive nested quadrature. No Phase IV or
publication. All previously accepted implementation files/originals preserved.

## Phase III block P: cylindrical solid surfaces (2026-11-05)

vc_solid_cylindrical and vc_plot_solid_cylindrical add two APIs, 75 total.
Unchanged vc_solid_cartesian samples the theta,r,z parameter solid; stored
patches map to physical x=r*cos(theta), y=r*sin(theta), z=z. Height functions
take one theta,r vector. Ordered nonnegative radii and increasing angular span
at most 2*pi are checked at samples. Custom theta partitions reuse vc_partition.
No area, volume, derivatives or normals are calculated by geometry sampling.
The full unchanged parameter result remains available alongside physical faces.

Physical patch names: theta_min,theta_max,radial_inner,radial_outer,z_lower,
z_upper. The renderer reuses vc_plot_solid_cartesian unchanged with a stored-
face view; supports surface/wire/both, named selection, opacity and stride.
No function reevaluation or integration in plotting. Axis patches can collapse.
Angular cut patches remain stored even on a full turn: coincident cuts are not
necessarily exterior surfaces. No periodicity is inferred from interval width;
nonperiodic radius/height endpoints may describe distinct seam sections. Caller
selects exterior-looking patches for display. Roundoff may separate coincident
trigonometric endpoints. No exact closure/manifold/outward orientation certified.
Full_turn is metadata for exact numeric span equality, not a seam test.

The common menu adds variable-bound sector, annulus exterior patches and cup
wireframe: 77 widgets / 60 scalar comparisons / 47-map / 5 retained findings.
Four direct original solid_cylindrical3d geometry comparisons and complete
six-face x/y/z array assertions use matched sample counts. Original theta-face
arrays use u rows/v columns; their explicit transpose is a parameter-layout
conversion, not an asserted original defect. Earlier volume comparisons remain.
These are programmatic geometry checks, not human rendered parity.

```r
s <- vc_solid_cylindrical(function(t)1,function(t)2,function(v)0,function(v)1,
  c(0,2*pi),n=20,n_u=3,n_v=3)
s |> vc_plot_solid_cylindrical(faces=c("radial_inner","radial_outer","z_lower","z_upper"))
```

Coverage now 25 of 47 original cores recovered, 2 partial, 20 Phase IV pending.
Phase III: 20 core / 2 partial / 0 missing core operations. Remaining partials:
spherical solid surfaces and stationary 3D surface. Phase III is not closed.
ONE consolidated final human review remains pending. Exact R 4.1/other OS,
higher scalar Taylor and adaptive nested quadrature remain open. Green/Stokes/
divergence-theorem modules are outside original-function recovery and remain
unimplemented Phase IV scope; no Phase IV authorization is inferred here.
No publication or original-source changes; previous implementation preserved.

## Phase III block Q: spherical solid surfaces (2026-11-05)

vc_solid_spherical and vc_plot_solid_spherical add two APIs, 77 total.
Unchanged Cartesian parameter sampling builds theta,phi,rho patches; unchanged
accepted spherical mapping supplies physical x,y,z, with exact zero transverse
sine at phi endpoints zero/pi. Phi is polar angle from positive z, theta
azimuth, all radians. Ordered sampled phi in the closed zero-to-pi range,
nonnegative ordered radii and at most one increasing azimuth turn are required.
Custom theta partitions and theta-dependent polar limits are supported.
No volume, area, normals, derivative or quadrature in geometric sampling.

Physical pieces: theta_min,theta_max,polar_lower,polar_upper,radial_inner,
radial_outer. Default renderer shows inner/outer radial shells, preserving
empty cores; all cuts are explicitly selectable using the unchanged Cartesian
face/wire renderer. No boundary reevaluation or integration in graphics.
A ball's inner shell collapses to the origin; polar pieces can collapse to
axis segments. Angular cuts may coincide and need not be exterior surfaces.
Periodicity/pole consistency are not inferred from angular ranges. Nodal
ordering/shared samples cannot certify between-node topology, exact closure,
outward orientation or watertight manifold. Styles are not full legacy parity.

Common export: 80 widgets / 64 scalar comparisons / 47-map / 5 retained findings.
New views: full shell faces+wire, ball outer shell and a restricted angular
sector with cuts. Four direct solid_spherical3d coordinate comparisons and full
inner/outer x/y/z array assertions use matching phi-row/theta-column grids.
Original tiny sine-at-pi noise is compared within explicit tolerance against
new exact endpoint-pole sine; no mathematical defect is asserted. Prior audit
volume comparisons remain separate evidence, with their raw tolerance flags.
The previous missing-spherical-heritage claim remains explicitly corrected.

```r
s <- vc_solid_spherical(function(t)0,function(t)pi,function(v)1,function(v)2,
  c(0,2*pi),n=16,n_u=12,n_v=3)
s |> vc_plot_solid_spherical(mode="both")
```

Coverage: 26 of 47 original cores recovered, 1 partial, 20 Phase IV unrecovered.
Phase III: 21 core / 1 partial / 0 missing core operations. Remaining partial:
critical_points_2d stationary 3D surface. Phase III is not closed. ONE final
consolidated human review stays pending, with exact R 4.1/other OS, higher
scalar Taylor and adaptive nested quadrature. Green/Stokes/divergence-theorem
modules remain unimplemented Phase IV scope, outside original-47 percentages.
No Phase IV authorization, publication or original implementation changes.

## Phase III block R: stationary-candidate 3D graph (2026-11-05)

vc_plot_stationary_surface adds one independent view, 78 public functions total.
Stored vc_stationary_points candidates/labels/heights/residuals are reused;
no optimizer, derivative or Hessian is rerun by this view. The scalar graph
has y rows/x columns and preserves unavailable values as gaps. Candidate field
values are checked; labels and reasons remain conditional. Degenerate cases
stay inconclusive. Graph interpolation does not prove smoothness, complete
root enumeration or exact geometry. Objective history remains in the accepted
2D playback API; no connecting 3D curve is asserted as an optimizer/path flow.

Common menu adds minimum, saddle and degenerate surfaces: 83 widgets / 66
scalar comparisons / 47-map / 5 retained findings. Original critical_points_2d
is run unchanged with one deterministic grid start and zero random starts in
a review-only comparison; RNG state is restored even if the legacy call fails.
Two scalar asymmetric-grid heights and the complete original/new graph matrix
are compared. This does not endorse original automatic/random starts or flat
classification. Runtime geometry checks do not replace human rendering review.

```r
f <- function(v)v[1]^2+2*v[2]^2
r <- vc_stationary_points(f,c(.1,.2),assume_c2=TRUE,warn=FALSE)
r |> vc_plot_stationary_surface(f=f)
```

Original coverage now 27 of 47 cores recovered, 0 partial, 20 Phase IV pending.
All 22 original Phase III cores have recovered routes. This is implementation
coverage, not exhaustive style/argument parity, a full syllabus certificate,
human approval or permission to start Phase IV. A final inventory reconciliation
is still needed before declaring Phase III functionally closed. ONE consolidated
human review remains pending at end of development, with exact R 4.1/other OS,
higher scalar Taylor and adaptive nested quadrature still open. Green, Stokes
and divergence-theorem modules remain unimplemented Phase IV scope outside
original-47 recovery percentages. No publication; prior engines unchanged.
