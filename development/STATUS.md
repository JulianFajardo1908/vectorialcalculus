# Current development status

## Version 3.0 object API (in progress)

The 2.0 functions are now an internal engine (`.vc2_*`, unexported, math and
tests unchanged). The public API is being rebuilt in five stages around S3
objects that chain with `|>` (design: the "Propuesta de API" document).

- Stage 1 (PR #8): vc_scalar_field, vc_vector_field, vc_curve, vc_surface,
  vc_control, nine region constructors with vc_contains/vc_measure/
  vc_boundary, vector helpers and vc_evaluate.
- Stage 2: vc_partial, vc_derivative, vc_gradient, vc_directional,
  vc_hessian, vc_laplacian, vc_jacobian, vc_divergence, vc_curl, the
  vc_result class (print, summary, as.data.frame, as_tibble, vc_value,
  vc_steps). Single-expression fields are differentiated exactly with
  stats::D(); everything else uses the 2.0 finite-difference engine, with
  one-sided stencils at domain borders.
- Stage 3: vc_arc_length, vc_curvature, vc_torsion, vc_frenet, vc_norm on
  curves/fields, vc_integral over all regions and surfaces, vc_line_integral,
  vc_flux, vc_green (composed: boundary line integral + curl double
  integral), vc_stokes and vc_gauss (2.0 theorem engines; Gauss on boxes only).
- Stage 4: teaching operations of calculus 1 and 2 on the same objects:
  vc_limit, vc_secant, vc_taylor (any order in one variable when exact,
  coefficients shown as fractions), vc_tangent_plane, vc_linearize,
  vc_newton (equations and square systems), vc_critical_points (interval or
  box), vc_concavity, vc_lagrange (reduced Hessian redone with exact
  Hessians when f and g are expressions), vc_related_rates, vc_riemann (1D
  and 2D, refinement tables), vc_accumulate (accumulation field or check of
  the fundamental theorem) and vc_integral(method =) to compare rules.
  Smoothness hypotheses: assume_c2 / assume_differentiable = NULL means TRUE
  for single-expression fields and FALSE otherwise.
- Stage 5: vc_graph_surface, vc_revolve (volume via vc_measure, area via
  vc_surface_area), vc_ruled_surface, vc_surface_area, vc_is_conservative
  (curl at samples; simple connectivity is the caller's hypothesis),
  vc_potential (segment line integrals), vc_streamline (RK4, returned as a
  spline curve), vc_osculating, vc_latex and vc_as_json (no dependency).
  Derived surfaces use fixed-step central differences for s_u, s_v.
- Stage 6: plot() methods (plotly, editable) for every object, region,
  solid and result; results dispatch on the 2.0 engine result type to the
  2.0 plots, steps = TRUE animates; vc_add_* layers, vc_theme, autoplot.
  The 2.0 riemann2d palette warning was fixed in the plot review below.
- Stage 7: 47 deprecated 1.0.5 wrappers (R/api-legacy.R), new README
  (2.0 README archived in development/README-2.0.md), vignettes
  differential-calculus, integral-calculus, vector-calculus; exact Newton
  path for vc_critical_points on expressions.
- Plot review (2026-12-22, automated): 55 example plots rendered headless and
  inspected. Fixes, graphics only (no engine math touched): common finish
  (.vc3_finish) with left title and grey caveat subtitle, side legend
  without duplicates, constrain = "domain" on equal axes, compressed 3D
  aspect when one axis dominates; own pictures for triple/cylindrical/
  spherical integrals (the solid), work along a curve (field arrows) and
  Gauss (box + outward normals); readable point labels; gradient arrow kept
  in view; region solids with edges; the 2.0 riemann2d prism colors fixed
  (facecolor instead of a palette mapping, which also removes the
  RColorBrewer warning). Default 1D window now [-3, 3]. Newton 1D, limit, concavity and 1D critical points
  redrawn as single panels (no 2.0 two-panel layout). Derivatives now stop
  where the function itself is not finite (exact derivatives ignored that).
  Gallery: https://claude.ai/artifact/8y2FFdqVLZHPzP7uQxMSM1 (human visual
  review still pending).
- Animations (2026-12-22, Julian's request): steps = TRUE or a number of
  steps, speed; new animations in R/api-animate.R (Taylor, limit, sliding
  tangent, arc length, work, Frenet/osculating, particles 2D/3D, gradient
  over level curves, divergence ring, curl paddle wheel). Graphics only;
  particle paths use a fixed-step RK4 for display. Second batch proposed and
  not chosen yet: Fubini slices, rotating directional derivative, Lagrange
  level curves, tangent plane zoom, Green/Stokes boundary circulation.
- Pending before CRAN (needs the maintainer): version number (3.0.0),
  the one consolidated human review (plots included), R CMD check on
  Windows/macOS and R 4.1, the fate of the 2.0.0 CRAN submission, and
  whether AGENTS.md, development/ and project-review/ move to an archive
  branch as the design proposes.
  The single human review (all plots included) stays pending until the end.

## Phase IV J: Gauss divergence theorem

vc_gauss compares the six outward face fluxes on an axis-aligned box
with the integral of divergence through the volume. It stores signed
face contributions, outward normals, the discrepancy and the quadrature
results separately from numerical divergence sensitivity. Caller-supplied
divergence is supported. vc_plot_gauss displays the stored comparison,
the box and outward normals. The unit cube with the identity field gives
3 on both sides. An asymmetric shifted box verifies every face sign.

The package has 107 public exports. All 47 original cores and the three
additional theorem modules (Green, Stokes and Gauss) are implemented.
The common review has 98 widgets, 110 legacy comparisons, 47 original
entries and eight findings. The one consolidated human review, exact R
4.1 and other operating systems remain pending.

Source and installed regressions each passed 2,399 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
123-page manual. All 107 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 122 base/recommended smoke checks.

Records are in gauss-J-build.log, gauss-J-check.log, gauss-J-tests.csv
and gauss-J-manual-validation.txt.

## Phase IV I: Stokes theorem

vc_stokes compares the circulation of the oriented boundary of one
rectangular parameter patch and the flux of the Cartesian curl through
that patch. Reversing orientation reverses both signs. Surface Jacobians
and curl can be supplied or estimated, with separate surface, boundary
and curl sensitivity. The comparison records the discrepancy, tolerance
and summed quadrature indicators under caller-supplied hypotheses.

vc_plot_stokes displays the stored estimates and boundary direction on a
matching surface sample. On the curved paraboloid patch both integrals
give 40/3. The common review has 97 widgets, 110 legacy comparisons,
47 original entries and eight findings.

The package has 105 public exports and all 47 original cores recovered.
Green and Stokes are complete. The divergence theorem is next.

Source and installed regressions each passed 2,372 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
121-page manual. All 105 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 120 base/recommended smoke checks.
Exact R 4.1, other operating systems and the consolidated human review
remain pending.

Records are in stokes-I-build.log, stokes-I-check.log, stokes-I-tests.csv
and stokes-I-manual-validation.txt.

## Phase IV H: Green circulation theorem

vc_green assembles the boundary of a Cartesian strip from its two
graphs and vertical edges. It compares oriented boundary work with
the signed integral of dQ/dx minus dP/dy. Numerical or supplied
derivatives are supported. The discrepancy, comparison tolerance,
quadrature indicators and derivative sensitivity are separate.
Clockwise traversal reverses both signed integrals. Agreement is
numerical evidence under caller-supplied hypotheses.

vc_plot_green shows the stored estimates and orientation arrows on
a matching region sample. The curved strip example gives 0.5 on
both sides. The review has 96 widgets, 110 legacy comparisons,
47 original entries and eight findings.

The package has 103 public exports and all 47 original cores recovered.
Green is the first additional theorem module. Stokes and Gauss follow.

Source and installed regressions each passed 2,347 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
119-page manual. All 103 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 118 base/recommended smoke checks.
Exact R 4.1, other operating systems and the consolidated human review
remain pending.

Records are in green-H-build.log, green-H-check.log, green-H-tests.csv
and green-H-manual-validation.txt.

## Phase IV G: Surface integration (2026-11-09)

The surface APIs sample rectangular parameter patches and cylindrical
surfaces generated by parallel rulings. Nested fixed quadrature and
Jacobian derivatives recover parametric area, signed scalar graph
integration and oriented flux. Graph up/down and parameterized
forward/reverse orientations are explicit. Derivative sensitivity is
recorded separately from quadrature diagnostics.

The review has 95 widgets, 110 comparisons, 47 original entries and
eight findings. Six new comparisons cover the three ruled coordinates,
signed graph density, graph flux and affine parametric area. The full
legacy ruled matrices also agree. The common menu shows a ruled surface
and a graph patch.

All 47 original cores are recovered. The package has 101 public exports.
Green, Stokes and divergence theorem modules are additional work. The
single consolidated human review, exact R 4.1 and other systems remain open.

Source and installed regressions each passed 2,319 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
117-page manual. All 101 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 116 base/recommended smoke checks.

Records are in surface-integrals-G-build.log, surface-integrals-G-check.log,
surface-integrals-G-tests.csv and surface-integrals-G-manual-validation.txt.

## Phase IV F: Line integrals (2026-11-09)

vc_line_integral integrates signed scalar densities against arc length or
vector work against the oriented curve derivative in two or three dimensions.
It accepts supplied velocity or uses the numerical Jacobian and retains
separate derivative and quadrature diagnostics. The scalar estimate is
invariant under traversal reversal and work changes sign. The stored view
shows the sampled path and the signed scalar curtain in the plane.

The review has 93 widgets, 104 numerical comparisons, 47 original entries
and eight findings. Three new comparisons recover the scalar planar,
planar work and spatial work operations. The original spatial routine
drops the last interval for an even sample count. The reconstruction
integrates the entire interval.

The package has 96 public exports and 44 of 47 original cores recovered
(93.6 percent). The three surface integration cores follow. The additional
Green, Stokes and divergence theorem modules remain pending.

Source and installed regressions each passed 2,288 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
113-page manual. All 96 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 113 base/recommended smoke checks.
Exact R 4.1, other operating systems and the consolidated human review
remain pending.

Records are in line-integrals-F-build.log, line-integrals-F-check.log,
line-integrals-F-tests.csv and line-integrals-F-manual-validation.txt.

## Phase IV E: Spatial vector fields (2026-11-08)

The field sampler reuses the nested Cartesian grid and stores physical
vectors and magnitudes. Plotting uses stored arrows with proportional
lengths and can overlay stored trajectories. Divergence and Cartesian
curl reuse the Jacobian, retain its refinements and report sensitivity
for the entries involved. Fixed-step RK4 traces autonomous streamlines
or explicit time-dependent pathlines, with forward or backward times.
No adaptive error estimate or boundary event handling is provided.

The review includes a rotating field and streamline. Four new comparisons
match the original grid, trajectory, divergence and curl, with the entire
grid and trajectory also checked. The review has 91 widgets, 101 numerical
comparisons, 47 original entries and seven findings.

There are 94 public exports and 41 of 47 original cores recovered
(87.2 percent). The six original line and surface integration cores follow.
Green, Stokes and divergence theorem modules remain additional scope.

Source and installed regressions each passed 2,265 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
110-page manual. All 94 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 111 base/recommended smoke checks.
Exact R 4.1, other operating systems and the consolidated human review
remain pending.

Records are in vector-fields-E-build.log, vector-fields-E-check.log,
vector-fields-E-tests.csv and vector-fields-E-manual-validation.txt.

## Phase IV D: Osculating circles and ribbons

The four new exports separate circle and ribbon sampling from rendering.
Circle rings pass through the sampled point and use the principal normal
for the center. Plots can show rings, disks and radii. Ribbon matrices
sample fractions of the radius toward each center. Reversed parameters
reverse the columns. Undefined sections leave gaps and the stored curve
retains its samples. Curvature computation is shared with the previous
block and requires no third derivative for these geometries.

The review has 90 widgets, 97 comparisons, 47 original entries and seven
findings. The helix disks and the inflection ribbon are in the common
menu. Seven new comparisons cover the legacy parabola radius, center
and ribbon grid, with full coordinate matrices also verified. One new
finding records the original loss of the curve point at an inflection.

There are 89 public exports. The spatial curve block covers all 10 of
its original cores and total legacy coverage is 37 of 47 (78.7 percent).
Vector fields follow. The additional Green, Stokes and divergence theorem
modules remain pending.

Source and installed regressions each passed 2,232 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
107-page manual. All 89 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 108 base/recommended smoke checks.
All prior R files except the shared curvature extraction are byte-identical.
Exact R 4.1, other operating systems and the one consolidated human review
remain pending.

Records are in vector-curves-D-build.log, vector-curves-D-check.log,
vector-curves-D-tests.csv and vector-curves-D-manual-validation.txt.

## Phase IV C: Curvature and signed torsion

vc_curvature_torsion reuses the Frenet derivatives and evaluates a supplied
third derivative or direct central divided differences at three scales.
It records separate statuses for curvature and torsion. The scalar display
reuses stored samples and the stored frame. In the shared menu the helix
gives curvature 0.8 and signed torsion 0.4. On (t,t^2/2,t^3/6) at zero, the
original and rebuilt curvature agree and torsion is -1 in the original
versus the analytical +1 in the reconstruction. The sign difference is
recorded as a legacy finding.

The review has 88 widgets, 90 numerical comparisons, 47 original entries
and six findings. The package has 85 public exports. Original coverage is
35 of 47 cores (74.5 percent), including 8 of the 20 Phase IV cores.
Osculating geometry is next. The additional Green, Stokes and divergence
theorem modules remain pending.

Source and installed regressions each passed 2,176 expectations.
R CMD check reported zero errors, warnings and notes, including the checked
102-page manual. All 85 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 104 base/recommended smoke checks.
The 47 R files from the preceding archive are byte-identical.
Exact R 4.1, other operating systems and the one consolidated human review
remain pending.

Records are in vector-curves-C-build.log, vector-curves-C-check.log,
vector-curves-C-tests.csv and vector-curves-C-manual-validation.txt.

## Phase IV B: Frenet directions (2026-11-06)

vc_frenet_frame computes the right-handed unit tangent, principal normal
and binormal at one parameter using independent supplied derivatives or
the numerical Jacobian and direct second differences. The result records
the derivatives and heuristic diagnostics. Zero speed leaves the whole
frame unavailable. Unresolved curvature leaves the tangent when velocity
is resolved. vc_plot_frenet_frame renders available selected directions on
stored curve samples. The common review includes a full helix frame and a
straight line with only the tangent.

The review has 87 widgets, 89 numerical comparisons, 47 original entries
and five findings. Eighteen new comparisons cover all direction components
from tangent3d, normal3d, binormal3d and frenet_frame3d on a parabola.
There are 83 public exports and 34 of 47 original cores recovered
(72.3 percent). Phase IV has recovered 7 of its 20 original cores.
Scalar curvature, torsion, osculating geometry and the additional Green,
Stokes and divergence theorem modules remain pending.

Source and installed regressions each passed 2,133 expectations. R CMD
check reported zero errors, warnings and notes, including the checked
100-page manual. All 83 exports appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 102 base/recommended smoke checks.
The 46 R files from the preceding archive are byte-identical.
Exact R 4.1, other operating systems and the one consolidated human review
remain pending.

Records are in vector-curves-B-build.log, vector-curves-B-check.log,
vector-curves-B-tests.csv and vector-curves-B-manual-validation.txt.

## Phase IV A — Spatial parametric curves (2026-11-05)

The first Phase IV block recovers curve_sample3d, plot_curve3d and arc_length3d
through vc_curve_sample, vc_plot_curve and vc_curve_length. A curve returns a
finite Cartesian three-vector at each scalar parameter. Samples preserve
traversal order and a degenerate interval stores one visible marker. Arc
length integrates speed over increasing bounds. An optional supplied
velocity is supported. Numerical velocity uses the existing Jacobian engine
and retains its diagnostics separately from quadrature. Central stencils may
sample beyond the interval or across known breaks. Caller-supplied velocity
and integration splits are available for piecewise smooth curves.

The common review includes forward and reversed helix views with five legacy
comparisons covering samples, plotted coordinates and arc length. The export
contains 85 widgets, 71 numerical comparisons, 47 legacy entries and five
findings. The original coverage is 30 of 47 cores (63.8 percent), with 17
legacy cores remaining in Phase IV. Green, Stokes and the divergence theorem
are additional modules outside that percentage. The next curve block covers
tangent and Frenet geometry. One end-of-development human review is pending.

Full source and installed regression each passed 2,085 expectations. R CMD
check on the built archive reported zero errors, warnings and notes and
produced the 98-page manual. All 81 names appear in its extracted text.
R 4.4.2, 4.5.0 and 4.6.1 each passed 98 base/recommended smoke checks.
Exact R 4.1 and other systems remain pending. All 45 previous R files
match the block R archive byte for byte. The curve package source, help,
tests, examples and README match the final checked archive.

Records are in vector-curves-A-build.log, vector-curves-A-check.log,
vector-curves-A-tests.csv and vector-curves-A-manual-validation.txt.

## Previous Phase III status

# Development status

## Phase III functional closure (2026-11-05)

Reconciled all 22 Phase III legacy entries across NAMESPACE, the coverage CSV,
CAPABILITIES and the shared review map. Each entry has a recovered core route
through current exports and a test file with passing expectations. Phase III
functional recovery is closed for the original inventory. The package has 78
public exports and covers 27 of the 47 original cores across Phases I–III.

The 160 source, help, test and example files match the checked block R archive
byte for byte. The archived baseline recorded 2,060 passing expectations in both
source and installed tests and a clean R CMD check including the PDF manual.
The review index links resolve locally and include 83 widgets, 66 comparisons,
47 legacy entries and five findings. The menu PDF matches the checked manual.
This reconciliation verified existing evidence and refreshed the audit records.
The recorded check results belong to the block R archive.

One consolidated human review remains scheduled for the end of development.
Exact R 4.1 and other operating systems remain open. Styling and argument
differences remain documented in the coverage CSV. Higher scalar Taylor orders
and adaptive nested quadrature remain separate extensions.

The Phase IV implementation is pending authorization. Its scope includes the
20 remaining legacy cores and the additional Green, Stokes and divergence
theorem modules. The theorem modules sit outside the original 47-function
coverage metric.

## Block R verification snapshot

# Current: Phase III block R - stationary-candidate 3D surface (2026-11-05)

Conditional user continuation followed a live account query confirming ordinary
included usage available; no extra credits purchased or quota resets applied.
Added vc_plot_stationary_surface, 78 public functions. Stored stationary_points
candidates, heights, conditional labels, residuals/reasons are displayed on a
sampled graph. No optimization, derivatives, Hessians or classification rerun
by the view. Matrix rows y/columns x; invalid samples stay gaps. Candidate field
values are checked. Inconclusive labels stay inconclusive. No smoothness,
complete root enumeration, path-flow or exact-geometry claim. Existing 2D
objective-evaluation playback remains unchanged.

Common export passed 83 widgets / 66 scalar comparisons / 47-map / 5 findings.
New views: minimum, saddle and degenerate/inconclusive graph. Original
critical_points_2d is executed unchanged with one deterministic grid start and
n_rand=0 in review only; RNG seed state is restored even on failure. Two scalar
asymmetric-grid heights and the full old/new surface matrix are compared.
Original random starts/flat-label behavior is not copied or endorsed.

Focused tests passed 20 expectations. Full source and installed-archive
regressions passed 2060 expectations, 0 failures/warnings/skips. Existing 95
base/recommended smoke checks plus all-R-file parsing passed on R 4.4.2, 4.5.0
and 4.6.1. The new Plotly view is tested with the contributed library on 4.6.1;
older-R smoke checks are not full contributed-library certifications or exact
R 4.1/other OS validation. Build succeeded; built-archive R CMD check
--no-build-vignettes INCLUDING PDF manual returned Status OK: 0 errors,
0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual 95 pages,
all 78 export names in extracted text; PDF refreshed in common menu.
Text coverage/compilation is not human rendered layout or interactive review.

All 44 prior R files byte-identical to block Q archive; archive R/man/tests and
inst/examples match current source. Tracked original diff against master empty;
branch rebuild-v2. No push, merge or publication. Coverage now 27 of 47 original
cores recovered / 0 partial / 20 Phase IV unrecovered. All 22 original Phase III
core routes implemented, subject to final reconciliation. No exhaustive style/
argument parity, syllabus certification or human approval implied. Phase III
is not declared closed by this module alone. ONE final consolidated human
review remains pending, with exact R 4.1/other OS, higher scalar Taylor and
adaptive nested quadrature. Green/Stokes/divergence-theorem modules remain
unimplemented Phase IV scope outside original-47 percentages; Phase IV remains
unauthorized. Initial test fixed comparison spacing before a negative literal
(which R otherwise parsed as assignment); no engine was altered.
Permanent records: multivariable-R-build.log, multivariable-R-check.log,
multivariable-R-tests.csv, multivariable-R-preservation.txt,
multivariable-R-manual-validation.txt.

## Historical block Q snapshot

# Current: Phase III block Q - spherical solid surfaces (2026-11-05)

User continuation authorizes vc_solid_spherical and vc_plot_solid_spherical;
77 public functions. Unchanged Cartesian parameter sampling builds theta,phi,
rho pieces; unchanged accepted spherical mapping gives physical x,y,z with
exact zero transverse sine at pole endpoints. Theta is azimuth, phi polar
angle from positive z, radians throughout. Ordered sampled phi in [0,pi],
nonnegative ordered radii and one increasing azimuth turn at most are required.
Custom theta partitions and theta-dependent polar limits are supported. No
area, volume, derivatives, normals or quadrature computed by geometry sampling.

Six patches retain theta cuts, polar cuts and radial inner/outer shells.
Default display selects radial shells; angular cuts are explicitly selectable.
Unchanged Cartesian face/wire renderer consumes stored data without boundary
reevaluation/integration. Shell cores stay empty. Ball inner shells collapse
to origin, polar patches may collapse to axis. No inferred periodicity or pole
consistency; cuts need not be exterior boundary. Nodal ordering/shared endpoints
cannot certify between-node topology, exact closure, outward orientation or
watertight manifold. No exhaustive original styling parity is claimed.

Common export passed 80 widgets / 64 scalar comparisons / 47-map / 5 findings.
Views: shell faces+wire, ball outer shell, restricted sector including cuts.
Four direct original solid_spherical3d coordinate comparisons and full six
inner/outer coordinate-matrix assertions use phi-row/theta-column matching.
Original tiny sine-at-pi noise is within explicit tolerance of new exact pole
sines; no defect claim. Earlier separate original volume comparisons retain
raw error/tolerance flags. Previous missing-heritage assertion stays corrected.

Focused tests passed 45 expectations. Full source and installed-archive
regressions passed 2040 expectations, 0 failures/warnings/skips. Ninety-five
base/recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full
contributed-library checks on older R or exact R 4.1/other OS. Build succeeded;
built-archive R CMD check --no-build-vignettes INCLUDING PDF manual returned
Status OK: 0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual
93 pages, all 77 public export names in extracted text; common menu PDF
refreshed. Text coverage/compilation does not constitute human rendered QA.

All 43 previous R implementation files byte-identical to block P archive;
archive R/man/tests and inst/examples match current source. Tracked original
diff against master empty; branch rebuild-v2. No push, merge or publication.
Coverage: 26 of 47 original cores recovered / 1 partial / 20 Phase IV pending.
Phase III 21 core / 1 partial / 0 missing operations. Remaining partial is
critical_points_2d stationary 3D surface; Phase III is not closed. ONE final
consolidated human review stays pending, with exact R 4.1/other OS, higher
scalar Taylor and adaptive nested quadrature. Green/Stokes/divergence-theorem
modules remain unimplemented Phase IV scope, outside original-47 coverage;
Phase IV unauthorized. Initial focused test corrected the raw parameter-face
name (z_upper) rather than a physical mapped name; engines were not changed.
Permanent records: multivariable-Q-build.log, multivariable-Q-check.log,
multivariable-Q-tests.csv, multivariable-Q-preservation.txt,
multivariable-Q-manual-validation.txt.

## Historical block P snapshot

# Current: Phase III block P - cylindrical solid surfaces (2026-11-05)

User continuation authorizes vc_solid_cylindrical and vc_plot_solid_cylindrical;
75 public functions. Unchanged Cartesian parameter sampling builds theta,r,z
patches; stored coordinates map to x=r*cos(theta), y=r*sin(theta), z=z.
Ordered nonnegative radius samples, finite heights and at most one increasing
azimuth turn are required. Custom theta partitions are supported. The full
unchanged parameter result remains available. No area, volume, derivatives,
normals or quadrature are calculated by geometric sampling.

Six named patches retain theta cuts, radial walls and bottom/top surfaces.
The unchanged Cartesian face/wire renderer handles stored physical coordinates
with named selection, opacity and wire stride. No boundary reevaluation or
integration in plotting. Angular cuts remain stored even on a full turn;
coincident cuts are not necessarily exterior boundary. No periodicity is inferred
from interval width. Nonperiodic endpoints can give distinct seam sections;
axis patches can collapse. Exact full_turn span metadata is not a seam test.
Trigonometric roundoff may separate coincident coordinates. No certified closure,
watertight manifold, outward orientation or exhaustive style parity is claimed.

Common export passed 77 widgets / 60 scalar comparisons / 47-map / 5 findings.
New views: variable-bound sector, annular exterior patches, cup wireframe.
Four original solid_cylindrical3d scalar geometry comparisons plus complete
six-face x/y/z array assertions use matched point counts. Explicit transpose
of the original theta-patch u-row/v-column layout is a parameter conversion,
not an asserted defect. Previous cylindrical volume comparisons are retained.
No human rendered review was performed.

Focused tests passed 57 expectations. Full source and installed-archive
regressions passed 1995 expectations, 0 failures/warnings/skips. Ninety base/
recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full contributed-
library checks on older R or exact R 4.1/other OS. Build succeeded; built-archive
R CMD check --no-build-vignettes INCLUDING PDF manual returned Status OK:
0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual 91
pages, all 75 public export names found in extracted text; common menu PDF
refreshed. Text coverage/compilation is not human rendered layout review.

All 42 previous R files byte-identical to block O archive; archive R/man/tests
and inst/examples match current source. Tracked original diff against master
empty; branch rebuild-v2. No push, merge or publication. Coverage now 25 of
47 original cores recovered / 2 partial / 20 Phase IV unrecovered. Phase III
20 core / 2 partial / 0 missing core operations. Remaining partials: spherical
solid surfaces and critical_points_2d 3D surface. Phase III is not closed.
ONE final consolidated human review stays pending, with exact R 4.1/other OS,
higher scalar Taylor and adaptive nested quadrature. Phase IV unauthorized;
Green, Stokes and divergence-theorem modules remain unimplemented and outside
original-47 recovery percentages. Permanent records: multivariable-P-build.log,
multivariable-P-check.log, multivariable-P-tests.csv,
multivariable-P-preservation.txt, multivariable-P-manual-validation.txt.

## Historical block O snapshot

# Current: Phase III block O - Cartesian solid faces (2026-11-04)

User continuation authorizes vc_solid_cartesian and vc_plot_solid_cartesian;
73 public functions. Unchanged vc_region samples the base; height functions
accept one x,y vector and are checked at every base node. Six named faces retain
finite x/y/z matrices with exact shared sampled endpoints. Per-face parameter
grids have explicit orientation; no area, normals, volume or internal slices
are computed by geometry sampling. Degenerate cross sections/heights remain.
Custom x partitions are supported. Bounds are not silently swapped; ordering
between samples and valid region topology remain caller responsibilities.

Independent display supports faces/wireframe/both, named face selection,
opacity and wire stride, retaining final row/column endpoints. No boundary
reevaluation or quadrature in graphics. Parametric interpolation/shared seams
are not a certified watertight manifold, exact curved geometry or valid outward
orientation. Original reserved/ignored internal-slice arguments are not copied.

Shared export passed 74 widgets / 56 scalar comparisons / 47-map / 5 findings.
Two unchanged solid_xyz3d grid-volume results (box/wedge) are compared against
unchanged vc_triple_integrate unit-field results, plus two face-coordinate
comparisons and full upper-face x/y/z equality assertions at matched grids.
New views: box faces+wire, wedge faces, curved-boundary wire. These are programmatic
geometry checks, not human rendering approval or exhaustive style parity.

Focused tests passed 66 expectations. Full source and installed-archive
regressions passed 1938 expectations, 0 failures/warnings/skips. Eighty-five
base/recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full
contributed-library checks on older R or exact R 4.1/other OS. Build succeeded;
built-archive R CMD check --no-build-vignettes INCLUDING PDF manual returned
Status OK: 0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual
89 pages, all 73 export names found in extracted text; common menu PDF
refreshed. Text coverage/compilation is not human rendered layout review.

All 41 prior R files are byte-identical to block N archive; archive R/man/tests
and inst/examples match current source. Tracked original diff against master
empty; branch rebuild-v2. No push, merge or publication. Coverage now 24 of
47 original cores recovered / 3 partial / 20 Phase IV unrecovered. Phase III
19 core / 3 partial / 0 missing operations. Remaining partials: cylindrical
and spherical solid surfaces, and critical_points_2d 3D surface. Phase III
is not closed. ONE final consolidated human review remains pending, along
with exact R 4.1/other OS, higher scalar Taylor and adaptive nested quadrature.
Phase IV unauthorized. Permanent records: multivariable-O-build.log,
multivariable-O-check.log, multivariable-O-tests.csv,
multivariable-O-preservation.txt, multivariable-O-manual-validation.txt.

## Historical block N snapshot

# Current: Phase III block N - standalone regions and plates (2026-11-04)

User continuation authorizes vc_region and vc_plot_region; 71 public functions.
vc_partition is reused unchanged for regular/custom x strips. Scalar boundary
samples retain exact endpoints and finite blended grid coordinates; u rows,
x columns. N_u counts subdivisions (n_u+1 rows), not original point counts.
Sampled lower/upper ordering is checked without automatic swaps. Equal heights
are retained as degenerate sections. A single interval per x is supported;
disconnected sections require justified decomposition. A between-node crossing
can be missed; a counterexample is explicitly tested. No topology certificate.

Independent views consume stored data only. The 2D renderer reuses accepted
sampled-domain geometry; the 3D view maps the grid to any finite plane_z and
optionally shows stored strip lines. This is a zero-thickness plate, not a
scalar field, area or volume. Linear/bilinear interpolation is not an exact
curved boundary. No reevaluation or integration in graphics. Matrix order,
negative display height, endpoint coordinates and grid on/off are tested.

Common export passed 71 widgets / 52 scalar comparisons / 47-map / 5 findings.
Four new direct comparisons execute unchanged xy_region and region_xyz0 data
outputs at matched sample counts. Examples: triangle, curved plate at z=2,
and custom-strip domain. Full style parity/human rendering approval not claimed.

Focused tests passed 37 expectations. Full source and installed-archive
regressions passed 1872 expectations, 0 failures/warnings/skips. Eighty base/
recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full contributed-
library checks on older R or exact R 4.1/other OS. Build succeeded; built-archive
R CMD check --no-build-vignettes INCLUDING PDF manual returned Status OK:
0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual 87
pages, all 71 public export names found in extracted text; refreshed common
menu PDF. Text coverage/compilation is not human rendered layout review.

All 40 prior R files are byte-identical to block M archive; archive R/man/tests
and inst/examples match current source. Tracked original diff against master
is empty; branch rebuild-v2. No push, merge or publication. Coverage now 23
of 47 original cores recovered / 4 partial / 20 Phase IV unrecovered. Phase
III 18 core / 4 partial / 0 missing core operations. Remaining partials are
critical_points_2d 3D surface and solid_xyz3d/solid_cylindrical3d/
solid_spherical3d face or surface representations. Phase III is not closed.
ONE final consolidated human review remains pending, with exact R 4.1/other
OS, higher scalar Taylor and adaptive nested quadrature. Phase IV unauthorized.
Permanent records: multivariable-N-build.log, multivariable-N-check.log,
multivariable-N-tests.csv, multivariable-N-preservation.txt and
multivariable-N-manual-validation.txt.

## Historical block M snapshot

# Current: Phase III block M - double Riemann sums and prisms (2026-11-04)

User continuation authorizes vc_partition2d, vc_riemann2d,
vc_riemann2d_convergence and vc_plot_riemann2d; 69 public functions.
Unchanged vc_partition supplies regular/custom coordinate grids. Cell indices,
widths, area, diameter mesh, all actual sample tables, signed heights and
contributions remain explicit. Rules are midpoint, lower_left, upper_right,
sample_min, sample_max and sample_mean. Sample_n=1 statistics use four corners;
finite extrema are not certified Darboux bounds. A missed interior maximum is
regression-tested. Mean tags have NA sample coordinates; complete samples remain.
Refinement retains complete results and optional analytical errors, never a
proof of integrability or convergence.

Optional lower/upper boundaries define an explicitly sampled domain indicator
on a caller-supplied box. Outside samples are zero without field evaluation.
Full rectangular cell areas remain; boundary prisms are approximations of the
zero extension, not exact clipping or certified enclosure. Sampled boundary
ordering/box containment are checked; between-node behavior and integrability
are caller assumptions. Inside_fraction counts samples, not geometric area.
Negative heights are signed, not unsigned volumes. No hidden boundary sorting.

Graphics consume stored data only, with zero-based signed mesh prisms and
explicit triangular faces. Six direct comparisons execute unchanged original
riemann_sum_2d_plot and riemann_prisms3d on matching rectangular samples.
Original endpoint-intersection clipping, styling and surface overlay are not
claimed as identical. Common export passed 68 widgets / 48 comparisons /
47-export map / 5 retained findings. New views: asymmetric rectangle, signed
heights, and restricted domain indicator. Existing scalar/quadrature engines
and original source unchanged.

Focused tests passed 74 expectations. Full source/installed-archive regression
passed 1835 expectations, 0 failures/warnings/skips. Seventy-five base/recommended
smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full contributed-library
checks on older R or exact R 4.1/other OS. R CMD build succeeded; built-archive
R CMD check --no-build-vignettes INCLUDING PDF manual returned Status OK:
0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual 86
pages; all 69 names found in extracted text, copied to common menu. Text coverage/
compilation does not constitute human rendered QA. All 39 previous R files
byte-identical to block L archive; archive R/man/tests match current source.
Tracked original diff against master empty; branch rebuild-v2. No publication.

Coverage now 21 of 47 original cores recovered, 6 partial, 20 Phase IV pending.
Phase III 16 core / 6 partial / 0 missing core operations. This is not complete
parity or closure: standalone region grids/thin patches, solid faces/surfaces
and 3D stationary-candidate view remain pending. ONE final human consolidated
review remains open, along with exact R 4.1/other OS, higher scalar Taylor and
adaptive nested quadrature. Phase IV unauthorized. Initial shared export found a wrong positional
argument order in the old prism comparison; explicit named arguments corrected
it. The export and final archive check were rerun; no numerical engine changed.
Permanent records:
multivariable-M-build.log, multivariable-M-check.log, multivariable-M-tests.csv,
multivariable-M-preservation.txt, multivariable-M-manual-validation.txt.

## Historical block L snapshot

# Current: Phase III block L - related rates (2026-11-04)

User continuation authorizes vc_related_rates and independent 2D
vc_plot_related_rates; 65 public functions. Reuses vc_gradient unchanged,
retaining all raw coordinate diagnostics. Rates follow point order; NA marks
unknown components. A numerical candidate is separate from an accepted rate.
Feasibility, caller-declared total differentiability, raw gradient flags,
denominator margin and computed residual gate a solved missing rate.
Multiple missing rates stay underdetermined. Numerically zero coefficients
may give first-order-inconsistent evidence; small nonzero denominators remain
unresolved. Fully supplied rates can be assessed without division. No claim
of path existence, exact feasibility or derivative regularity is inferred.

Denominator and rate sensitivity indicators use empirical refinement/side
changes, not rigorous bounds. Known-rate uncertainty is not modeled. Conservative
zero-partial flags and scaling can require informed steps/tolerances. Explicit
time uses a time coordinate with rate one. Graphics reuse stored gradient and
velocity; sampled field contours and local segments are not integrated paths.
Unresolved velocity segments are omitted. No hidden name/signature remapping.

Shared export: 65 widgets / 42 scalar comparisons / 47-map / 5 findings.
New examples: ladder, explicit time and unresolved denominator. Two direct
comparisons execute unchanged related_rates_grad. Coverage now 19 of 47
original cores recovered, 6 partial, 22 without core replacement; Phase III
14 core / 6 partial / 2 missing. Current CSV/report updated; initial audit
snapshot retained as PHASE-III-AUDIT-initial.md. Missing cores: double Riemann
sums and prisms. Region/solid face views and 3D stationary surface still partial.

Focused tests: 43 passed. Final source and installed-archive regressions:
1761 expectations passed, 0 failures/warnings/skips. Seventy base/recommended
smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; not full contributed-library
checks on older R or exact R 4.1/other OS. Build succeeded; built-archive
R CMD check --no-build-vignettes INCLUDING PDF manual returned Status OK:
0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64). Manual 82
pages; all 65 names found in extracted text, PDF copied to common menu.
Text coverage/compilation is not rendered human QA. All 38 prior R source
files are byte-identical to block K archive; final archive R/man/tests match
current source. Tracked original diff against master is empty; rebuild-v2.

Initial checks exposed logical all-NA vector validation and the need to retain
its names/dimensions; fixed without remapping names. A full run that had loaded
the earlier validation while tests changed failed its name assertion; focused
and final full source/archive runs after the correction are clean. Domain
failure test uses an explicit error rather than an incidental sqrt warning.
ONE final consolidated human review remains pending, with all earlier items.
Exact R 4.1/other OS and higher scalar Taylor remain pending. Phase III is
not complete; Phase IV unauthorized. No push/merge/publication. Permanent logs:
multivariable-L-build.log, multivariable-L-check.log, multivariable-L-tests.csv,
multivariable-L-preservation.txt, multivariable-L-manual-validation.txt.

## Historical Phase III inventory audit

# Current: Phase III inventory audit (2026-11-04)

Audit completed; Phase III NOT complete. See PHASE-III-AUDIT.md and CSV.
22 original Phase III exports: 13 core recovered / 6 partial / 3 missing.
Closure work: related rates, double Riemann partitions/prisms, standalone
region/thin-patch and solid surface/face representations, including 3D stationary
views. Deliberate safety/correctness changes are not regressions to restore.
Correction: original solid_spherical3d DOES exist and includes volume/surfaces;
previous spherical-heritage assertion was false. Two new audit comparisons
validate sphere/shell values within explicit thresholds while retaining FALSE
default tolerance flags. Menu remains 62 widgets / 40 existing comparisons /
47-map / 5 findings; the two audit comparisons are separate linked evidence.
63 exports unchanged; all 38 R implementation files identical to checked K
archive. Last full baseline remains 1718 expectations / R CMD check Status OK;
no new full numerical regression or package build is claimed for this audit.
ONE final human review remains pending, as do exact R 4.1/other OS and prior
higher scalar Taylor items. No Phase IV, master change, push or publication.

## Historical block K snapshot

# Current: Phase III block K - spherical triple integration (2026-11-04)

Explicit user approval authorizes vc_spherical_integrate and independent
vc_plot_spherical_integral; 63 public functions. Theta is azimuth, phi the
polar angle from +z, rho nonnegative radius; angles in radians. Mapping:
x=rho*sin(phi)*cos(theta), y=rho*sin(phi)*sin(theta), z=rho*cos(phi).
Jacobian rho^2*sin(phi) is explicit; exact endpoint poles use zero sine.
Fields receive physical Cartesian x,y,z; polar bounds take theta, radial
bounds one theta,phi vector. Azimuth span <=2*pi; reversal changes sign.
Sampled phi must lie in [0,pi]; radii ordered/nonnegative. Equal widths skip
subsequent functions. All sampled fields must be finite even where Jacobian
vanishes; caller supplies justified singularity extensions when appropriate.

Unchanged triple/double/scalar engines preserve complete diagnostics and
heuristic error propagation. Tolerance flags do not certify the integral or
change-of-variables/integrability hypotheses. Boundary ordering between
samples remains a caller assumption. Nonfinite intermediate Jacobians and
weighted fields are explicit errors. Default polar resolution is 16 cells.

Stored radial endpoints transform independently into Cartesian graphics.
Shell fibers preserve the empty core; poles can coincide. No new function
samples or quadrature in graphics, no watertight mesh/complete-boundary claim.
The shared export passed 62 widgets / 40 original/new scalar comparisons /
47-export map / 5 retained findings. New sphere, upper-hemisphere z moment
and shell examples use analytical references. Audit correction (2026-11-04): solid_spherical3d exists among the 47
original exports. Block K omitted direct legacy comparisons; the separate
audit now records two original volume comparisons. Surface parity is pending.

New module tests: 40 passing expectations. Source and installed-archive
regressions passed 1718 expectations, 0 failures/warnings/skips. Sixty-five
base/recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; these are
not full contributed-library checks on older R or exact R 4.1/other OS.
R CMD build succeeded; built-archive R CMD check --no-build-vignettes INCLUDING
PDF manual returned Status OK: 0 errors, 0 warnings, 0 notes (R 4.6.1 Windows
11 x64). Manual 80 pages, all 63 public export names in extracted
text; PDF refreshed in common menu. Text coverage and PDF compilation do not
constitute rendered layout or human interactive review.

All 37 prior R source files are byte-identical to block J archive; archive
R/man/tests match current source. Tracked original diff against master is
empty; branch rebuild-v2. No push, merge, publication or Phase IV work.
ONE consolidated human visual/academic review remains scheduled at the end,
with all previous pending items. Exact R 4.1/other OS, higher scalar Taylor
and adaptive nested quadrature remain pending. Phase III inventory audit is
next before any completion claim. Phase III is not declared complete.
Initial test corrections selected a finer radial grid for the fourth-degree
moment and accounted for Plotly removing its terminal empty separator; no
prior numerical engine was altered. An initial Rd cross-reference warning
for unescaped interval notation was corrected with code formatting; formulas
were also formatted explicitly. Final check is clean; initial log retained
in checks/multivariable-K/check.log. Permanent records:
multivariable-K-build.log, multivariable-K-check.log, multivariable-K-tests.csv,
multivariable-K-preservation.txt, multivariable-K-manual-validation.txt.

## Historical block J snapshot

# Current: Phase III block J - cylindrical triple integration (2026-11-04)

User continuation authorizes vc_cylindrical_integrate and its independent
vc_plot_cylindrical_integral; 61 public functions. Cartesian f(x,y,z) receives
one physical-coordinate vector. Engine coordinates theta,r,z use radians,
nonnegative sampled radii and angular span <=2*pi. Height functions accept
one theta,r vector. Jacobian r is applied explicitly. Unchanged triple,
double and scalar engines preserve complete nested diagnostics and heuristic
error indicators. Angular reversal changes sign. Caller justifies boundary
behavior between samples, integrability and change-of-variables hypotheses.
No automatic axis-singularity extension; all sampled fields must be finite.

Graphics transform stored vertical fibers into Cartesian space and offer an
independent polar-base envelope. No function reevaluation or quadrature in
graphics. The envelope retains degenerate heights; it is not a certified
projection of positive-volume support. Fibers are not a watertight boundary.
Full original face/wireframe parity remains deferred, explicitly inventoried.

The common export passed 59 widgets / 40 scalar comparisons / 47-export map /
5 retained findings. Cylinder and radially varying cup volumes are compared
with unchanged solid_cylindrical3d adaptive calculations. Automatic original
bound swapping is not copied; sampled reversed bounds are rejected.

New module tests contributed 38 passing expectations. Source and installed-
archive regressions passed 1678 expectations, 0 failures/warnings/skips.
Sixty base/recommended smoke checks passed on each R 4.4.2, 4.5.0 and 4.6.1;
these are not full contributed-library checks on older R, exact R 4.1 or
other OS. R CMD build succeeded; built-archive R CMD check --no-build-vignettes
INCLUDING PDF manual returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1 Windows 11 x64). Manual 77 pages, all 61 public names found
in extracted text; PDF copied to common review. Compilation/text coverage
is not human rendered layout or interactive review.

All 36 previous R files are byte-identical to block I archive; final archive
R/man/tests match source. Tracked original diff against master is empty;
branch rebuild-v2. No push, merge, publication or Phase IV work.
ONE consolidated human visual/academic review remains scheduled at the end
of development, with all accumulated pending items retained. Exact R 4.1/
other OS and higher scalar Taylor remain pending. Spherical integration and
adaptive nested quadrature are subsequent work; Phase III is not complete.
Permanent records: multivariable-J-build.log, multivariable-J-check.log,
multivariable-J-tests.csv, multivariable-J-preservation.txt and
multivariable-J-manual-validation.txt.

## Historical block I snapshot

# Current: Phase III block I - Cartesian triple integration (2026-11-04)

Explicit user continuation authorizes vc_triple_integrate and separate
vc_plot_triple_integral; 59 public functions. Six Cartesian coordinate orders
are supported, written inner-to-outer. Fields always receive physical x,y,z;
middle bounds receive the outer scalar, inner bounds one outer,middle vector.
Unchanged vc_integrate and vc_double_integrate engines retain full cached
slice diagnostics. Absolute finest outer weights propagate double-slice error
indicators; combined estimates remain heuristic, not certified error bounds.
All cached slice flags also gate tolerance_met. Caller justifies integrability,
Fubini hypotheses and region ordering between sampled sections.

Outer reversal changes sign; sampled reversed middle/inner bounds are rejected.
Equal widths skip deeper functions. Memory/evaluation cost grows cubically;
default eight initial cells per coordinate. Signed results need not be volumes.
Independent graphics show stored physical inner fibers, not a watertight
surface. The optional outer-middle base projection recovers the original xy
view for zyx and labels physical coordinates for other orders. Degenerate
fibers remain included; the base envelope is not a certified projection of
positive-volume support. No new field/boundary evaluations in graphics.

The shared export passed 56 widgets / 38 scalar comparisons / 47-export map /
5 retained audit findings. Unchanged original integrate_triple_general is
compared directly for a tetrahedron and asymmetric box using matching
four-cell Simpson grids. Existing polar and earlier findings are retained.
No blanket original-graphics parity or human visual validation is claimed.

Focused tests passed 51 expectations. Source and installed-archive regressions
passed 1640 expectations (51 additions), 0 failures/warnings/skips. Fifty-five
base/recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; these are not
full contributed-library checks on older R or exact R 4.1/other OS.
R CMD build succeeded; R CMD check --no-build-vignettes of the built archive,
INCLUDING PDF manual, returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1 Windows 11 x64). Manual 74 pages; all 59 export names found
in extracted text, PDF copied to common menu. PDF text coverage/compilation
is not rendered layout or human interactive review.

All 35 prior R source files are byte-identical to the block H archive; final
archive R/man/tests match current source. Tracked original diff against master
is empty; branch rebuild-v2. No push, merge, publication or Phase IV work.
Cylindrical/spherical transformations and adaptive nested quadrature remain
future work. Phase III is not declared complete. Human visual/academic review,
exact R 4.1/other OS and higher scalar Taylor pending items remain open.
Initial focused correction concerned Plotly title metadata only; no numerical
engine was changed. Permanent logs: multivariable-I-build.log,
multivariable-I-check.log, multivariable-I-tests.csv,
multivariable-I-preservation.txt, multivariable-I-manual-validation.txt.

## Historical block H snapshot

# Current: Phase III block H - polar double integration (2026-11-04)

User explicitly approved the announced polar block. Added vc_polar_integrate
and separate vc_plot_polar_integral; 57 public functions. Cartesian f(v) is
sampled at (r*cos(theta),r*sin(theta)) and weighted by r. The unchanged
vc_double_integrate and vc_integrate engines retain complete nested diagnostics
and heuristic error indicators. Angles are radians, absolute span <=2*pi;
reversal changes sign. Sampled radii must be nonnegative and ordered. Caller
justifies change-of-variables and integrability hypotheses and boundary behavior
between samples. No automatic extension of singular fields at the origin.

Graphics transform only stored boundary/section data to physical Cartesian
coordinates. Boundary chords approximate curves. Full-annulus traversal retains
the inner hole with an angular seam. Human rendering review remains pending.
Shared disk, asymmetric sector and annulus examples exported successfully:
53 widgets / 36 numerical comparisons / 47-export map / 5 audit findings.

Original integrate_double_polar has n+2 Simpson coefficients for n+1 nodes.
Direct execution with n_theta=n_r=4 emits recycling warnings and returns
49*pi/36 for the unit disk instead of pi. This fifth explicit finding is
retained in the shared review; no equality or graphic-parity claim is made.
The original source is unchanged. Remaining prior findings preserved.

Focused tests: 44 expectations passed. Source and installed-archive regression:
1589 expectations passed (44 additions), 0 failures/warnings/skips.
Fifty base/recommended smoke checks passed on each local R 4.4.2, 4.5.0 and
4.6.1. These are not full contributed-library checks on older R, exact R 4.1
or other operating systems. Build succeeded; R CMD check --no-build-vignettes
on the archive INCLUDING PDF manual returned Status OK: 0 errors, 0 warnings,
0 notes (R 4.6.1 Windows 11 x64). Manual 72 pages, all 57 export names
found in extracted text; copied to the common review menu. PDF compilation/text
coverage does not constitute rendered layout or human interactive review.

All 34 prior R files are byte-identical to the block G archive; archive R/man/
test files match current source. Tracked original diff against master is empty;
branch rebuild-v2. No push, merge, publication or Phase IV work. Human visual/
academic review, exact R 4.1/other OS and higher scalar Taylor remain pending.
Triple integration and nested adaptive quadrature remain subsequent work.
Permanent logs: multivariable-H-build.log, multivariable-H-check.log,
multivariable-H-tests.csv, multivariable-H-preservation.txt and
multivariable-H-manual-validation.txt.

## Historical block G snapshot

# Current: Phase III block G - Cartesian double integration (2026-11-04)

The explicit continuation request authorizes this block. Added
vc_double_integrate and separate vc_plot_double_integral; 55 public functions.
Type I (yx) and type II (xy) regions reuse vc_integrate unchanged at both
levels with Simpson or trapezoid rules. All cached inner results and full
outer diagnostics remain available. Absolute finest outer weights propagate
inner error indicators; their sum with outer refinement error is heuristic,
not a certified bound. Every sampled slice flag also gates tolerance_met.
Outer reversal changes sign; reversed sampled inner limits are rejected.
Equal outer bounds skip all function evaluations; equal slices skip the field.

Domain graphics consume stored sections without re-evaluation, preserving
physical x,y axes in either order. Polygon boundaries are sampled linear
approximations, not exact curved regions or a signed volume display. Shared
examples include the same asymmetric triangle in both orders and a curved
region. Unchanged original integrate_double_xy is evaluated on matching
32-cell Simpson grids for two direct comparisons. The shared export passed:
50 widgets / 36 numerical comparisons / 47-export map / 4 retained findings.
Human rendered visual/academic review remains pending.

Focused tests passed 57 expectations. Final source and installed-archive
regressions passed 1545 expectations (57 additions), 0 failures/warnings/skips.
Forty-five base/recommended smoke checks passed on each local R 4.4.2, 4.5.0
and 4.6.1. These are not full contributed-library checks on older R versions
and do not cover exact R 4.1 or other operating systems.
R CMD build succeeded; final built-archive R CMD check --no-build-vignettes,
INCLUDING PDF manual, returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1 Windows 11 x64). Manual: 71 pages, all 55 export names found
in extracted text; refreshed PDF copied to the common review menu. No rendered
PDF layout inspection or human interactive review is claimed.

All 32 prior R source files are byte-identical to the block F built archive.
Tracked original diff against master is empty; branch remains rebuild-v2.
No push, merge, publication or Phase IV work. Polar integration and nested
adaptive quadrature remain subsequent work. Existing human review, exact
R 4.1/other OS and higher scalar Taylor pending items remain open.

Initial focused corrections: vector field evaluator, triangle reference 2/3,
partition error capitalization and deprecated initial Plotly inherit argument.
The first build could not rename its temporary directory; using a workspace
temporary directory resolved it. The first sandboxed check could not access
local suggested libraries; its failure remains in sandbox-check.log. Complete
checks used those libraries without disabling suggests, tests or the manual.
A final archive/check includes the refreshed README. Permanent records:
multivariable-G-build.log, multivariable-G-check.log, multivariable-G-tests.csv,
multivariable-G-preservation.txt, multivariable-G-manual-validation.txt.

## Historical block F snapshot

# Current: Phase III block F - equality-constrained Lagrange assessment (2026-11-03)

The user authorized the announced Lagrange block. Added vc_lagrange and separate
vc_plot_lagrange; 53 public functions total. Assesses supplied candidates, not
a hidden constrained optimizer. Phase III continues; multiple integration is
subsequent. No inequalities or Phase IV work is included.

Unchanged vc_gradient, vc_jacobian and direct vc_hessian engines supply complete
raw diagnostics. Direct SVD of the constraint Jacobian estimates multipliers
without normal equations. Feasibility, first-order evidence and numerical full
row rank precede classification. The first-order criterion uses stable central
estimates and both small coordinate-side Lagrange residuals, preserving all raw
strict individual flags. Caller-declared C2 applies to objective AND constraints.
The Lagrangian uses f-lambda*g. Its Hessian is reduced to the estimated tangent
basis; eigenvalue signs with empirical refinement/roundoff margins give only
conditional minimum/maximum/saddle labels. Singular, semidefinite, unresolved
and zero-tangent-dimensional cases remain inconclusive. Bordered matrix retained
for teaching; the original universal leading-minor classification is not copied.

Original lagrange_check is loaded unchanged for six numeric comparisons of
multipliers, Lagrangian Hessian entries and zero stationarity residual. Audit:
-(x^2+y^2) on x+y=1 at (.5,.5) is a known maximum but original reports
indeterminado; x^2+y^2 at (0,0) is labeled minimo despite x+y-1=-1. Both are
explicit findings alongside prior surface/contour orientation findings.
The common menu adds line minimum, circle maximum and singular-constraint views:
47 widgets, 34 numerical comparisons, full 47-export map, four findings.
This is programmatic mathematical/geometry QA, not human rendered review.

Focused tests: 91 expectations passed, 0 failures/warnings/skips. Full source
regression passed 1488 expectations (91 new), 0 failures/warnings/skips. Shared
export passed 47-widget/34-comparison/47-map/four-finding assertions. Forty
base/recommended smoke checks passed on each R 4.4.2, 4.5.0 and 4.6.1; these are
not full contributed-library checks on older R or exact R 4.1.
R CMD build succeeded. R CMD check --no-build-vignettes on the built archive,
INCLUDING PDF manual, returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1 Windows 11 x64). Installed-archive regression also passed all 1488
expectations, 0 failures/warnings/skips. Manual 69 pages; all 53 export
names found in extracted text. Current PDF copied into the shared review menu.
No rendered PDF layout or human interactive QA is claimed. Permanent logs:
multivariable-F-build.log, multivariable-F-check.log, multivariable-F-tests.csv,
multivariable-F-preservation.txt, multivariable-F-manual-validation.txt.
Initial focused-run corrections concerned the explicit tolerance for a rescaled
constraint and names in Plotly coordinate assertions. The conservative original
engines were never relaxed; final focused/full/archive runs passed.
All 30 previously approved R source files are byte-identical to the preceding
archive; original tracked diff against master is empty, branch rebuild-v2.
All previous engines and original source are preserved on rebuild-v2.
Human visual QA, exact R 4.1/other OS and higher scalar Taylor remain pending.

## Historical block E snapshot

# Current: Phase III block E - Newton systems (2026-11-03)

The user requested continued Phase III development. Added vc_newton_system and
vc_plot_newton_system; package total 51 public functions. Phase III continues;
Lagrange and multiple integration are subsequent blocks. No Phase IV work.

The square-system engine reuses vc_jacobian unchanged or accepts an explicitly
supplied matrix function. It solves J*s=-F without an explicit inverse, records
reciprocal condition estimates and retains full entry-level numerical results.
Initial roots are checked before Jacobian evaluation. Later convergence needs
a small residual and relative step (or exactly zero computed residual). Small
steps alone, repeated points, singular/unreliable matrices, invalid trials and
failed residual-decreasing step halvings have distinct termination statuses.
All trial attempts and accepted iterate/value rows remain available, including
failures. Optional backtracking is a safeguard, not a convergence guarantee.

Recovery connects original newton_raphson2d's recurrence, optional analytic
Jacobian, zero level sets, iterate records and playback to the new independent
calculation/graphics interfaces. n-dimensional computation, damping, condition
and failure diagnostics are enhancements, not claims of global Newton theory.
The original source stays intact. Shared examples include an asymmetric system
with root (2,1)/sqrt(6), a damped square-root solve and a singular-Jacobian case.
The original undamped recurrence is compared using the same analytic Jacobian.

New audit finding: original Newton zero-contour matrices use x rows instead of
y rows. On F=(x^2+2*y^2-1,x-2*y), a 51-by-51 [-1,1]^2 grid has maximum stored
height discrepancies 1 and 6. The new view tests correct y-row/x-column order;
old/new side-by-side pages explicitly identify this correction. Prior original
surface-grid finding is retained. This is programmatic geometry QA, not human
rendered visual inspection. The common export targets 44 widgets, 28 numerical
comparisons, the full 47-export map and two explicit legacy findings.

Verification: focused tests passed 101 expectations, no failures/warnings/skips.
Full source regression passed 1397 expectations (101 new), no failures/warnings/
skips. Shared export passed 44 widgets, 28 comparisons, 47-map and two findings.
Thirty-five base/recommended smoke checks passed on each R 4.4.2, 4.5.0 and 4.6.1;
these do not replace full testthat/Plotly checks on older R or exact R 4.1.
R CMD build succeeded. R CMD check --no-build-vignettes on the built archive
INCLUDING PDF manual returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1 Windows 11 x64). Installed-archive regression also passed 1397
expectations, 0 failures/warnings/skips. Manual 66 pages; all 51 export
names found in extracted text. Current PDF copied into the common review menu.
No rendered PDF layout or human interactive QA is claimed. Logs:
multivariable-E-build.log, multivariable-E-check.log, multivariable-E-tests.csv,
multivariable-E-preservation.txt, multivariable-E-manual-validation.txt.
Initial focused-run corrections normalized row labels, fixed the frame-trace
assertion to use Plotly's trace indices and escaped parameter indexing in
roxygen Markdown; final runs are clean.
All 28 prior R source files are byte-identical to the preceding archive;
original tracked source diff against master is empty, branch rebuild-v2.
No original source or previously approved numerical engine is modified.
Human visual QA, exact R 4.1/other OS and higher scalar Taylor remain pending.

## Historical block D snapshot

# Current: Phase III block D - stationary candidates (2026-11-03)

Added vc_stationary_points, vc_classify_stationary and vc_plot_stationary;
49 public functions total. This is the announced next block authorized by the
user's "Sigue". Phase III remains in progress; Phase IV is not started.

Explicit user-supplied starts recover the original squared-gradient multistart
search idea and duplicate merging, without hidden randomness or global seeds.
Existing vc_gradient/vc_hessian engines are unchanged. Full per-run objective
histories, errors, stopping codes, rejected boundary hits and duplicate IDs are
retained. Optimizer convergence codes never replace independent stationarity
checks. Finest central forward/backward quotients must BOTH be small; the
stricter original gradient sensitivity flags remain visible without alteration.

Classification requires caller-declared C2 regularity, numerical stationarity,
passing Hessian diagnostics and eigenvalue margins enlarged by empirical
refinement/roundoff allowances. Semidefinite/degenerate/unresolved tests remain
inconclusive. All labels are conditional evidence, never smoothness/existence
certificates or a proof of a global extremum. Boundary/constrained extrema,
Lagrange and Newton for systems are outside this block.

The shared project menu now includes three additional examples: minimum,
saddle and a degenerate inconclusive case (40 widgets). Three new direct
comparisons close the previous partial_derivatives_surface mapping (24 numeric
comparisons total, 47 original exports). Human visual QA remains pending.

Source regression: 1296 expectations passed (87 new), 0 failures/warnings/skips.
Shared HTML export passed its 40-widget/24-comparison/47-map checks. Thirty
base/recommended smoke checks passed on R 4.4.2, 4.5.0 and 4.6.1; these are
not full Plotly/testthat certifications on the older versions.
Final R CMD build succeeded. R CMD check --no-build-vignettes on the built
archive INCLUDING PDF manual returned Status OK: 0 errors, 0 warnings, 0 notes
(R 4.6.1, Windows 11 x64). Installed-archive regression also passed all 1296
expectations, 0 failures/warnings/skips. Manual: 62 pages, all 49 export
names found in extracted text; current PDF copied into the shared review menu.
This does not constitute rendered layout or human interactive visual review.
All 26 previously approved R source files are byte-identical to the preceding
archive. Original tracked source diff against master is empty; rebuild-v2.
Initial test corrections concerned Plotly object metadata/title representation
and an explicit Hessian step in the double-well analytical test; original
engines and their conservative diagnostics were not relaxed.
Logs: multivariable-D-build.log, multivariable-D-check.log,
multivariable-D-preservation.txt, multivariable-D-manual-validation.txt.
No original source or previously approved engine edited.
Exact R 4.1/other OS and higher one-variable Taylor orders remain pending.

## Historical block C snapshot

# Current: Phase III block C - derivative matrices (2026-11-02)

The user requested the announced Jacobian/Hessian block. Added vc_jacobian,
vc_hessian and vc_plot_matrix, total 46 public functions. Rectangular vector
Jacobians reuse vc_derivative with fixed output shape/names and cached vector
evaluations. Direct Hessian diagonals reuse the accepted Taylor second engine;
mixed entries use actual-width rectangle corners at three decreasing steps.
No repeated gradient differentiation or automatic critical-point classification.
Symmetric mirroring and numerical flags never certify C2 regularity.

New source: R/derivative_matrices.R, R/plot_derivative_matrices.R;
tests/testthat/test-derivative-matrices.R; three generated Rd topics. Updated
DESCRIPTION, NAMESPACE, README, AGENTS.md, common/multivariable review scripts,
compatibility smoke and permanent records. All previous R files are untouched.
The shared menu has 37 widgets and 21 original/new numeric comparisons. Three
new comparisons evaluate the unchanged private original Hessian definition at
the same finest step; no optimizer, classifier or random starts are executed.

Source regression passed 1209 expectations (74 new), 0 failures/warnings/skips.
New tests cover rectangular/named/vector fields, cached evaluation counts,
scalar-gradient equivalence, analytic mixed curvature, actual rounded widths,
refinement, large offsets, changing output shape, collapsed/domain stencils,
and a nonsmooth counterexample that passes numeric flags without valid C2
mixed-partial interpretation. Graphics tests verify rows, columns, matrices,
shared color limits, value annotations, slider states and unresolved markers.
Final verification recorded 2026-11-03: R CMD build succeeded; R CMD check
--no-build-vignettes on the built archive INCLUDING PDF manual: Status OK,
0 errors, 0 warnings, 0 notes (R 4.6.1, Windows). Installed-archive regression
also passed all 1209 expectations, 0 failures/warnings/skips. A first sandboxed
attempt could not access locally installed suggested packages; its dependency
error is retained in checks/multivariable-C/sandbox-check.log. The complete
check with local-library access passed without reducing the test scope.
Manual: 57 pages; all 46 public exports found in extracted text. Current
manual copied into the shared review menu. This is not human graphics QA.
The common export was regenerated: 37 widgets, 21 comparisons, 47 legacy exports.
All 24 previously approved R files are byte-identical to the preceding archive;
original tracked source diff against master is empty. Branch remains rebuild-v2.
Base/recommended smoke checks passed 25 cases on R 4.4.2, 4.5.0 and 4.6.1;
these do not replace full checks on older R versions or exact R 4.1.

Still pending: human interactive/academic review, exact R 4.1/other OS,
possible higher one-variable Taylor orders and later Phase III topics. No
Phase IV implementation, master/original source changes or external writes.

## Historical Phase III block B snapshot

# Phase III block B - local affine models (2026-11-02)

The user explicitly requested the next announced total-differential/local-model/
tangent-plane block. Added vc_linearization and vc_plot_linearization;
package total 43 public functions. The candidate differential and affine model
reuse vc_gradient unchanged, retaining all coordinate diagnostics. Requested
and actual increments, finite changes, normalized remainders and precision/
domain failures remain explicit; finite probes never certify differentiability.
Normal/implicit graph coefficients recover original tangent_plane3d outputs.
No redundant plane calculation alias or repeated numerical derivative engine.

New source: R/multivariable_models.R, R/plot_multivariable_models.R;
tests/testthat/test-multivariable-models.R; two generated Rd topics. Updated
DESCRIPTION, NAMESPACE, README, AGENTS.md, example scripts, compatibility smoke
and permanent records. The shared menu has 33 widgets, 18 matching numerical
comparisons with original functions, the 47-export map and a findings table.
New examples include correct quadratic remainder scaling and a nonsmooth
counterexample to inferring total differentiability from stable partials.

Confirmed legacy finding: original plot_surface_with_tangents transposes its
sampled surface; on x^2+2*y^2 with bounds [-1,3], n=21, max height discrepancy
against correctly ordered samples is 9. Its coordinate tangent slopes match.
The new surface orientation is tested independently; original source remains
unchanged. Side-by-side pages explicitly label the correction, not visual parity.
Source and installed-archive regression passed 1135 expectations (87 new),
no failures/warnings/skips. Final R CMD build succeeded; R CMD check
--no-build-vignettes on the final rebuilt archive INCLUDING PDF manual:
Status OK, 0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64).
An initial complete check also passed; the final rebuild/check followed a
documentation-only correction of inherited contour wording to surface/plane.
Logs: multivariable-B-build.log, multivariable-B-check.log and R-CMD-check.log.
All previously approved R files are byte-identical to the preceding archive;
only the two new implementation files were added (preservation log).
Twenty base/recommended analytical smoke/source checks passed on each local
Windows R 4.4.2, 4.5.0 and 4.6.1, without contributed math dependencies.
The updated 54-page manual contains all 43 public topics; all pages were
rasterized and local-model/plane detail pages checked for layout. This PDF
review does not constitute human interactive widget approval. The common
menu export passed 33-widget, 18-comparison, 47-map-row and mesh-finding
assertions. Its manual copy matches the final compiled PDF.

Human interactive/academic review, exact R 4.1/non-Windows checks and optional
higher one-variable Taylor orders remain pending. Subsequent Phase III blocks
and all Phase IV work are not implemented here. No push, merge or publication.

## Historical Phase III block A snapshot

# Phase III block A (2026-11-02)

The user requested the next part after the continuity delivery. Starting
Phase III was announced and is followed progressively. This does not claim
human academic/graphical approval of earlier widgets. Phase IV is not started.

New exports: vc_partial, vc_gradient, vc_directional, vc_plot_gradient,
vc_plot_directional. Package total: 41. Coordinate and line restrictions
reuse the unchanged accepted one-variable engine. Direct directional
evaluation is separate from optional gradient-dot comparison. Finite
coordinate evidence never certifies total differentiability.
Original gradient_scalar, gradient_direction2d and directional_derivative3d
representations/algorithms are recovered with explicit field-vector inputs,
scaled unit normalization, precision guards and complete sensitivity results.
The common menu includes 29 widgets and ten original/rebuilt comparisons,
with gradient animations side by side. A scalar-coordinate-slice assertion
explicitly links the new partial to the Phase I engine. No old interface is
silently aliased or changed. See PHASE-III.md for inventory and scope.

New files: R/multivariable.R, R/plot_multivariable.R, five Rd topics,
tests/testthat/test-multivariable.R, inst/examples/multivariable-review.R and
development/PHASE-III.md. Updated common review script, DESCRIPTION, NAMESPACE,
README, AGENTS.md, compatibility smoke and permanent records. No previous R
implementation engine was modified. Full source regression: 1048 passed,
0 failed, 0 warnings, 0 skipped. R CMD build succeeded; R CMD check
--no-build-vignettes on the built archive INCLUDING PDF manual generation:
Status OK, 0 errors, 0 warnings, 0 notes (R 4.6.1 Windows 11 x64).
Installed-archive tests also passed 1048 expectations, no failures/warnings/skips.
Logs: multivariable-A-build.log, multivariable-A-check.log and R-CMD-check.log.
All previous R implementation files match the continuity archive byte-for-byte;
only multivariable.R and plot_multivariable.R are new (preservation log).
Fifteen base/recommended smoke checks/source parsing passed on each installed
Windows R version 4.4.2, 4.5.0 and 4.6.1. These do not certify full old-version
Plotly/testthat support. The updated 51-page PDF contains all 41 public topics;
all pages were rasterized and new directional/gradient detail pages inspected
for layout. Human interactive widget review remains pending and distinct.
Still pending: human visual/academic evaluation, exact R 4.1 and non-Windows
checks, possible future higher one-variable Taylor orders and subsequent
Phase III blocks. Master and all 47 originals remain unchanged.

## Historical continuity snapshot

# Continuity with original vectorialcalculus (2026-11-01)

See CONTINUITY.md and source inst/examples/project-review.R from next.Rproj.
One common menu connects differential/integral examples, original secant and
Riemann plots, recovered shrinking-step secants and a shifted-axis solid.
Seven numeric original/rebuilt comparisons passed with zero differences;
an eight-result x^2 lesson connects both phases, and all 47 old exports are
mapped without aliases. With original source present, 25 widgets are exported
with shared assets and two side-by-side comparison pages. Human interactive
visual review remains pending; no widget rendering approval is asserted.

The shrinking-step secant implementation gap is now resolved with new
vc_secant_convergence and vc_plot_secant_convergence. The accepted engines
are reused unchanged. Central chords pass through both actual endpoints;
the old center-anchored display is not copied. Static/single-frame cases and
cusps retain their correct geometry/diagnostics. Package exports: 36.
New files: R/secant_convergence.R, its two Rd topics, test-secant-convergence.R,
inst/examples/project-review.R, development/CONTINUITY.md and the dependency-
free compatibility-smoke.R. Existing example scripts are reused, not rewritten.
One existing revolution plot parameter description was corrected for the PDF;
no previous mathematical/graphical implementation algorithm was changed.

Source regression passed 957 expectations (43 new), no failures/warnings/skips.
Base/recommended-only analytical smoke/source parsing passed 11 checks each on
R 4.4.2, 4.5.0 and 4.6.1 Windows; older versions did not run the full suite.
The 44-page manual was generated by R CMD Rd2pdf/TinyTeX; all 36 public topics
were found, all pages rasterized for a contact-sheet check and detailed pages
28/40 inspected for layout. Long standard Rd usage lines produce overfull
typesetting notices but remain on-page and readable; no manual content was
silently removed. This is PDF layout review, not human interactive widget QA.
Final verification: R CMD build succeeded; R CMD check --no-build-vignettes
on the built archive, INCLUDING PDF manual generation, returned Status OK:
0 errors, 0 warnings, 0 notes, R 4.6.1 Windows. Installed-archive regression
passed 957 expectations, 0 failures/warnings/skips. Logs: continuity-build.log,
continuity-check.log and latest R-CMD-check.log. Compatibility logs are
R-4.4.2-smoke.log, R-4.5.0-smoke.log, R-4.6.1-smoke.log.
Preservation comparison against the previous archive found no executable
changes to existing R files: only the revolution title parameter documentation
changed; secant_convergence.R is the only added R file (continuity-preservation.txt).

Still pending: human graphical/academic evaluation; exact R 4.1 and non-Windows
checks (not installed/available locally); possible future Taylor orders above
two, requiring a stable high-order design. No Phase III/IV work is started.
Master and all 47 original functions remain intact; no push/merge/publication.

## Historical delivery snapshots (superseded by current update where resolved)

# Phase II: families A-D implemented for academic evaluation

Phase I principal implementation is accepted. Phase II A-D are authorized
without per-function approval. Families A-D are implemented for academic
evaluation. No Phase III work is authorized. Inventory and review instructions
are in PHASE-II-REVIEW.md. Numerical software checks do not complete human
visual or academic evaluation.

Family A exports: vc_partition, vc_riemann, vc_riemann_convergence,
vc_plot_riemann. Supports custom/regular partitions, signed left/right/midpoint
sums, contribution tables, refinement tables and optional signed rectangle
animation. Endpoint sums are not claimed to be Darboux bounds.

Permanent Phase I pending items (not resolved by this family): human visual
inspection of eight widgets; original shrinking-step secant animation recovery;
exact R 4.1/other OS verification; possible higher-order Taylor expansion.

Family A build/check results are recorded in integral-A-check.log.
Family B exports: vc_integrate, vc_integral_compare, vc_plot_integral.
Trapezoid and Simpson rules reuse validated regular partitions and return a
refined-grid result with Richardson diagnostics. Adaptive integration reuses
stats::integrate, retaining QUADPACK termination messages. Signed orientation,
equal bounds, scalar functions and method comparison are supported. Fixed-rule
graphics use stored nodes and linear/parabolic interpolation; adaptive graphics
show a sampled curve, never a fabricated internal quadrature mesh.

Family B verification (2026-11-01): 674 expectations passed, including 91 new
quadrature expectations; 0 failures, warnings or skips. Source tests and tests
of the installed built archive passed. R CMD build succeeded, followed by
R CMD check --no-manual --no-build-vignettes on that archive: Status OK,
0 errors, 0 warnings, 0 notes (R 4.6.1, Windows 11 x64).
Logs: integral-B-build.log, integral-B-check.log; R-CMD-check.log is the latest
check. Reproducible integral-review.R executed and exported four HTML widgets;
their node/parabolic geometry was checked programmatically, not visually.
Manual PDF, exact R 4.1 and other OS checks were not run. The initial isolated
build attempt was interrupted while waiting; the successful retry and check
used access to the installed R libraries/Windows auxiliary processes.

New source: R/integrate.R, R/plot_integral.R;
tests/testthat/test-integrate.R; three corresponding generated Rd files.
Updated NAMESPACE, DESCRIPTION, README and inst/examples/integral-review.R.
No Phase I calculation or graphic implementation file was changed.
Family C exports: vc_accumulation, vc_fundamental, vc_plot_accumulation.
Accumulation reuses vc_integrate independently at each upper limit, preserving
orientation, input order and all diagnostic results. Fundamental-theorem
exploration reuses vc_derivative on numerical integrals at three scales and
propagates quadrature error estimates through the difference coefficients.
Results are consistent/mismatch only when sensitivity and quadrature
diagnostics resolve; otherwise inconclusive. No theorem hypothesis is proved.
Two-panel animation uses stored accumulation and optional derivative comparison,
signed heights and a synchronized zero-to-A segment. No integrals are rerun
in graphics. integral-review.R now generates/exports six widgets.

New source: R/accumulation.R, R/plot_accumulation.R;
tests/testthat/test-accumulation.R; three corresponding generated Rd files.
NAMESPACE, DESCRIPTION, README and the existing review script were updated.
Family C verification (2026-11-01): source regression and installed-archive
tests passed 788 expectations (114 new); 0 failures, warnings or skips.
R CMD build succeeded, followed by R CMD check --no-manual --no-build-vignettes
on the archive: Status OK, 0 errors, 0 warnings, 0 notes (R 4.6.1, Windows 11).
Logs: integral-C-build.log, integral-C-check.log and latest R-CMD-check.log.
The prior archive's R files were compared byte-for-byte with this archive:
none changed or removed; only the two new R files were added (see
integral-C-preservation.txt). Branch remains rebuild-v2 and original master
and 47 functions are unchanged. No merge, push or publication.
During development one graphical regression errored on a missing animated
trace label; it was corrected before the successful final regression/check.
No current test failed or was skipped. Six HTML widgets exported successfully
by the updated reproducible script, including two accumulation examples.
Human visual inspection, exact R 4.1, other OS and PDF manual remain pending.
No Phase I or families A/B calculation/graphic implementation was changed.
Family D (2026-11-01) exports: vc_area, vc_revolution, vc_arc_length,
vc_surface_area, vc_plot_area, vc_plot_revolution. Geometric area is distinct
from signed integral. Volumes support both independent coordinates, shifted
horizontal/vertical axes, washers with correct axis-straddling radii and shells
restricted to one side of the axis. Length/lateral surface integrands reuse
vc_derivative or supplied df; derivative uncertainty remains distinct from
quadrature diagnostics. Optional disk end caps recover the original
graph-to-axis total surface area. Known breaks support crossings/corners.
3D surfaces retain axis/profile/color/opacity/scene controls, add inner/end
boundaries and optional section playback. No quadrature runs in graphics.

New files: R/applications.R, R/plot_applications.R,
tests/testthat/test-applications.R, six generated Rd topics and
development/PHASE-II-REVIEW.md. NAMESPACE, DESCRIPTION, README, AGENTS.md,
common integral review script and permanent records were updated.
Source regression: 912 expectations passed (124 new family D expectations),
0 failures/warnings/skips. Analytical, degeneracy, validation, convergence and
mesh/frame checks passed; all eleven integral HTML widgets exported.
Final verification: 914 expectations passed in the installed built archive
(126 family D additions over the previous 788); 0 failures/warnings/skips.
The source suite passed 912 before the namespace correction; the final focused
suite passed all 126 application expectations, including two added static
selection regressions. The final built-archive check reran the entire suite.
Final R CMD build succeeded. R CMD check --no-manual --no-build-vignettes on
the rebuilt archive returned Status OK: 0 errors, 0 warnings, 0 notes, using
R 4.6.1 on Windows 11 x64. The initial tail namespace NOTE is resolved and
retained in integral-D-initial-check.log for traceability. Canonical logs are
integral-D-build.log, integral-D-check.log and latest R-CMD-check.log.
The final archive's old R files match the family C archive byte-for-byte;
none changed or was removed (integral-D-preservation.txt). Only the two new
family D R files were added. Master is still the pinned original commit and
no tracked root function was changed. No merge, push or publication occurred.
No human visual review, exact R 4.1/other OS checks or PDF manual generation
has been performed.
The four permanent Phase I pending items remain open. Next step is academic
evaluation of Phase II, not automatic Phase III implementation.

## Previous Phase I verification (historical)

# Development status: Phase I ready for academic evaluation

## Implementation status
The authorized Phase I functional module is implemented and software-verified.
Academic acceptance and human rendered visual inspection remain pending.
No Phase II implementation or automatic continuation is authorized.

Branch: rebuild-v2. Development package: vectorialcalculus 2.0.0.9000 in next/.
Original master remains 3a826de810bc555636afd3c1796ff711d249cab9; all 47 original
exports and tracked root files remain unchanged. No merge, push or publication.
The five previously approved R implementation files were compared against the
previous built archive (normalized line endings) and are unchanged.

## Implemented inventory: 18 public functions
Calculation: vc_limit, vc_derivative, vc_secant, vc_tangent, vc_differential,
vc_taylor, vc_critical_points, vc_classify_critical, vc_concavity, vc_newton.
Visualization: vc_plot_limit, vc_plot_secant, vc_plot_tangent,
vc_plot_differential, vc_plot_taylor, vc_plot_critical_points,
vc_plot_concavity, vc_plot_newton.

First derivatives and direct second-difference engines are reused. No repeated
numerical differentiation, redundant inflection-only wrapper or new S3 class
was introduced. Calculations depend only on base/recommended R (stats);
Plotly remains optional. Refinement failures/rejections and Newton termination
reasons are explicit. Stationary, nonsmooth, flat and unresolved evidence stays
distinct; inconclusive curvature does not automatically classify an extremum.

## Verification executed
- Full R 4.6.1 / Windows testthat regression: 46 blocks, 553 passing
  expectations; zero failures, skips, errors or unexpected warnings.
- All earlier regression tests retained, with the review script expectations
  expanded from four to eight widgets. No test removed for a passing result.
- Analytical cases: polynomials (including flat/high-order stationary points),
  trigonometric/exponential references, real cube root, nonsmooth functions,
  domain gaps/discontinuities, removable/incompatible/unbounded limit probes,
  known Newton roots/cycles/failures, and box-volume maximum 2000/27 at 5/3.
- Controls/degeneracies: invalid/nonfinite values and stencils; tolerance and
  discretization effects; large integer bounds; derivative unreliability;
  initial roots, zero/single/multiple animation steps; refinement iteration
  errors and rejection of a discontinuous sign crossing without a root.
- Base/recommended-library-only calculation smoke tests passed under both
  R 4.6.1 and R 4.4.2, without loading plotly/ggplot2 namespaces. R 4.4.2 did
  not run the complete graphical/testthat suite.
- inst/examples/visual-validation.R verified analytical references and trace
  geometry for all eight plot families, and exported index.html plus eight
  widgets and local assets to next/visual-review/.
- R CMD build --no-build-vignettes: PASS.
- R CMD check --no-manual --no-build-vignettes on the final built archive:
  Status OK: 0 errors, 0 warnings, 0 notes. Installation, namespace/code,
  documentation, examples and installed-package tests all passed.
- Final source archive (workspace-relative):
  checks/phase1-delivery/vectorialcalculus_2.0.0.9000.tar.gz
  SHA256: A1C2BBBC62998550DA489F809B2C7DC90A44639CABCF544D93D1A3EBFD959D43.
- Logs: phase1-tests.log, phase1-build.log, phase1-check.log;
  R-CMD-check.log is the latest canonical check record.

## Unexecuted / pending evaluation
- Human visual layout/interaction QA is not claimed. Open next.Rproj and
  source inst/examples/visual-validation.R; use its named plots/HTML menu.
- Exact R 4.1.0, non-Windows execution and PDF manual generation not performed.
- Numerical classifications are conditional evidence, not mathematical proofs;
  finite grids are not complete. Singular inflection conventions and scale/
  neighborhood choices are explicit academic evaluation questions.
- Shrinking-step secant playback is preserved in 1.0.5 but not yet reproduced
  in the new secant widget. Newton playback is recovered and regression-tested.
- No performance claim or benchmark. See ISSUES.md and PHASE-I-REVIEW.md.

CAPABILITIES.md contains the 47-export destination/preservation table and
new/recovered capability comparison. The historical proposal is superseded by
module-level authorization. Wait for the author's academic review before II.

## Family A verification
Final installed-package suite: 583 passing expectations (553 Phase I plus 30
family A checks), zero failures, warnings or skipped tests. R 4.6.1 / Windows.
R CMD build succeeded; built-archive R CMD check --no-manual
--no-build-vignettes returned Status OK (0 errors, 0 warnings, 0 notes).
The RStudio review script executed noninteractively and verified frame counts
and analytical convergence. No human visual inspection was performed.
Archive: checks/integral-A/vectorialcalculus_2.0.0.9000.tar.gz (workspace-relative).
Families B, C and D are still pending, not blocked and already authorized.

## Consolidated human review preference (2026-11-04)
The user requests one human review at the end of development, using the
common project-review menu. Accumulate all visual/academic pending items in
that single review instead of requesting per-block reviews. Automated tests,
geometry assertions, build/check and compatibility checks continue separately.
No human QA is considered completed by this scheduling preference. This does
not authorize Phase IV or change existing scope/platform limitations.

- 2026-12-25: `vc_solid_limits()` (R/api-solid-order.R) adds solids in the six orders of integration, at Julian's request; letters read innermost first, as in the integral.
