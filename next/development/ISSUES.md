## Phase IV J: Gauss divergence theorem

The theorem comparison supports axis-aligned boxes. The caller supplies
field smoothness on a neighborhood. Numerical agreement is diagnostic.
Central stencils can leave the box. Numerical divergence sensitivity and
quadrature indicators are separate. Consolidated human review, exact R 4.1
and other systems remain open.

## Phase IV I: Stokes theorem

One rectangular parameter patch is supported. The caller supplies the
smoothness, boundary and orientation hypotheses. Numerical agreement
does not establish them. Central stencils can leave the supplied domains.
Surface, boundary and curl sensitivity remain separate from quadrature.

## Phase IV H: Green circulation

The Green comparison supports one strip between graphs. It requires
caller-supplied smoothness, boundary and field hypotheses. Numerical
agreement is diagnostic. Regions with holes require decomposition.
Central stencils can leave the domain. Supplied derivatives and planar
rotation are supported. Stokes and the divergence theorem follow.

## Phase IV G: Surface integration

Parametric area counts multiplicity. Flux orientation comes from parameter
order or the explicit graph up/down option. Finite sampled derivatives do
not certify global orientation, injectivity or regularity. Numerical
stencils can leave the parameter domain. Quadrature diagnostics omit
derivative error. Ruled and parametric plots consume independent samples.

## Phase IV F: Line integrals

The original spatial work drops the last interval before applying Simpson
when the sample count is even. The new work API integrates the full
interval and reverses sign with traversal. Scalar line integration uses
arc length and preserves the sign of the density. Numerical derivative
sensitivity and quadrature indicators are separate. Adaptive samples can
omit endpoints in the stored-data plot.

## Phase IV E: Vector fields

The display uses proportional arrow lengths. Divergence and curl retain
the full Jacobian and report sensitivity for the relevant entries.
Fixed-step trajectories use physical velocity and can leave the sampled
display domain. Time-dependent results are pathlines. RK4 has no adaptive
error estimate or boundary event handling.

## Phase IV D: Osculating geometry

The original ribbon omits the curve sample at an inflection along with
the undefined normal section. The reconstruction preserves the curve and
leaves a gap in the ribbon. The sampled surface and disks approximate the
geometry. Sampling can miss unsampled degeneracies. The frame diagnostics
are heuristic, and central stencils may leave the supplied curve domain.
Geometry outside the representable coordinate range is unavailable.
The consolidated human review and exact R 4.1/other operating systems
remain open.

## Phase IV C: Curvature and torsion

The original curvature_torsion3d stencil returns the negative third
derivative. On (t,t^2/2,t^3/6) at zero, curvature agrees and the original
torsion is -1 instead of the analytic +1. The original remains preserved.
The new numerical third derivative uses central divided differences at
three scales. Step refinement and roundoff indicators are heuristic.
Torsion requires resolved nonzero curvature and its status identifies
an unresolved third-derivative projection. Exact R 4.1, other operating
systems and the consolidated human review remain open.

## Phase IV B: Frenet frame limitations (2026-11-06)

Numerical direction indicators use a finite set of central samples and can
miss nonsmoothness, severe cancellation or oscillation. They are heuristics
for resolving speed and the perpendicular acceleration, without certified
error bounds. Stencils can leave the domain. Supply derivatives independently
when the mathematical derivatives are known. Zero speed leaves the entire
frame unavailable. Unresolved curvature leaves the tangent available when
velocity is resolved. The display uses the caller's sampled curve and scale.

The one consolidated human review, exact R 4.1 and other operating systems
remain pending. Scalar curvature, torsion, osculating geometry and the
additional Green, Stokes and divergence theorem modules remain open.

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

## Current audit: Phase III inventory audit (2026-11-04)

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


# Current pending/resolved items (2026-11-03)

## Phase III block F: Lagrange assessment (2026-11-03)

- The C2 option is a caller hypothesis about f AND all g components, not a
  stencil conclusion. Approximate feasibility, Lagrange stationarity and rank
  never prove exact extremum existence or completeness. Only supplied candidates
  are assessed; no constrained root search, inequalities or global optimizer.
- Full row rank is required for the regular tangent-space test. Dependent,
  redundant or singular constraints remain inconclusive even if the actual
  feasible geometry has an extremum. SVD multipliers at deficient rank are
  minimum-norm diagnostics, not unique. Regular m=n cases have zero tangent
  dimension and no directional extremum label is supplied.
- The Jacobian rank allowance and eigenvalue margins are empirical, not
  certified perturbation or tangent-basis error bounds. Constraint/variable
  units affect rank and derivative diagnostics. Example: multiplying x+y-1 by
  1000 preserves the exact problem but can fail raw Hessian stability at default
  atol; an explicit informed atol=1e-7 resolves this analytical test. No raw
  engine flag is silently relaxed. High offsets and near-zero curvature remain
  conservative failure cases. Unavailable component Hessians stop assessment.
- Both small coordinate-side Lagrange residuals avoid ordinary cusp cancellation,
  but finite tests cannot establish derivative existence. Raw strict individual
  gradient/Jacobian flags remain visible. Centered interior stencils are required;
  automatic one-sided boundary fallback is not used for a neighborhood C2 test.
- Original label audit: lagrange_check returns indeterminado for the known
  maximum of -(x^2+y^2) on x+y=1 at (.5,.5), and minimo for x^2+y^2 at (0,0)
  even though the same constraint residual equals 1. Original unchanged; new
  feasibility/stationarity gates and reduced Hessian correct these examples.
  The shared findings CSV uses NA for the categorical missed-maximum finding,
  rather than inventing a numeric error magnitude.
- Plot arrows have true stored magnitudes times a shared display scale. Weighted
  constraint gradients sum to grad f; each individual weighted vector need not
  match it. Arrowhead annotations are static: legend toggles trace lines, while
  show_gradients/show_weighted control the complete arrow display on regeneration.
  Singular zero sets may not render as curves; absence of a sampled contour
  never proves no feasible point. Human interactive inspection remains pending.
- Leading-minor arrays are not duplicated as a universal classifier. The
  bordered matrix remains available for teaching with appropriate hypotheses.
  No-constraint assessments use the existing vc_classify_stationary API.

## Phase III block E: Newton systems (2026-11-03)

- Exact local Newton theory needs smoothness, a nonsingular true Jacobian and
  an appropriate initial point. Numerical Jacobians/damping do not guarantee
  global convergence, uniqueness, existence or a quadratic rate.
- The numerical matrix engine retains conservative entry flags. A perfectly
  smooth zero partial can fail side checks when curvature/offset dominates
  the step. The solver stops as jacobian_unreliable rather than suppressing
  evidence. Rescale, choose an informed step or provide an analytic Jacobian;
  supplied matrices are validated, not certified mathematically correct.
- Absolute residual, sensitivity and reciprocal-condition thresholds depend on
  units. No automatic variable/residual scaling, pseudoinverse, trust region,
  least-squares solver or nonsquare system is provided. Singular/ill-conditioned
  matrices are diagnosed. A failed safeguard does not prove no root exists.
- Trials outside the field domain, changed output names/dimension and collapsed
  coordinates are retained as failures. Rejections never replace the last valid
  iterate. Fixed maximum halvings can stop even if a smaller step could work.
- New legacy audit finding: newton_raphson2d uses outer(x,y) as Plotly z, while
  Plotly expects y rows/x columns. For (x^2+2*y^2-1,x-2*y), [-1,1]^2 with n=51,
  maximum entry discrepancies are 1 and 6. Recurrence values are still compared
  directly; the original remains untouched. This is a sampled-matrix finding,
  not a claim that a human inspected either rendered widget.
- Only 2D zero-contour playback is supplied. Rejected-trial display is a labeled
  static overlay of all rejected attempts, not a time-resolved trial animation.
  Sampled contours may miss tangencies/narrow features; terminal frames and
  accepted coordinates are programmatically checked, human QA remains pending.

## Phase III block D: stationary search and conditional labels (2026-11-03)

- Finite differences and finite searches cannot certify differentiability,
  existence/completeness of roots, or mathematical stationarity. The C2 option
  records a caller hypothesis; it is not inferred from Hessian symmetry.
- The both-small-side criterion rejects ordinary cusps/cancellation, but can
  reject highly curved smooth minima if steps or tolerances are unsuitable.
  Original gradient flags remain unchanged. Scaling/tolerance choices matter.
- Positive/negative definiteness with empirical matrix allowances is numerical
  evidence only, not a certified eigenvalue-error bound. Semidefinite and
  unreliable Hessians are inconclusive; no higher-order test is supplied.
- Search windows are not field domains; centered stencils may extend outside
  them. Bounds within tol_merge reject boundary hits. Boundary/constrained
  extrema and nonsmooth critical points need separate future methodologies.
- Minimizing squared gradient norm can stop at nonzero residuals, miss roots
  or fail. Every run retains errors/stopping codes and every objective probe.
  There is no Newton solver or global convergence guarantee. Explicit starts
  replace automatic/random grids; callers control coverage and resource use.
- Plot histories contain objective evaluations, not optimizer iterations or
  descent flows. Deterministic display thinning retains first/last valid rows;
  the complete underlying history remains available. Only 2D contour geometry
  is supplied; original 3D critical-point surface representation is pending.
- Human interactive review remains pending. Do not equate programmatic data
  checks, PDF compilation or optional older-R smoke tests with rendered QA.
- The previous stale partial_derivatives_surface inventory row is resolved by
  explicit fx/fy/f0 comparisons; this does not imply a full audit of all 47.

## Phase III block C: derivative matrices (2026-11-02)

- Jacobian entry checks are not total differentiability or chain-rule proofs.
  Field output dimension/names must remain fixed; no signature/shape guessing
  or silent component recycling is performed. Cache reuse assumes deterministic
  field values. Actual evaluation counts are recorded, not a speed benchmark.
- Hessian diagonals and mixed rectangles require finite interior stencils.
  One-sided Hessians, automatic domain fallback and certified errors are absent.
  All three relative scales and roundoff indicators remain visible.
- Near-zero Hessian entries, even true zero cross terms of a smooth field,
  may fail conservative roundoff flags at the default step, especially with
  nonzero offsets. Failed flags do not prove nonsmoothness. Inspect h/tolerances
  and scaling rather than interpreting a stable returned zero as exact.
- A rectangle-based symmetric matrix does not establish equality/existence of
  ordered mixed partials. Regression: f(0)=0, f(x,y)=xy*(x^2-y^2)/(x^2+y^2)
  has unequal ordered mixed partials at zero. Equal aspect ratio gives a stable
  symmetric zero matrix; steps with ratio 1:2 give mixed entry -0.6, also stable.
  This demonstrates why the full numerical flags are not C2 certification.
- No Hessian eigenvalue label or extremum classification is made. A Hessian
  alone is not a critical-point test. The original private Hessian is extracted
  as its unchanged definition and evaluated with explicit f/n/step bindings;
  no optimization search, random starts or global RNG changes are invoked.
- Matrix graphics select stored levels, not new calculations. The common color
  scale is fixed across levels, entries/annotations change together and flags
  apply to the overall three-scale test. Mirrored lower Hessian entries are
  labeled as such in hover. Large matrices can be costly to compute/display;
  no high-dimensional performance claim is made.
- Human rendered review, exact R 4.1/other OS and possible higher one-variable
  Taylor orders remain pending. Existing legacy findings stay recorded; this
  is not an exhaustive audit of all original functions or CRAN equivalence.

## Phase III block B: local models and legacy finding (2026-11-02)

- Candidate affine models and linear functionals are not automatically total
  differentials. Stable partials and decreasing remainders along finitely many
  probes cannot prove total differentiability. The existing cubic-ratio
  counterexample retains normalized remainder 1/(2*sqrt(2)) under shrinking
  diagonal increments despite reliable coordinate diagnostics.
- Remainders include gradient estimation error and floating-point subtraction;
  a residual floor does not by itself establish nonsmoothness. Zero increments
  have undefined normalized remainders. Known coordinate domain boundaries may
  require explicit one-sided gradient methods; probe endpoints can still fail.
- Requested/actual increments are distinct in diagnostics. Active-coordinate
  collapse and step underflow/overflow stay explicit. Callable functions reject
  invalid/nonfinite quantities. Nonfinite probe outcomes are missing diagnostic
  values/statuses, not valid zeros or fabricated field values.
- Global implicit coefficients may overflow even when a centered affine model
  is usable. The offset then stays NA with coefficient_status. Unit normal
  normalization can lose components at extreme scaling; NULL/normal_status
  retains that failure instead of destroying the model or returning a false
  normalized vector. Geometry applies to a candidate graph hyperplane.
- Confirmed original plot_surface_with_tangents grid finding: expand.grid
  varies x fastest, but the subsequent matrix is treated as y rows/x columns.
  On f(x,y)=x^2+2*y^2 with both bounds [-1,3], n=21, the original surface
  differs from correctly ordered sampled heights by up to 9. Original tangent
  slopes match the reconstruction. The new mesh is corrected and tested with
  asymmetric bounds/field; the original file remains untouched. This finding
  is recorded in legacy-findings.csv and the side-by-side page, not hidden as
  visual parity or a complete audit of all 47 original functions.
- New normal/plane/section/probe geometry is tested programmatically. Human
  rendered/academic review is pending. Rows without valid actual/model values
  stay in diagnostics but are omitted from the display with a title count.
- Hessians, Jacobians, critical-point analysis, later multiple integration and
  Phase IV are not implemented by this block. Exact R 4.1/other OS checks and
  possible higher one-variable Taylor orders remain open.

## Phase III block A (2026-11-02)

- Partial derivatives, even when finite coordinate checks pass, do not prove
  total differentiability. Tests include a continuous field with stable
  partials and directional restriction but a genuine gradient-dot mismatch.
- Directional estimates use their own line restriction. Optional dot products
  are conditional comparisons; compatible never means a differentiability
  certificate. Symmetric cusp quotients retain failed side diagnostics.
- Central stencils may leave domains. Explicit per-coordinate one-sided
  methods are supported, not silently chosen. Gradient flags inherit the
  accepted engine's conservative behavior at smooth stationary points.
- Tiny active direction components can collapse at a finite point despite
  apparently reasonable line steps. These are errors; rescale or use exact
  zero components for mathematically axis-aligned directions. Trigonometric
  cardinal-angle roundoff is handled explicitly in the example, not silently
  snapped inside the engine. Units/coordinates use the Euclidean convention.
- Graphics support dimension two (contours, scalar surface) or three (domain
  vectors). No four-dimensional scalar-field surface or arbitrary-dimensional
  viewer is claimed. Finite samples can miss singularities; human rendered
  review remains pending. Optional stored-direction playback is independent
  of the original widget's timing and display scale.
- Original maximum-alignment highlight is not asserted as a theorem or ported
  as unconditional optimization. Later differential/optimization topics must
  state the differentiability assumptions needed for that interpretation.
- Initial new plot tests caught an incorrect inner vapply template in grid
  sampling; scalar templates fixed both views. Final coordinate/mesh tests
  verify asymmetric fields to detect axis transposition. No old test removed.
- Full R 4.1/other OS checks, human academic/visual review and possible higher
  one-variable Taylor orders remain pending. Phase III later blocks and all
  Phase IV implementation are not part of this delivery.

- Resolved implementation gap: shrinking-step secant sequences and playback
  now reuse accepted engines. Actual central chords correct the former anchor
  geometry. Frame/endpoint tests passed; human rendering approval is still open.
- Resolved manual-generation gap: R CMD Rd2pdf generated 44 pages and all 36
  public topics were found. All pages were rendered to a contact sheet, with
  detailed checks on long-usage pages. Standard Rd overfull line notices remain
  typographic diagnostics; inspected content stays readable/on-page.
- Still open: human interactive/academic review, exact R 4.1 and other OS
  verification. Local Windows R 4.4.2/4.5.0/4.6.1 passed only the documented
  base/recommended smoke matrix; only R 4.6.1 runs the full software checks.
- Taylor orders above two remain a possible future extension, not a promised
  implementation. No unstable repeated numerical differentiation is introduced.
- Connecting scripts load original files in isolated environments without
  modifying them. Old central line anchoring and endpoint-derived Darboux
  labels are not silently copied as mathematically valid behavior.
- Full numerical limitations below remain applicable. Historical unresolved
  secant/manual statements are superseded by these evidence-based resolutions.

# Historical Phase I limitations and academic questions

## Numerical evidence, not certification
- No finite sampling proves limits, differentiability, continuity, completeness,
  extrema, inflections or global Newton convergence. Labels are conditional
  evidence, with raw samples/residuals/diagnostics retained.
- h, h2, radius, grid resolution and tolerances are scale dependent. Offsets,
  cancellation, underflow, aliasing and narrow features can evade all checks.
- The unchanged derivative engine has conservative side-agreement flags at
  smooth stationary points. Classification distinguishes the stable central
  estimate, persistent side gaps and stable neighboring derivative signs.
- Second-difference indicators are heuristics, not rigorous error bounds.
  High-order or nearly flat extrema may remain inconclusive; low-derivative
  bands can contain isolated roots, which are retained rather than discarded.
- Finite limit probes return no asserted infinity. Unbounded/oscillatory or
  unavailable samples can remain unresolved. f(x0) is not evaluated.
- Searches are finite and not complete. Nonzero derivative residuals and failed
  refinements are recorded, not silently treated as a root or proof of absence.
  Interior candidates and separately sampled boundaries are distinguished.
- First-sign tests theoretically concern whole punctured neighborhoods; three
  sampled radii cannot establish that hypothesis. A small second derivative
  alone does not force minimum/maximum classification.
- Concavity regions cover sample spans only. Smooth inflection candidates and
  continuous curvature changes with unresolved differentiability are separate.
  The preferred academic convention for singular inflections remains to review.
- Newton is undamped/unbracketed, with no multiplicity correction. Absolute
  f_tol and derivative_tol require scaling. Numerical success is a stopping
  criterion, not a theorem or a root error bound. Supplied df is not proved.
  Conservative numerical derivative diagnostics may terminate near flat or
  multiple roots; an analytical derivative can avoid that particular limitation.
  No fallback is silently substituted. Rejected trials preserve the last
  accepted point, and cycle detection is not a proof of detecting every cycle.
- Taylor is limited to orders one/two. There is no general high-order symbolic
  differentiation or rigorous Taylor remainder engine.

## Graphics and verification
- Human rendered visual inspection has not been performed. Eight interactive
  HTML widgets and their verified geometry/analytical references are ready for
  RStudio/browser review. Sampling can miss singularities between finite points.
- The original shrinking-step secant animation remains unchanged in 1.0.5 but
  is not reproduced in the new secant widget. This explicit graphical parity
  gap is preserved for academic evaluation; Newton step playback is recovered.
- Initial-root and single-step Newton widgets are static intentionally, avoiding
  the legacy single-frame animation error or any invented terminal step.
- Export reruns retain older asset directories rather than deleting user files.
- Full automated verification uses R 4.6.1 on Windows. Base/recommended-library
  smoke calculations also run on R 4.4.2. Exact R 4.1, non-Windows execution and
  PDF manual generation remain unexecuted. No benchmark/performance claim.
- The baseline is the pinned GitHub source declaring 1.0.5; byte-for-byte
  equivalence to the published CRAN archive has not been checked.

## Resolved software findings
- Legacy initial-root handling, fabricated final Newton step and zero/single-
  frame animation failure are not copied into the new implementation.
- Invalid-domain probes now yield missing diagnostics without warning storms.
- Large integer interval bounds are converted to double before width arithmetic.
- Refinement iteration errors and residual rejections are traceable in tables.
- The first single-step plot test was corrected to use a supplied exact slope;
  numerical slopes may legitimately produce more than one computed step.
- No test was removed to obtain a pass. Final results are in STATUS.md/logs.

Historical scope restriction above is superseded by the author's Phase II A-D
authorization, recorded in AGENTS.md and the current STATUS.md.


## Phase II active scope
Family A has no certified Darboux infimum/supremum engine. Left/right and
midpoint sums are tagged sums only; finite refinement does not prove
convergence or integrability. Families A-D are implemented for academic
evaluation. The four Phase I pending
items are carried forward explicitly in STATUS.md and are not closed.
Riemann widgets have automated geometry checks, not human rendered visual QA.

## Family B limitations (2026-11-01)
- Richardson error estimates assume smoothness and asymptotic refinement.
  Agreement between grids is not a certified bound. A tested missed-bump
  counterexample returns zero estimated error despite nonzero true integral.
- Adaptive estimates/status are QUADPACK diagnostics, not mathematical proofs;
  failures remain explicit and tolerance_met is false after reported failure.
  Known singularities/discontinuities should be split by the caller. Infinite
  bounds, automatic singularity discovery and certified integration are absent.
- Fixed Simpson/trapezoid meshes are regular; arbitrary custom-grid Simpson
  weights are not implemented. Returned fixed estimate uses 2*n cells.
- Quadrature interpolants and signed fills are geometry-tested, not visually
  reviewed by a human. Adaptive internal nodes are unavailable and not drawn.
  Log axes may hide nonpositive values and cannot faithfully represent signed
  areas across zero. Keep linear axes for signed-area interpretation.
- Equal bounds return zero without evaluating f, not evidence that f is
  defined or integrable near the point. Geometric areas belong to family D.
- R 4.1, other operating systems and manual PDF generation remain unverified.
  All four Phase I pending items remain open; no old capability was removed.

## Family C limitations (2026-11-01)
- Fundamental-theorem exploration is numerical evidence under unverified
  integrability/continuity hypotheses. A consistent flag is not a theorem
  proof; point discontinuities can yield mismatch and jumps inconclusive.
- Small differentiation steps amplify quadrature uncertainty. Propagated
  error indicators are heuristic, since family B errors are not certified.
  Finite-grid aliasing/missed features remain possible despite all checks.
- Central differences can leave the domain. Such failures are retained as
  inconclusive diagnostics when f(x) itself is finite. Explicit forward or
  backward methods give one-sided evidence only. Nonfinite f(x) is an error.
- Each accumulation limit is integrated independently; costs grow with grid
  size. Derivative stencils cache only within each comparison point. No
  symbolic primitive, global theorem certification or rigorous error bound.
- Animated fills sample f and accumulation curves join stored nodes linearly;
  neither supplies additional quadrature accuracy. Positive/negative colors
  indicate heights, not the sign after reversing bounds. Geometry tests cover
  every frame and both panels; no human visual validation is claimed.
- During development Plotly inherited line styles into markers and stripped
  the label of a one-point animated trace. Explicit inheritance controls and
  meaningful zero-to-A segments resolved this; regression verifies modes,
  synchronized ordinates and the shared x/bottom y axis. No test was removed.
- Phase I human visual QA, shrinking-step secant animation, exact R 4.1/other
  OS checks and possible higher Taylor orders remain explicitly pending.

## Family D limitations and assumptions (2026-11-01)
- Geometric estimates are not certified. Known crossings/corners can be supplied
  as breaks, but none is claimed to be found automatically. Absolute-value
  cusps, oscillations and thin regions may defeat finite quadrature/sampling.
- Shell intervals crossing the rotation axis are rejected: opposite shells
  can overlap radially. Splitting and summing both sides can still double-count.
  Union-aware shells for such regions are not implemented; use an appropriate
  washer description or a separately justified geometric decomposition.
- Each planar region must be described by a single segment between two graphs
  per independent coordinate. Arbitrary multi-component cross sections require
  justified decomposition; no automatic region topology engine is provided.
- Graph-length/surface integrands require rectifiability and appropriate
  derivatives. Supplied derivatives are assumed correct. Central numerical
  stencils can leave the domain or cross corners; use df/breaks appropriately.
  Quadrature error estimates omit numerical derivative uncertainty. Separate
  derivative sensitivity flags are retained and may fail even when quadrature
  tolerance is met. Surface parameterization must avoid multiplicity.
- Surface end_caps add end disks for a single graph-to-axis solid only.
  This is not the full boundary-area engine for arbitrary washer/shell solids.
  Plot caps are independent of area calculations. Zero intervals give zero
  geometric measures without evaluating functions or counting coincident caps.
- Plot envelopes, meshes and section rings are sampled and geometry-tested;
  human rendered inspection of the eleven Phase II widgets is pending.
  Scene overrides/nonlinear display scales can distort geometric proportions.
- No new mandatory dependency, original function deletion or Phase III work.
  All Phase I pending items and R 4.1/other OS/manual PDF limitations remain open.
- Initial family D check reported a namespace NOTE for unqualified tail in
  static section selection. Base indexing replaced it without adding utils;
  a static multi-section regression verifies selection of the last section.
  Initial roxygen interval notation and multiplication formulas were also
  corrected to avoid accidental Markdown links/emphasis. Final results, not
  the initial note, are reported in STATUS.md and integral-D-check.log.

## Block G limitations (2026-11-04)
- Nested fixed-rule error propagation is heuristic, not a rigorous bound.
  Finite sampling can alias oscillations: cos(8*pi*x)^2 on the unit square
  with initial 2-cell Simpson grids returns 1 and near-zero error, while the
  true integral is 1/2. This passing tolerance flag is regression-tested.
- Inner ordering is checked only at evaluated outer nodes. Caller supplies
  a justified region and Fubini/integrability assumptions. Split known
  discontinuities, singularities and disconnected sections explicitly.
- Signed integrals are not geometric volumes. Outer reversal is supported;
  reversed sampled inner limits are rejected rather than silently repaired.
- Full cached inner results cost memory quadratic in fixed grid sizes.
  Only fixed Simpson/trapezoid rules are included; adaptive nested and polar
  integration are deferred. Domain polygons join sampled boundaries linearly;
  human rendered/academic review remains pending. Existing exact R 4.1/other
  OS and higher scalar Taylor pending items are retained.
- Initial focused tests corrected scalar-versus-vector field evaluation,
  analytical triangle expectation (2/3), partition error text capitalization
  and a deprecated initial Plotly inherit argument. Earlier engines unchanged.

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

Initial focused correction concerned Plotly title metadata representation only.

## Consolidated human review preference (2026-11-04)
The user requests one human review at the end of development, using the
common project-review menu. Accumulate all visual/academic pending items in
that single review instead of requesting per-block reviews. Automated tests,
geometry assertions, build/check and compatibility checks continue separately.
No human QA is considered completed by this scheduling preference. This does
not authorize Phase IV or change existing scope/platform limitations.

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
