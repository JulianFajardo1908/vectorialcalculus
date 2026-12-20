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

## Historical implementation blocks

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

# Current block G: Cartesian double integration (2026-11-04)

55 public functions; common review 50 widgets / 36 comparisons / 47-map / 4 findings.
Fixed nested rules reuse vc_integrate unchanged. Human visual review and
exact R 4.1/other OS remain pending. Older counts below are historical.

# Phase III: progressive multivariable reconstruction

Current block F: equality-constrained Lagrange assessment, 53 public functions;
shared menu 47 widgets, 34 numerical comparisons and four original audit findings.
Blocks A-F are implemented progressively; multiple integration is next. All
older counts below are historical snapshots. Phase III is not complete.

Current block E: Newton systems, 51 public functions; shared review 44 widgets,
28 numerical comparisons and two explicit original grid-orientation findings.
Blocks A-D are implemented; counts and exclusions below are historical per-block
snapshots. Phase III remains in progress; Lagrange and multiple integration
remain subsequent topics. No Phase IV work has started.

## Historical block snapshots

Current matrix block C adds vc_jacobian, vc_hessian and vc_plot_matrix.
Package total: 46. The shared menu has 37 widgets and 21 numerical comparisons;
previous counts below are historical block milestones. Critical-point search
and classification are still not implemented by this matrix block.

Current block B extends block A with vc_linearization and
vc_plot_linearization. Package total: 43 exports. The common review now has
33 widgets and 18 numerical comparisons; the earlier counts below record
the block A milestone. Phase III remains in progress.

The user requested the next part after the continuity delivery. Starting Phase
III was explicitly announced; it does not certify completion of human visual
or academic review. Work continues in small verified blocks, preserving master,
all 47 original functions, the accepted scalar engines and the common review.

## Block A implemented: coordinate and directional differential calculus

| Public function | Purpose | Reused foundation |
| --- | --- | --- |
| vc_partial | One coordinate restriction | vc_derivative |
| vc_gradient | All coordinate partials and diagnostics | vc_partial |
| vc_directional | Direct unit-direction line restriction | vc_derivative |
| vc_plot_gradient | Contours/2D or 3D domain vectors and stored directions | Original gradient_scalar/gradient_direction2d representations |
| vc_plot_directional | Actual directional curve and numerical tangent on a scalar surface | Original directional_derivative3d representation |

Scalar fields take one numeric vector. Multiple-argument functions use explicit
wrappers; errors are not masked by automatic signature fallback. Calculation
requires only base/recommended R. Plotly remains optional for visualization.
All five functions accept native pipes in their first argument.

For f(v)=v[1]^2+2*v[2]^2 at (1,1), gradient=(2,4), and unit direction
(3/5,4/5) gives 4.4. The second partial is literally the accepted derivative
of the coordinate slice t -> f(c(1,t)), connecting Phase I to this block.
The common menu compares these values with original source, in addition to
the existing one-variable/solid comparisons. The 47-export map is retained.

## RStudio

Open next.Rproj:

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-gradient_animation"]])
print(project_review$plots[["phase3-directional_surface"]])
```

For this block alone:

```r
source("inst/examples/multivariable-review.R")
multivariable_review$gradient$table
multivariable_review$directional
```

The shared export includes 29 widgets when original source is present: the
previous 25, three new multivariable views and the original gradient animation.
Ten old/new numerical comparisons and an additional slice-equivalence assertion
connect the reconstruction to its original algorithms. HTML pairs compare
gradient, secant and Riemann animations; controls are independent. Geometry
assertions are not human rendered visual inspection.

## Mathematical limits

Coordinate partials do not establish total differentiability. Directional
restriction derivatives are computed independently; the gradient-dot identity
is a conditional comparison, never substituted as the universal definition.
Tests cover polynomial, exponential, named/n-dimensional, extreme direction
normalization, domain/precision failures and counterexamples to that identity.
Active coordinates must move representably; undersized stencils are errors.
One-sided evidence is labeled and is not a two-sided derivative assertion.
No gradient maximum claim, Hessian, multivariate Newton or critical-point
classification is implemented here.

One regression counterexample sets f(0,0)=0 and
f(x,y)=x^3/(x^2+y^2) elsewhere. Its coordinate partials at zero are (1,0),
yet along u=(1,1)/sqrt(2) the line restriction is t/(2*sqrt(2)). The direct
directional derivative is 1/(2*sqrt(2)), whereas the dot product is
1/sqrt(2). Both finite checks can be stable, so the mismatch must remain
visible rather than be replaced by an assumed gradient identity.

## Subsequent topics, not implemented by this delivery

Continue progressively with total differentials/local models and tangent planes,
Jacobian/Hessian diagnostics, multivariable critical-point analysis and multiple
integration/regions in their appropriate curricular blocks. These topics must
reuse rigorous engines rather than transplant old mixed calculation/graphics
interfaces. Phase IV vector-field operations/integrals remain separate and
must not start automatically. See STATUS.md for actual verification results.

## Verified delivery (2026-11-02)

Full source and installed-archive regression: 1048 passing expectations,
0 failures, warnings or skips (91 new cases). R CMD build followed by
R CMD check --no-build-vignettes, including PDF manual: Status OK,
0 errors/warnings/notes on R 4.6.1 Windows. Fifteen base/recommended smoke
checks and source parsing passed on each local R 4.4.2, 4.5.0 and 4.6.1.
The 51-page manual contains all 41 public topics and was rasterized for layout
review; this does not replace human interactive/academic review. Existing R
files and original 47 functions were preserved unchanged. Exact R 4.1 and
other operating systems remain unexecuted, with all prior limitations retained.

## Block B: total differential candidates, affine values and tangent planes

One calculation interface is sufficient: vc_linearization returns the scalar
linear functional, affine evaluator, full gradient diagnostics and optional
remainder probes. There is no redundant plane-only calculation alias. For a
two-variable scalar field its affine graph is the candidate tangent plane.
Normal and implicit coefficients recover tangent_plane3d's computational
outputs; unavailable global offsets or unit normalization remain explicit,
without destroying a usable centered model. Callable increments are not unit
directions: the differential is linear and homogeneous in their magnitude.

For f(x,y)=x^2+2*y^2 at (1,1), differential of (0.1,0.2) is 1, local value
is 4, true value 4.09 and remainder 0.09. Halving increments reduces that
quadratic remainder by four. At the cubic-ratio counterexample above, the
normalized remainder stays 1/(2*sqrt(2)); stable partials do not supply a
mathematical total differential there. Finite good probes still cannot prove
differentiability in all directions. Actual representable displacements and
requested increments are retained separately.

vc_plot_linearization samples the surface and affine plane independently,
with true coordinate sections, candidate tangent lines, optional unit normal
and scale-dependent segments between predicted and actual heights. Invalid
probe rows remain in diagnostics but are omitted from geometry and counted.

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-linearization"]])
print(project_review$plots[["phase3-linearization_counterexample"]])
```

The common menu compares original total_differential_nd, tangent_plane3d and
plot_surface_with_tangents values/representations with the new model. The
original two-tangent plot has a confirmed surface-grid transpose on asymmetric
fields: scalar values are still compared, and a separate findings table/page
explains why the geometry is corrected rather than copied. Original files
are unchanged. Other original capabilities still require progressive audit;
this is not a blanket certification of all 47 functions.

Subsequent work: Jacobian/Hessian diagnostics, multivariate critical-point
analysis and multiple integrals in their respective blocks. No such algorithms
or Phase IV functions are added by this delivery. See current STATUS.md for
executed checks, unexecuted platform checks and retained visual-review limits.

Block B verification (2026-11-02): 1135 source/installed-archive expectations
passed (87 additions), 0 failed/warnings/skips. R CMD build and R CMD check
--no-build-vignettes including PDF manual: 0 errors/warnings/notes on R 4.6.1
Windows. Twenty base/recommended checks passed on each local R 4.4.2/4.5.0/4.6.1.
The compiled manual has 54 pages and all 43 public topics; rasterized layout
review is distinct from the still-pending interactive human review. Existing R
implementation files and all original source remain unchanged. The final
shared export passed all 33-widget, 18-numeric-comparison, 47-row-map and
documented-grid-finding checks. No other OS/exact R 4.1 verification is claimed.

## Block C: numerical derivative matrices

vc_jacobian accepts a vector-valued field, including scalar outputs, and returns
an m-by-n matrix. Outputs are rows, input coordinates columns. Every entry
reuses vc_derivative with full cached vector evaluations; names/dimension are
checked at every new point. Entry diagnostics and three relative refinement
matrices are retained. This generalizes the scalar gradient without changing it.

vc_hessian uses direct central differences: diagonal entries reuse the accepted
Taylor second-difference engine and mixed entries use the original four-corner
rectangle idea with actual widths. It never differentiates an approximate
gradient numerically. Estimates at initial, half and quarter steps include
roundoff diagnostics. The upper triangle is mirrored by construction; this
does not prove ordered mixed partial equality or C2 regularity. Point/step
scaling matters, and near-zero entries may fail conservative flags.

vc_plot_matrix serves both APIs. The relative-level slider changes stored
matrices and rounded annotations, with common color limits and unresolved-entry
markers. Hover includes coordinate/step/stability/roundoff details as applicable.
No critical-point location, eigenvalue classification or extremum claim is made.

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-jacobian_rectangular"]])
print(project_review$plots[["phase3-hessian_matrix"]])
print(project_review$plots[["phase3-hessian_offset"]])
```

Analytical cases include rectangular/nonlinear maps, gradient-as-one-row-Jacobian,
nonzero mixed polynomials, trigonometric/exponential fields, rounded coordinate
displacements, actual refinement, large additive offsets, output-shape errors
and a nonsmooth mixed-partial counterexample. The original critical_points_nd
private Hessian definition is evaluated directly at the same finest step in an
isolated environment. Its optimizer/classifier is not called. Three independent
entries match, extending the shared numerical comparisons from 18 to 21.
Human visual review, exact R 4.1/other OS and prior mathematical limits remain
open. The next block concerns justified multivariable critical-point analysis,
with gradient, regularity and Hessian uncertainty considered together.

Final block C verification (2026-11-03): 1209 installed-archive expectations passed; R CMD build and full R CMD check including manual returned Status OK (0 errors/warnings/notes). Shared export refreshed with 37 widgets and 21 legacy comparisons. Human visual review remains pending.

## Block D: stationary search and classification (2026-11-03)

## Phase III stationary-candidate block (2026-11-03)

vc_stationary_points, vc_classify_stationary and vc_plot_stationary add three
public functions, total 49. Scalar fields accept one vector, explicit starts
are rows, bounds limit search rather than the field domain. Unbounded searches
use Nelder-Mead; bounded searches use L-BFGS-B on squared gradient norm. Complete
objective evaluations are stored; the display thins only playback geometry.
No RNG mutation, automatic random starts or unbounded-grid explosion occurs.
C2 regularity is caller-declared and labels are conditional; semidefinite
Hessians stay inconclusive. A separate small-both-sides stationarity criterion
retains the original conservative gradient flags. Full diagnostics survive.

This recovers the stationary search/merging/second derivative core of original
critical_points_2d and critical_points_nd, without copying unconditional flat
labels or combining calculation with graphics. New 2D contours and evaluation
playback are not full parity with the original 3D critical-point surface view;
that visual representation remains a future enhancement. Old automatic/random
start generation is not reproduced; explicit matrices can supply any desired
scientifically selected starts. The private Hessian comparison remains isolated
and does not run the original optimizer. New tests use analytical references.
The common menu has 40 widgets, 24 old/new numerical comparisons and the 47 map.
partial_derivatives_surface now has explicit original fx/fy/f0 comparisons,
in addition to recovered sections/tangent representations in local models.

Example from next.Rproj:

```r
f <- function(v)v[1]^2+2*v[2]^2
r <- f |> vc_stationary_points(rbind(c(.1,.2),c(-.2,.1)),assume_c2=TRUE)
r$table
r |> vc_plot_stationary(f=f)
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-stationary_saddle"]])
```

No Lagrange, system Newton, multiple integration or Phase IV implementation
is included. A separate future block should address the next curricular topic.

Final block D verification (2026-11-03): source and installed-archive regression 1296 passed, 0 failures/warnings/skips; R CMD build succeeded and R CMD check including PDF manual returned Status OK (0 errors/warnings/notes). Manual 62 pages, all 49 export names found. All 26 prior R files unchanged. Human interactive QA remains pending.

## Block E: Newton systems (2026-11-03)

## Phase III Newton-system block (2026-11-03)

vc_newton_system and vc_plot_newton_system add two public interfaces, total 51.
Square n-dimensional fields use a vector input and output; optional coordinate
and component names remain fixed. Numerical matrices reuse vc_jacobian with its
complete, unchanged diagnostics; supplied matrices must be finite and square.
Condition checks precede the solve. All accepted and rejected trials are stored
separately, including damping and explicit failure/termination diagnostics.
A small step alone is never convergence. Optional step halvings decrease the
infinity residual; undamped recurrence remains available for legacy comparison.
The 2D plot recovers two zero contours and true accepted-iterate playback,
including terminal frames, with optional static rejected-trial overlay.
Higher-dimensional visualization and arbitrary-step global convergence are not
claimed. The common export has 44 widgets and 28 original/new comparisons.

Original newton_raphson2d recurrence is directly compared at the first update
and terminal point with the same analytic Jacobian and undamped control. Its
stored contour grid has an orientation defect on asymmetric systems; the new
view corrects it. The shared findings CSV and comparison page report it without
claiming graphical parity. Original math/graphics source remains unchanged.


From next.Rproj:

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-newton_system"]])
print(project_review$plots[["phase3-newton_system_damped"]])
print(project_review$plots[["phase3-newton_system_singular"]])
```

To use the API after loading the package (or sourcing its R files):

```r
f <- function(v)c(v[1]^2+2*v[2]^2-1,v[1]-2*v[2])
r <- f |> vc_newton_system(c(.8,.2))
r$iterations
r$jacobian_diagnostics
r$trials
r |> vc_plot_newton_system(f=f)
```

Analytical cases: asymmetric ellipse/line root (2,1)/sqrt(6); identity initial
root; 3D linear system; damped sqrt(2); logarithmic-domain recovery; singular,
ill-conditioned, cusp, stagnation, cycle and output-shape failures. No Lagrange
or multiple integration is implemented by this block. Those are the next
curricular topics, with careful constraint qualification and region semantics.

Final block E verification (2026-11-03): source and installed-archive regression 1397 passed (101 new), 0 failures/warnings/skips; R CMD build succeeded and R CMD check including manual returned Status OK, 0 errors/warnings/notes. Manual 66 pages, all 51 export names found. All 28 previous R files unchanged. Common export: 44 widgets / 28 comparisons / 47 map / 2 explicit findings. Human interactive QA remains pending.

## Block F: equality constraints and Lagrange (2026-11-03)

## Phase III Lagrange block (2026-11-03)

vc_lagrange and vc_plot_lagrange add two public interfaces, total 53. The
objective takes one vector; equality constraints are one vector function or a
nonempty list of scalar functions. Explicit supplied-point assessment separates
feasibility, stationarity, Jacobian rank and conditional tangent-space curvature.
Direct SVD supplies minimum-norm multiplier diagnostics and tangent basis; no
normal-equation condition squaring. Raw gradient/Jacobian/Hessian diagnostics
are unchanged. Both small coordinate-side Lagrange residuals guard ordinary
cusp cancellation. C2 regularity remains a caller assumption for all functions.
Projected Hessian definiteness classifies only under the stated hypotheses and
numeric gates. Singular, zero-dimensional and semidefinite tests are inconclusive.
The original bordered matrix is retained, not its universal leading-minor rule.

Original lagrange_check multiplier and H_L calculations are directly compared.
Two concrete original label defects are recorded: missed regular maximum of
negative squared norm on x+y=1, and minimum label at an infeasible origin.
The new 2D objective/constraint contours and gradient/weighted-gradient arrows
are a separate visualization; the old function had no independent plot API.
The common menu has 47 widgets, 34 numeric comparisons and four audit findings.
No constrained candidate search, inequality optimizer or global result claimed.
The old no-constraint case is covered by vc_classify_stationary, rather than
adding redundant unconstrained behavior to vc_lagrange. Original source intact.


From next.Rproj, after loading the package or sourcing its R files:

```r
f <- function(v)sum(v^2)
g <- function(v)sum(v)-1
r <- f |> vc_lagrange(g,c(.5,.5),assume_c2=TRUE,hessian_h=.01)
r$lambda
r$reduced_hessian
r |> vc_plot_lagrange(f=f,g=g,show_weighted=TRUE)
```

The common review needs no package installation and keeps original comparisons:

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-lagrange_minimum"]])
print(project_review$plots[["phase3-lagrange_circle"]])
print(project_review$plots[["phase3-lagrange_singular"]])
```

Analytical tests include squared-norm line minimum/maximum, linear objective on
circle, a constrained minimum of an unconstrained saddle, saddle with 2D tangent
space, multiple/reordered/scaled constraints, trigonometric/exponential fields,
cusps, degenerate curvature, infeasibility, failed first-order conditions,
rank deficiency, zero tangent dimension and stencil/precision failures.
No multiple integration or Phase IV work is claimed by this block.

Final block F verification (2026-11-03): source and installed-archive regression 1488 passed (91 new), no failures/warnings/skips; R CMD build succeeded and R CMD check including manual returned Status OK, 0 errors/warnings/notes. Manual 69 pages with all 53 public export names found. All 30 prior R files unchanged. Shared review 47 widgets / 34 comparisons / 47-map / 4 findings. Human interactive review remains pending.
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

From next.Rproj:
```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
print(project_review$plots[["phase3-double_type1"]])
print(project_review$plots[["phase3-double_type2"]])
print(project_review$plots[["phase3-double_curved"]])
```

Human visual/academic review, exact R 4.1/other OS and higher scalar Taylor
orders remain pending. All original functions and earlier engines preserved.


Final block G verification (2026-11-04): 1545 source/installed expectations passed (57 new), 0 failures/warnings/skips; R CMD build and built-archive check including manual returned Status OK, 0 errors/warnings/notes. Manual 71 pages, all 55 export names found. All 32 earlier R files unchanged. Shared export 50 widgets / 36 comparisons / 47 map / 4 findings. Forty-five smoke checks on R 4.4.2/4.5.0/4.6.1; human visual review and exact R 4.1/other OS remain pending.

Block H final verification: 1589 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 72 pages, 57 exports. Shared review 53 widgets / 36 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block I final verification: 1640 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 74 pages, 59 exports. Shared review 56 widgets / 38 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block J final verification: 1678 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 77 pages, 61 exports. Shared review 59 widgets / 40 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block K final verification: 1718 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 80 pages, 63 exports. Shared review 62 widgets / 40 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block L final verification: 1761 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 82 pages, 65 exports. Shared review 65 widgets / 42 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block M final verification: 1835 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 86 pages, 69 exports. Shared review 68 widgets / 48 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block N final verification: 1872 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 87 pages, 71 exports. Shared review 71 widgets / 52 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block O final verification: 1938 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 89 pages, 73 exports. Shared review 74 widgets / 56 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block P final verification: 1995 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 91 pages, 75 exports. Shared review 77 widgets / 60 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block Q final verification: 2040 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 93 pages, 77 exports. Shared review 80 widgets / 64 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.

Block R final verification: 2060 source/installed expectations, 0 failures/warnings/skips; built-archive R CMD check including manual Status OK, 0 errors/warnings/notes. Manual 95 pages, 78 exports. Shared review 83 widgets / 66 comparisons / 47 map / 5 findings. Human visual review and exact R 4.1/other OS remain pending.
