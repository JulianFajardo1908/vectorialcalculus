## Phase IV J: Gauss divergence theorem

vc_gauss compares outward flux on the six faces of a Cartesian box
with integrated divergence. It stores each signed face flux and normal.
vc_plot_gauss shows the box, outward normals and both estimates.

## Phase IV I: Stokes theorem

vc_stokes assembles the oriented boundary of one rectangular parameter
patch and compares its circulation with curl flux. vc_plot_stokes shows
the stored boundary and estimates on a matching patch sample.

## Phase IV H: Green circulation

vc_green compares boundary circulation and oriented planar rotation
on a strip between two graphs. vc_plot_green displays the stored
comparison and a matching region sample. This is an additional module.

## Phase IV D: Osculating geometry

vc_osculating_circle samples circles from resolved curvature and frames,
with independent ring, disk and radius displays. vc_osculating_ribbon
samples normal segments from curve points toward centers of curvature,
with independent surface and center displays. Missing geometry is explicit.

## Phase IV C: Curvature and torsion

vc_curvature_torsion reuses the frame derivatives and accepts a supplied
third derivative or computes it with direct stencils. The result records
curvature and signed torsion with separate numerical statuses.
vc_plot_curvature_torsion displays those stored values with the frame.

## Phase IV B: Frenet directions (2026-11-06)

vc_frenet_frame stores the point, derivatives and right-handed unit tangent,
principal normal and binormal at one parameter. Supply velocity and acceleration
independently or use the Jacobian and direct second-difference engines.
vc_plot_frenet_frame displays selected available directions on stored curve
samples. The core directional operations of tangent3d, normal3d, binormal3d
and frenet_frame3d are recovered. Use lapply for several parameter values.
Curvature, torsion and osculating geometry are subsequent blocks.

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
# Capability inventory: Phases I-III and original 1.0.5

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

## Phase III derivative-matrix block (2026-11-02)

vc_jacobian, vc_hessian and vc_plot_matrix add three public functions, total 46.
Rectangular Jacobians explicitly map output rows to input columns and reuse
vc_derivative with cached full-vector stencil evaluations. Hessian diagonal
entries reuse the direct second-difference engine; mixed entries recover the
four-corner formula embedded in original critical_points_nd/critical_points_2d,
using actual widths, three refinements and conservative roundoff indicators.
Symmetry is constructed, not a proof of equal ordered mixed partials or C2.
The new matrix view serves both types without redundant plot APIs, with common
color limits, step selection, updated cell labels, detailed hover and failed
entry markers. No critical-point search/classification or Phase IV work starts.
The shared menu now has 37 widgets and 21 original/new numerical comparisons;
three Hessian entries are compared with the unaltered original private helper
definition evaluated in an isolated environment, not by running its optimizer.

## Phase III local-model block (2026-11-02)

vc_linearization and vc_plot_linearization add the candidate total differential,
affine evaluator, scale-dependent remainder data, normal and implicit graph
coefficients, and an interactive plane/coordinate-section/tangent/normal view.
The gradient engine is reused unchanged. Package total is 43 exports.
No redundant tangent-plane calculation alias is introduced: a scalar affine
model in two domain dimensions already supplies that candidate plane.
Real finite changes are compared with model increments at representable
endpoints. Normalized remainders are observations, never a differentiability
certificate. Geometry coefficient overflow/normalization failure does not
destroy an otherwise usable centered model. The common menu now has 33 widgets,
18 original/rebuilt numerical comparisons and an explicit legacy mesh finding.

## Phase III first block (2026-11-02)

Five exports added: vc_partial, vc_gradient, vc_directional, vc_plot_gradient,
vc_plot_directional; package total 41. Coordinate restrictions reuse the
accepted vc_derivative engine, gradients collect its complete diagnostics,
and directional restrictions are evaluated directly instead of assumed from
a dot product. Named/vector-valued coordinates and explicit one-sided methods
are supported; the scalar field still returns one finite real number.
Scaled unit-direction normalization avoids the old squared-norm overflow.
Every active directional coordinate must move representably; collapsed steps
are errors rather than false zero derivatives. No partial/directional finite
evidence is promoted to total differentiability.
Recovered representations: 2D contour/gradient vectors with stored directional
playback; 3D domain-gradient vector; 2D scalar surface with actual restriction
curve and numerical directional tangent. Coordinate/frame geometry is tested.
The common project menu adds the new/original gradient animations side by side
and compares two gradient components plus one direct directional derivative
against 1.0.5. Phase III remains in progress; no Hessian/optimization/multiple
integral/vector-calculus capability is claimed implemented in this block.

## Current continuity update (2026-11-01)

The package now exports 36 functions: the accepted 18-function Phase I core,
16 Phase II functions and two recovered secant-sequence interfaces.
vc_secant_convergence reuses the accepted engines; vc_plot_secant_convergence
recovers decreasing-step playback, including backward differences and actual
central chords. The old animation gap described in historical sections below
is closed at the implementation/geometry-test level, not at human visual QA.
The single project-review.R entry point exports original/new examples, seven
numeric comparisons, an eight-result connected x^2 lesson and a 47-export map.
See CONTINUITY.md. Original source is read-only; no aliases change old APIs.
The 44-page reference PDF is generated and its layout/text checked separately
from the interactive widgets. Exact R 4.1/other OS/higher Taylor remain pending.

## Phase I implementation (18 public functions)

Calculations: vc_limit, vc_derivative, vc_secant, vc_tangent, vc_differential,
vc_taylor (orders 1/2), vc_critical_points, vc_classify_critical, vc_concavity,
vc_newton.

Graphics: vc_plot_limit, vc_plot_secant, vc_plot_tangent,
vc_plot_differential, vc_plot_taylor, vc_plot_critical_points,
vc_plot_concavity, vc_plot_newton. Calculation and visualization remain separate.

The five previously approved R implementation files remain unchanged. New
engines reuse vc_derivative and the direct second-difference Taylor helper.
New capabilities include one-sided/bilateral finite limit probes, backward
finite differences, differential/finite-change comparisons, Taylor errors,
univariate candidate search/classification, concavity spans, smooth/singular
change distinctions and explicit Newton convergence/failure history.

## Recovery comparison

The two original exports directly relevant to Phase I are mapped below.
Newton's initial-residual and terminal-frame defects are not copied. Numeric
search reuses candidate residual/duplicate-management concepts from the old
multivariable tools, without presenting them as a complete univariate solver.
The inherited secant convergence animation has not been deleted: the original
implementation remains intact. Its playback is not yet reproduced in the new
secant plot. This is an explicit enhancement gap for academic evaluation, not
an undisclosed claim of full graphical parity. Current secant/tangent widgets
provide zoom, hover, labels, colors and points; Newton has animated playback.

## All 47 original exports and destination

Source remains pinned at 3a826de810bc555636afd3c1796ff711d249cab9, declaring
version 1.0.5. No original file was edited. This is a capability/destination
inventory, not a claim that all legacy algorithms have been mathematically
audited or ported. None of the Phase II-IV exports is removed or redesigned.

| Original export | Destination phase | Recovery / preservation status |
| --- | --- | --- |
| arc_length3d | IV | Core recovered via vc_curve_length. Matched legacy helix comparison. |
| binormal3d | IV | Core recovered via vc_frenet_frame and vc_plot_frenet_frame. Matched legacy binormal components. |
| critical_points_2d | III | Core recovered via stationary search/classification, 2D objective playback and vc_plot_stationary_surface conditional 3D graph; explicit starts replace hidden random starts, degenerate labels remain inconclusive; original graph compared with RNG state restored. Original unchanged. |
| critical_points_nd | III | Stationary multistart core and conditional classification recovered in n dimensions; direct Hessian comparison retained; explicit starts replace hidden randomness; original unchanged. |
| curl3d | IV | Core recovered via vc_curl. |
| curvature_torsion3d | IV | Core recovered via vc_curvature_torsion and vc_plot_curvature_torsion. Matched cubic curvature and corrected the original torsion sign. |
| curve_sample3d | IV | Core recovered via vc_curve_sample. Matched legacy helix comparison. |
| cylindrical_surface3d | IV | Core recovered via vc_cylindrical_surface and vc_plot_surface. Matched all three geometry matrices. |
| directional_derivative3d | III | Direct unit-direction restriction in any dimension and 2D surface/curve view recovered; explicit vector-field input; original unchanged. |
| divergence_field | IV | Core recovered via vc_divergence. |
| frenet_frame3d | IV | Core recovered for frame directions via vc_frenet_frame and vc_plot_frenet_frame. Matched nine legacy components. Curvature is tracked separately. |
| gradient_direction2d | III | Contour, gradient and rotating stored-direction playback recovered; no unqualified maximum-direction claim; original unchanged. |
| gradient_scalar | III | Coordinate gradients in any dimension with full scalar-engine sensitivity diagnostics and 2D/3D vector views recovered; original unchanged. |
| integrate_double_polar | III | vc_polar_integrate / vc_plot_polar_integral; original coefficient defect audited and source preserved. |
| integrate_double_xy | III | vc_double_integrate / vc_plot_double_integral: type I/II fixed nested quadrature and stored domain sections; original unchanged. |
| integrate_triple_general | III | vc_triple_integrate / vc_plot_triple_integral; all six Cartesian orders, fibers and base projection; original unchanged. |
| lagrange_check | III | Equality candidate assessment, SVD multipliers and bordered/Lagrangian matrices recovered; feasibility/rank/side/C2 gates and reduced tangent-Hessian classification replace flawed universal minor labels; independent 2D geometry added; original unchanged. |
| line_integral2d | IV | Core recovered via vc_line_integral and its stored-data display. |
| line_integral3d_work | IV | Core recovered via vc_line_integral. Full interval retained. |
| line_integral_vector2d | IV | Core recovered via vc_line_integral. Matched planar circulation. |
| newton_raphson2d | III | Square-system recurrence, optional analytic Jacobian, iterate tables and 2D zero-contour playback recovered; dimension generalized, damping/conditioning/failure diagnostics added, original contour orientation corrected only in new view; original unchanged. |
| newton_raphson_anim | I | Recurrence, optional df, history and tangent-step animation recovered; failure diagnostics corrected. |
| normal3d | IV | Core recovered via vc_frenet_frame and vc_plot_frenet_frame. Matched legacy principal normal components. |
| osculating_circle3d | IV | Core recovered via vc_osculating_circle and vc_plot_osculating_circle. Matched legacy parabola center and radius. |
| osculating_ribbon3d | IV | Core recovered via vc_osculating_ribbon and vc_plot_osculating_ribbon. Matched legacy parabola grid and preserved curve points at gaps. |
| partial_derivatives_surface | III | Coordinate partials, surface sections and tangents recovered; original fx/fy/f0 now directly compared; original unchanged. |
| plot_curve3d | IV | Core recovered via vc_plot_curve. Matched legacy helix comparison. |
| plot_surface_with_tangents | III | Surface and coordinate tangent models recovered with actual sections and explicit corrected y-row/x-column mesh orientation; original unchanged. |
| region_xyz0 | III | Core recovered via vc_region / vc_plot_region: standalone sections, custom strip grids, 2D sampled fill and arbitrary-height 3D plate; four direct legacy data comparisons, tested mesh orientation. Original unchanged; style parity not certified. |
| related_rates_grad | III | Core recovered via vc_related_rates / vc_plot_related_rates; conditional chain rule, feasibility/derivative/denominator gates, supplied rates assessment and two original comparisons. Original unchanged. |
| riemann_prisms3d | III | Core recovered via product partitions, vc_riemann2d / vc_riemann2d_convergence / vc_plot_riemann2d; finite sample statistics, signed prisms, explicit indicator domains; original numeric rectangle comparisons. Exact legacy clipping/overlay not claimed. Original unchanged. |
| riemann_rectangles2d | II | Signed rectangles, sample rules and controls recovered; original unchanged. |
| riemann_sum_1d_plot | II | Riemann tables/refinement/interactive geometry recovered without false Darboux labels; original unchanged. |
| riemann_sum_2d_plot | III | Core recovered via product partitions, vc_riemann2d / vc_riemann2d_convergence / vc_plot_riemann2d; finite sample statistics, signed prisms, explicit indicator domains; original numeric rectangle comparisons. Exact legacy clipping/overlay not claimed. Original unchanged. |
| secant_tangent | I | Derivative/secant/tangent and decreasing-step playback recovered with vc_secant_convergence/vc_plot_secant_convergence; central chord geometry corrected; original unchanged. |
| solid_cylindrical3d | III | Core recovered via cylindrical integral/fiber APIs and vc_solid_cylindrical / vc_plot_solid_cylindrical: mapped parameter walls/caps/cuts, face selection and wireframes, full original face arrays compared. Seam/axis limitations explicit; no normal or exhaustive style parity claims. Original unchanged. |
| solid_of_revolution_y | II | Graph-to-axis volume, lateral area, optional end disks and interactive 3D axis/profiles recovered in separate calculation/graphics; original unchanged. |
| solid_spherical3d | III | Core recovered via spherical integration/fibers and vc_solid_spherical / vc_plot_solid_spherical: radial shells, angular cuts, face/wire selection, original shell matrices and earlier volume comparisons. Pole/origin/seam limits explicit; no certified orientation/manifold or exhaustive style parity. Original unchanged. |
| solid_xyz3d | III | Core recovered via vc_solid_cartesian / vc_plot_solid_cartesian: six stored faces, wireframe/selection, shared seams; existing triple-engine volumes, four direct legacy comparisons and upper-face array equality. No inactive internal-slice or full style parity claims. Original unchanged. |
| streamline_and_field3d | IV | Core recovered via vc_streamline and vc_plot_vector_field. |
| surface_integral_z | IV | Core recovered via vc_surface_graph_integral. Matched signed density and oriented flux. |
| surface_parametric_area | IV | Core recovered via vc_surface_integral, vc_surface_sample and vc_plot_surface. Matched affine patch area. |
| tangent3d | IV | Core recovered via vc_frenet_frame and vc_plot_frenet_frame. Matched legacy tangent components. |
| tangent_plane3d | III | Candidate graph plane, normals, implicit coefficients and coordinate sections recovered via scalar affine model plus independent plot; original unchanged. |
| total_differential_nd | III | Callable linear functional and affine model recovered via vc_gradient, with finite-change/remainder and precision diagnostics; original unchanged. |
| vector_field3d | IV | Core recovered via vc_vector_field_sample and vc_plot_vector_field. |
| xy_region | III | Core recovered via vc_region / vc_plot_region: standalone sections, custom strip grids, 2D sampled fill and arbitrary-height 3D plate; four direct legacy data comparisons, tested mesh orientation. Original unchanged; style parity not certified. |


## Phase II family A
Recovered signed rectangle geometry, curve overlay, hover values, refinement
frames, color/opacity/edge/label controls from riemann_rectangles2d and
riemann_sum_1d_plot. Added validated nonuniform partitions and independent
calculation tables. The legacy endpoint-derived lower/upper terminology is
not copied: no numerical endpoint rule is asserted to be a Darboux bound.
The original 47 exports remain unchanged. See the family D recovery below.

## Phase II family B (2026-11-01)
vc_integrate supplies signed finite-bound trapezoid, Simpson and adaptive
quadrature; vc_integral_compare returns complete results plus a method table;
vc_plot_integral separates numerical work from interactive illustrations.
All three accept native pipes in their first argument. Fixed quadrature reuses
vc_partition; Simpson weights 1,4,2,...,4,1 recover the correct composite rule
used in original line_integral2d/line_integral_vector2d. Their line-integral
capabilities remain preserved for Phase IV; none was migrated out of scope.
The established stats::integrate engine also used by arc_length3d and
solid_of_revolution_y is reused, with error estimates and failure messages now
retained. Odd Simpson counts are rejected instead of silently changed.
No new mandatory dependencies. Fixed-node tables include signed weights and
contributions; numerical error estimates are distinct from supplied reference
errors. Finite grids can miss narrow features even when diagnostics are zero.
integral-review.R now generates a Riemann animation and three quadrature
widgets, checks analytic/geometry data and optionally exports an HTML menu.
No human rendered visual validation is claimed.

## Phase II family C (2026-11-01)
vc_accumulation computes signed accumulation with full per-limit quadrature
results and a summary table. Arbitrary ordered/repeated upper limits and
orientation reversal are supported. vc_fundamental differentiates numerical
accumulation using the accepted finite-difference engine, with cached stencil
integrals and explicit propagation of estimated quadrature uncertainty.
Continuity, integrability and differentiability are hypotheses, not conclusions.
vc_plot_accumulation uses stored results in two panels, with signed-height fills,
optional derivative comparison, a limit slider/playback, zero-to-A segments,
colors, opacity, curve styles, labels, frame timing and display bounds.
Mathematics uses base/recommended R only; Plotly remains optional.
This extends the signed-region teaching representation recovered from legacy
Riemann plots. It does not claim a separate legacy accumulation API existed,
or migrate any multivariable/vector function prematurely. All 47 originals
remain intact. The common review script/menu retains A/B widgets and adds
x^2 (A=x^3/3) and identity (A=x^2/2), both with lower zero and reversed limits.
Analytical/geometry checks are automated; rendered human review is pending.

## Phase II family D (2026-11-01)
Calculation: vc_area, vc_revolution, vc_arc_length, vc_surface_area.
Graphics: vc_plot_area, vc_plot_revolution. Total Phase II: 16 public functions
(11 calculation, 5 visualization); package total: 34 (18 from Phase I).
Area integrates abs(f-g) and returns signed integral(f-g) separately. Reversed
geometric bounds are sorted. Known intersections/corners can be supplied as
interior split points. Washer volumes use radii of the rotated segment union,
including axis-straddling regions; shell volumes require one side of the axis
to avoid radial overlap. Both independent coordinates and shifted physical axes
are supported. Graph lengths and lateral surfaces reuse vc_derivative or a
supplied derivative, retaining sensitivity separately from quadrature errors.
Optional end disks recover the original total-area calculation for a single
graph-to-axis solid; they are not annular caps of an arbitrary two-graph region.
The original solid_of_revolution_y algorithms pi*r^2 and
2*pi*abs(r)*sqrt(1+df^2), optional caps and revolution coordinates are recovered
with stricter validation, diagnostics and separate plotting. 3D controls retain
axis/profile switches, angles, widths/opacities, colors and scene settings;
inner boundaries/end faces and section-ring playback are added. Arc length
reuses the speed-integral idea without claiming recovery of arc_length3d's
general spatial-curve API. All 47 original functions remain untouched.
The common integral review script/menu includes eleven widgets (five family D
examples) with analytical references and automated mesh/frame checks. No human
rendered visual inspection is claimed. Full inventory: PHASE-II-REVIEW.md.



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
