# vectorialcalculus reconstruction
Build a rigorous, pedagogical R package (2.0 rebuild, now at the repository
root; formerly next/ on rebuild-v2). Preserve all 47 original functions, kept
unaltered in legacy/v1.0.5/. No merge, push or publication without permission.

Curricular phases: I differential calculus of one variable; II integral
calculus; III multivariable calculus; IV vector calculus. The author authorizes
autonomous implementation/testing/correction across Phase I, including critical
points, extrema classification, concavity/inflections, Newton and interactive
plots. Do not request authorization per function. Stop only for an important
mathematical decision changing approved scope or deleting capabilities.
Phase I implementation is accepted. Phase II families A-D are authorized
autonomously, with tests/build/check after each family.
Phase II families A-D are now implemented for academic evaluation. Preserve
their diagnostics and separate calculation/graphics. Do not extend into
multivariable calculus without authorization. See development/PHASE-II-REVIEW.md.
The subsequent user request "sigue con la siguiente parte" is being followed
as authorization to start Phase III progressively, as announced to the user.
The first block recovers partials, gradients and directional derivatives with
their original representations. Phase III is in progress, not complete.
The next explicitly requested block adds vc_linearization (total-differential
candidate and affine model) and vc_plot_linearization (plane/sections/tangents/
normal and finite-change playback). Shrinking remainder probes are numerical
evidence, not a total differentiability certificate. Preserve the original
surface-grid ordering finding in ISSUES.md and the shared review exports.
The next requested block adds vc_jacobian, vc_hessian and vc_plot_matrix.
Jacobian entry restrictions reuse vc_derivative; Hessian diagonals reuse the
accepted direct second difference and mixed entries use direct rectangles at
three step levels, never repeated numerical differentiation of gradients.
Mirrored symmetry is not a C2/ordered-mixed-partial equality certificate.
The matrix block alone did not authorize critical-point search/classification.
The subsequent user request "Sigue" authorizes the announced next block:
vc_stationary_points, vc_classify_stationary and vc_plot_stationary. Search
uses explicit deterministic starts and retains optimizer evaluation histories;
these are not Newton iterations. C2 regularity is an explicit caller assumption,
not a numerical inference. Preserve inconclusive degenerate/failed cases and
both-side stationarity evidence. No constrained/boundary extrema, Lagrange,
system Newton solver or multiple integration is included in this block.
The subsequent request "sigue el desarrollo de la fase 3" authorizes continued
progress within Phase III. Block E adds vc_newton_system and its independent
vc_plot_newton_system, recovering newton_raphson2d with n-dimensional square
systems, unchanged vc_jacobian diagnostics, conditioning checks, optional step
halving and explicit accepted/rejected histories. Small steps alone never mean
convergence; no global guarantee. Preserve the new legacy zero-contour matrix
orientation finding and both old/new examples in the shared review menu.
Lagrange and multiple integration remain subsequent Phase III blocks; do not
claim their implementation as part of Newton. Phase IV remains unauthorized.
The next explicit user request authorizes block F: vc_lagrange and its separate
vc_plot_lagrange. Assess supplied equality-constrained candidates, not a hidden
search. Gate on feasibility, first-order side evidence, numerical full row rank
and caller-declared C2 regularity. Solve multipliers by direct SVD; classify via
the tangent-space reduced Lagrangian Hessian, not a universal bordered-minor
sign pattern. Retain the bordered matrix and all existing engine diagnostics.
Preserve original Lagrange missed-maximum/infeasible-minimum findings in the
common review. Singular/semidefinite/zero-tangent cases stay inconclusive.
No inequalities or global constrained optimizer; multiple integration follows.
Keep total differentiability distinct from coordinate/line evidence and do not
assume the gradient dot-product identity for arbitrary nonsmooth fields.
Keep the common old/new project review entry point. Do not start Phase IV.
Keep human visual QA, exact R 4.1/other OS checks and possible higher Taylor
orders explicitly pending. Shrinking-step secants are now recovered with
vc_secant_convergence/vc_plot_secant_convergence; human rendering review is
still pending. project-review.R connects original/new examples without aliases.

Require R >=4.1.0, native |> compatibility, English/ASCII code and documentation,
minimal dependencies, plain interfaces and separate computation/graphics.
Reuse existing numerical engines. Validate finite inputs, outputs and steps;
retain sensitivity diagnostics. Numerical evidence never proves smoothness,
completeness, extrema or Newton convergence. Distinguish nonsmooth candidates
from stationary points, and use inconclusive classifications when needed.
Document assumptions, singularities and examples with roxygen2. Use testthat
analytical/boundary/invalid-input/regression tests. Run R CMD build followed by
R CMD check on the archive. Report actual results and unexecuted checks.
Update development/STATUS.md, CAPABILITIES.md and ISSUES.md after each module.

The explicit continuation request authorizes Phase III block G: Cartesian
vc_double_integrate and separate vc_plot_double_integral. Reuse fixed
vc_integrate unchanged for type I/II regions; preserve full nested diagnostics
and heuristic error limitations. No polar/adaptive nested or Phase IV claim.

Explicit user approval authorizes block H: polar double integration and its
independent Cartesian domain view, reusing vc_double_integrate unchanged.
Preserve original Simpson recycling finding, radial nonnegativity, one-turn
span restriction, singularity limitations and all prior pending reviews.
Triple integration and Phase IV are not implemented by this block.

The user continuation authorizes block I: vc_triple_integrate and separate
vc_plot_triple_integral, six Cartesian orders and nested scalar/double engines
unchanged. Preserve full slice diagnostics, heuristic error limits, original
triple comparisons and base projection. No cylindrical/spherical transform,
adaptive nested integration or Phase IV claim in this block.

Human review preference (2026-11-04): the user requests ONE consolidated
human review at the end of development, through the common project-review
entry point. Keep every accumulated visual/academic review item pending in
that single review; do not request separate per-block human reviews. Continue
automated mathematical, regression, build/check and geometry validation.
This preference does not expand curricular authorization or certify human QA.

User continuation authorizes block J: cylindrical triple integration with
Jacobian r, unchanged triple engine, full diagnostics and independent vertical
fibers/polar base. Original solid_cylindrical3d numeric comparisons retained;
face/wireframe parity not claimed. Spherical and Phase IV are subsequent work.
Keep ONE consolidated human review at the end; no per-block human requests.

Explicit user approval authorizes block K: spherical triple integration with
rho^2*sin(phi), theta azimuth, phi from +z, rho nonnegative. Reuse unchanged
triple engine and retain all diagnostics. Independent Cartesian radial fibers,
analytic sphere/hemisphere/shell examples and common review required. No legacy
spherical parity claim. Preserve ONE final human review and Phase IV boundary.

The user requested the Phase III inventory audit. PHASE-III-AUDIT.md is the
current closure backlog: 22 original III exports, 13 core/6 partial/3 missing.
Do not declare completion from block counts or passed tests alone. Corrected
heritage: solid_spherical3d exists. Preserve one consolidated final human
review and explicit curricular authorization before Phase IV.

User continuation authorizes block L: vc_related_rates and independent 2D
vc_plot_related_rates, reusing vc_gradient unchanged. Require explicit total
-differentiability assumption, feasibility, raw derivative flags, denominator
and residual gates. Preserve unresolved/conditional diagnostics and original
related_rates_grad comparisons. Phase III coverage now 14 core/6 partial/2
missing; older counts are historical. Keep ONE final human review; no Phase IV.

User continuation authorizes block M: product partitions, double signed Riemann
rules/refinement and stored prism graphics. Reuse vc_partition unchanged;
finite sample extrema are not Darboux bounds. Explicit zero-extension indicator
regions do not claim exact clipped cells. Preserve original rectangle numeric
comparisons and ONE final human review. Coverage 16 core/6 partial/0 missing
Phase III core operations; representation backlog still prevents closure.
No Phase IV. All earlier count snapshots are historical.

User continuation authorizes block N: standalone vc_region and vc_plot_region,
scalar-partition reuse, finite ordered boundary samples and 2D/arbitrary-height
3D plate grid. Preserve original xy_region/region_xyz0 data comparisons and
between-node geometry limitations. Current III coverage 18 core/4 partial/0
missing operations; solid faces and stationary 3D surface remain. ONE final
human review; no Phase IV. Older counts are historical.

User continuation authorizes block O: vc_solid_cartesian and independent
vc_plot_solid_cartesian, base-region reuse, six sampled faces with shared
endpoints, face selection and wireframes. Geometry is separate from volume
via existing triple engine. Keep original solid_xyz3d data/volume bridges,
uncertified topology and no inactive internal slices. Current III coverage
19 core/3 partial/0 missing operations; cylinder/sphere/stationary surfaces
remain. ONE final human review; no Phase IV. Older counts are historical.

User continuation on 2026-11-05 authorizes block P: cylindrical solid patches,
using unchanged Cartesian parameter sampling/rendering; nonnegative radii and
at most one increasing theta turn. Keep angular cuts/axis degeneracies explicit;
do not infer periodicity or exterior-boundary status. Preserve six original
face-array comparisons and ONE final human review. Current III 20 core/2
partial/0 missing operations; sphere and stationary surface remain. Green,
Stokes and divergence-theorem modules remain unimplemented Phase IV scope;
no Phase IV authorization is inferred. Older counts are historical.

User continuation on 2026-11-05 authorizes block Q: spherical radial shells
and selectable angular patches, using unchanged Cartesian sampling/rendering
and accepted spherical coordinate mapping. Validate phi/rho ranges; no automatic
periodicity, pole consistency or exterior-boundary claims. Original shell arrays
must be compared. Current III 21 core/1 partial/0 missing operations; stationary
3D surface remains. ONE final human review; no Phase IV authorization. Older
counts are historical; Green/Stokes/divergence theorem modules remain future.

User conditional continuation was followed after live account state confirmed
ordinary included use available (no quota reset/purchase performed). Block R
adds vc_plot_stationary_surface only: reuse stored candidates/labels/values,
no repeated search/classification. Preserve conditional/inconclusive labels,
matched original surface grid and RNG restoration in legacy review. Current
III 22 core/0 partial/0 missing; reconcile before functional closure, with ONE
final human review pending. No Phase IV authorization or theorem implementation.


The continuation request authorizes the final Phase III reconciliation.
Functional recovery for the 22 original Phase III cores is recorded as closed.
Use PHASE-III-AUDIT.md for the reconciled scope and proposed Phase IV sequence.
Preserve the single end-of-development human review and require explicit user
authorization before beginning Phase IV implementation.

The user explicitly authorized Phase IV. Start with spatial parametric curve
sampling, stored-sample plotting and arc length. Preserve the single final
human review and keep Green, Stokes and divergence as later Phase IV modules.

Phase IV B covers the tangent, principal normal, binormal and combined
Frenet frame. Reuse the numerical Jacobian and direct second-difference
engines, and render stored frames on sampled curves. Preserve explicit
unavailable directions and the consolidated human review. Curvature,
torsion and osculating geometry are subsequent curve blocks.

Phase IV C covers scalar curvature and signed torsion on spatial curves.
Reuse Frenet resolution, use direct central third differences, and record
the original sign discrepancy in the shared review. Osculating geometry
follows. Keep one final human review and preserve compatibility pendings.

Phase IV D covers osculating circles and normal ribbons. Reuse the frame
and curvature calculation without third derivatives. Preserve curve samples
at unavailable sections. Keep one final human review and compatibility
pendings. The next Phase IV block concerns vector fields.

Phase IV E covers sampled spatial fields, Jacobian-based divergence and
curl, and fixed-step RK4 streamlines/pathlines. Keep graphics independent,
retain the single final human review and preserve compatibility pendings.

Phase IV F covers scalar line integrals and oriented planar/spatial work.
Retain distinct derivative and quadrature diagnostics and the complete
interval. Surface integration follows. Preserve the single human review.

Phase IV G covers ruled surfaces, graph integrals and parametric area.
Reuse nested fixed quadrature and Jacobians. Keep orientation explicit and
graphics independent. The theorem modules follow the original inventory.

Phase IV H compares both Green circulation integrals on one Cartesian
strip with explicit traversal. Retain the discrepancy and diagnostics.
Stokes and Gauss follow. Preserve the one consolidated human review.

Phase IV I compares both Stokes integrals on a rectangular parameter
patch. Couple normal reversal to boundary reversal and retain independent
diagnostics. Gauss follows. Preserve the one consolidated human review.

Phase IV J compares both Gauss integrals on an axis-aligned box. Preserve
signed face fluxes, outward normals and independent diagnostics. This is
the final planned mathematical module. Keep one consolidated human review
and the remaining compatibility checks open.
