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

At Phase III closure, the Phase IV backlog comprised 20 legacy cores and
the additional Green, Stokes and divergence theorem modules. The theorem
modules sit outside the original 47-function coverage metric. Phase IV has
since begun with spatial curve sampling, plotting and arc length. See
STATUS.md for current Phase IV progress.

## Phase IV sequence

| Block | Legacy coverage | Dependencies and scope |
| --- | --- | --- |
| Parametric curves | 10 | All ten recovered in Phase IV A-D, covering sampling and plotting, spatial arc length, Frenet directions, curvature and torsion, and osculating circle and ribbon. |
| Vector fields | 4 | All four recovered in Phase IV E, covering stored field arrows, RK4 streamlines/pathlines and Jacobian-based divergence and curl. |
| Line and surface integration | 6 | All six recovered in Phase IV F-G, covering scalar line integrals, planar and spatial work, ruled surfaces, graph integrals and parametric area. Oriented flux supports the next theorem modules. |
| Integral theorems | 3 new modules | All three modules implemented in Phase IV H-J: Green circulation, Stokes circulation and curl flux, and Gauss outward flux and volume divergence. Keep orientation, assumptions and numerical discrepancies visible. |

## Historical audit snapshots

Current block Q update (2026-11-05): spherical radial shells/cuts recovered.
Phase III now 21 core / 1 partial / 0 missing operations; 77 public APIs.
The only remaining partial is the stationary 3D surface. CSV and STATUS.md
are current; older counts below are historical. ONE final human review pending;
no Phase IV authorization or theorem implementation is inferred.

Current block P update (2026-11-05): cylindrical solid patches recovered.
Phase III now 20 core / 2 partial / 0 missing operations; 75 public APIs.
Remaining partials: spherical solid surfaces and stationary 3D surface.
CSV and STATUS.md are current; older counts below are historical snapshots.
ONE consolidated human review remains pending; Phase IV is unauthorized.

Current block O update: Cartesian solid faces/wireframes are recovered.
Phase III now 19 core / 3 partial / 0 missing operations; 73 public APIs.
Remaining partials: cylinder surfaces, sphere surfaces, stationary 3D surface.
Older counts below are snapshots; CSV and STATUS.md are current. ONE final
human review remains pending.

Current block N update: standalone planar regions and plates are recovered.
Phase III now 18 core / 4 partial / 0 missing operations; 71 public APIs.
Remaining partials are the 3D stationary surface and the three solid surface/
face representations. Older counts and verification below are historical;
CSV and STATUS.md are current. ONE final human review remains pending.

Current update after block M: Phase III has 16 core recoveries / 6 partial /
0 missing core operations. Double Riemann partitions/prisms and related rates
are implemented. Six representation recoveries still prevent closure. Current
API total 69; historical audit counts below are snapshots. CSV is current.
See STATUS.md for latest verification and PHASE-III-AUDIT-initial.md for the
initial audit. ONE end-of-development human review remains pending.

Current update after block L: related rates core recovered. Phase III remains
incomplete: 14 core / 6 partial / 2 missing. Historical audit verification
counts and evidence below refer to the initial K snapshot; see STATUS.md for
the latest execution results. PHASE-III-AUDIT-initial.md preserves that snapshot.

# Phase III inventory audit (2026-11-04)

**Decision: do not declare Phase III complete.** Blocks A-K provide 29 Phase III
public interfaces (16 calculation, 13 graphics), within 65 total exports.
The original inventory has 47 exports, of which 22 are assigned to Phase III.
Their core recovery status is 14 core / 6 partial / 2 missing. These categories
refer to documented computational/representation coverage, never human approval
or an assertion that every old argument/style/algorithm is duplicated.

## Correction to the spherical delivery record

The previous claim that no spherical original existed was false.
`R/solid_spherical3d.R` exports volume calculation AND inner/outer surface
representations, using the same theta-azimuth / phi-from-positive-z convention.
Block K added general scalar-field integration and radial fibers but omitted
this heritage comparison. Current records and the 47-row map are corrected;
original source is untouched. Analytical tests remain valid, but do not supply
original shell-surface rendering parity.

Two read-only audit comparisons now execute the original adaptive volume path:

| Case | Analytical/original | Rebuilt | Absolute error | Tolerance met |
| --- | --- | --- | --- | --- |
| Sphere radius 2 | 33.5103216382911 | 33.5103227195017 | 1.08121e-6 | FALSE |
| Shell radii 1,2 | 29.3215314335047 | 29.3215323795640 | 9.46059e-7 | FALSE |

This uses initial resolutions theta=2, phi=32, rho=2 and default tolerances.
The differences are within explicit audit thresholds, not exact equality.
Estimated uncertainty and failing default tolerance flags are retained. These
are two separate audit comparisons, not additions to the menu's existing 40.
No additional mathematical legacy defect is asserted from this comparison.

## Reconciliation of all 22 original Phase III exports

`core` means the intended core is available, subject to listed differences.
`partial` means a numerical foundation or representation is available but a
specific heritage capability remains absent. `missing` means no dedicated
replacement delivers the original core operation. Test links identify relevant
new-engine evidence, not proof of complete legacy equivalence.

| Original | Coverage | New route | Remaining scope / deliberate difference |
| --- | --- | --- | --- |
| critical_points_2d | core | vc_stationary_points, vc_classify_stationary, vc_plot_stationary, vc_plot_stationary_surface | Conditional 3D graph recovered, stored labels/heights retained; explicit starts and degenerate inconclusive labels are deliberate; original grid comparison with RNG restoration. |
| critical_points_nd | core | vc_stationary_points, vc_classify_stationary | Explicit starts and inconclusive degenerate labels are deliberate safeguards. |
| directional_derivative3d | core | vc_directional, vc_plot_directional | Direct line derivative retained; no universal gradient-dot identity. |
| gradient_direction2d | core | vc_gradient, vc_plot_gradient | Stored-direction playback; no unqualified maximum-direction claim. |
| gradient_scalar | core | vc_gradient, vc_plot_gradient | Finite coordinate evidence does not prove total differentiability. |
| integrate_double_polar | core | vc_polar_integrate, vc_plot_polar_integral | Fixed rules; original coefficient defect corrected only in reconstruction. |
| integrate_double_xy | core | vc_double_integrate, vc_plot_double_integral | Nested quadrature is not a 2D Riemann partition/prism API. |
| integrate_triple_general | core | vc_triple_integrate, vc_plot_triple_integral | Six orders; fibers/base projection are not closed faces. |
| lagrange_check | core | vc_lagrange, vc_plot_lagrange | Supplied equality candidates; no constrained search/inequality/global optimizer. |
| newton_raphson2d | core | vc_newton_system, vc_plot_newton_system | Conditioning/damping diagnostics; no global convergence guarantee. |
| partial_derivatives_surface | core | vc_partial, vc_linearization, vc_plot_linearization | Sections/tangents recovered, original fx/fy/f0 comparisons retained. |
| plot_surface_with_tangents | core | vc_linearization, vc_plot_linearization | Original orientation finding corrected in new geometry. |
| region_xyz0 | core | vc_region, vc_plot_region | Standalone sections/custom strips, 2D filled region and arbitrary-z 3D plate recovered; sampled geometry and style limits remain explicit. |
| related_rates_grad | core | vc_related_rates, vc_plot_related_rates | Conditional chain rule with feasibility, raw gradient, denominator and residual gates; original ladder/time comparisons. |
| riemann_prisms3d | core | vc_partition2d, vc_riemann2d, vc_riemann2d_convergence, vc_plot_riemann2d | Signed sample statistics and stored prisms recovered; indicator boundary cells are approximations, not exact clipping. |
| riemann_sum_2d_plot | core | vc_partition2d, vc_riemann2d, vc_riemann2d_convergence, vc_plot_riemann2d | Signed sample statistics and stored prisms recovered; indicator boundary cells are approximations, not exact clipping. |
| solid_cylindrical3d | core | vc_solid_cylindrical, vc_plot_solid_cylindrical, vc_cylindrical_integrate | Parameter patches mapped to Cartesian walls/caps/cuts, face/wire selection, original six-face arrays compared. Seams/axis degeneracies not certified exterior boundary. |
| solid_spherical3d | core | vc_solid_spherical, vc_plot_solid_spherical, vc_spherical_integrate | Radial shells/angular cuts, face/wire selection and original shell-array geometry comparisons recovered. Seam/pole/origin limitations explicit; no certified orientation or exhaustive style parity. |
| solid_xyz3d | core | vc_solid_cartesian, vc_plot_solid_cartesian, vc_triple_integrate | Six sampled faces, wireframes/selection, direct original volume and upper-face geometry bridges. Shared samples do not certify topology. |
| tangent_plane3d | core | vc_linearization, vc_plot_linearization | Candidate plane, normals and sections; differentiability is conditional. |
| total_differential_nd | core | vc_linearization | Callable differential and affine model; finite probes cannot certify differentiability. |
| xy_region | core | vc_region, vc_plot_region | Standalone sections/custom strips, 2D filled region and arbitrary-z 3D plate recovered; sampled geometry and style limits remain explicit. |

## Resolution of the original recovery backlog

Blocks L–M recovered related rates, double Riemann sums and prisms. Blocks N–Q
recovered region grids, planar patches and Cartesian, cylindrical and spherical
solid representations. Block R recovered the stationary-candidate 3D surface.
The current CSV records all 22 routes and their remaining differences.

## Deliberate differences and optional extensions

Explicit deterministic starts, inconclusive degenerate classifications,
feasibility/rank/C2 gates, direct directional derivatives, rejected reversed
inner bounds, and corrected original orientation/coefficient/label defects
are intentional, not missing parity to restore. Keep the five existing legacy
findings and raw diagnostics. A C2 option records a hypothesis, not a proof.

Automatic random starts, global/inequality optimization, singularity discovery,
rigorous interval error bounds, arbitrary disconnected-region topology and
higher-order degenerate tests were not implemented by blocks A-K. Adaptive
nested quadrature remains an optional extension pending separate design;
original Cartesian/cylindrical/spherical volume calculations include adaptive
paths, but current fixed rules do not claim method parity. The public curriculum
record has no independent exhaustive syllabus; this audit is bounded to the
approved A-K work and all 22 original Phase III exports, not every possible
multivariable-calculus topic.

## Acceptance and compatibility still open

All accumulated visual/academic items belong to ONE end-of-development human
session through the common menu. No human review occurred in this audit.
Exact R 4.1 and other OS checks remain unexecuted; smoke checks on R 4.4.2,
4.5.0 and 4.6.1 do not replace full contributed-library checks on older R.
Higher scalar Taylor orders are a prior Phase I optional pending item, not a
new Phase III blocker. Phase IV remains unauthorized.

## Evidence and limits of this audit

- Statically reconciled the 47 legacy exports, 63 current exports, 22 Phase III
  matrix rows, all referenced replacement symbols and test files.
- All 38 current R implementation files are byte-identical to the last checked
  block K archive. No runtime API/algorithm or original source was changed.
- Last numerical baseline, not rerun as part of this prose/inventory audit:
  1,718 source/installed expectations, zero failures/warnings/skips; built-archive
  R CMD check Status OK including manual; 65 base/recommended smoke checks per
  local R version. See `multivariable-K-check.log` and `multivariable-K-tests.csv`.
- Newly executed audit: two original spherical comparisons against analytical
  references; machine-readable coverage/path/preservation checks; shared menu
  export and its 62-widget/40-comparison/47-map/5-finding assertions.
- Source/report review does not certify integrability, smoothness, visual
  correctness, test sufficiency for every input, or complete legacy parity.
- No merge, push or publication. Branch remains rebuild-v2; master preserved.

Evidence files: `PHASE-III-AUDIT.csv`, `phase-III-spherical-comparison.csv`,
`phase-III-audit-validation.json` and `phase-III-audit-export.log`.
