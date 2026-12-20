# Phase III inventory audit (2026-11-04)

**Decision: do not declare Phase III complete.** Blocks A-K provide 27 Phase III
public interfaces (15 calculation, 12 graphics), within 63 total exports.
The original inventory has 47 exports, of which 22 are assigned to Phase III.
Their core recovery status is 13 core / 6 partial / 3 missing. These categories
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
| critical_points_2d | partial | vc_stationary_points, vc_classify_stationary, vc_plot_stationary | 3D critical surface absent; explicit starts deliberately replace hidden random starts. |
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
| region_xyz0 | partial | vc_plot_double_integral | 2D sampled domain available; standalone region grid and arbitrary-z thin patch absent. |
| related_rates_grad | missing | None | Gradient engine exists; missing-rate solve, feasibility/denominator diagnostics and dedicated examples absent. |
| riemann_prisms3d | missing | None | No 2D partition/prism/refinement engine; finite sample extrema must not be called certified Darboux bounds. |
| riemann_sum_2d_plot | missing | None | No double Riemann left/right/midpoint/corner sampled-extrema tables or tiles. |
| solid_cylindrical3d | partial | vc_cylindrical_integrate, vc_plot_cylindrical_integral | Volume and vertical fibers/base available; faces/wireframe/closed boundary absent. |
| solid_spherical3d | partial | vc_spherical_integrate, vc_plot_spherical_integral | Original DOES exist: volume supported; inner/outer shell surface views absent. Two audit comparisons added separately. |
| solid_xyz3d | partial | vc_triple_integrate, vc_plot_triple_integral | Volume via unit integrand; six faces/wireframe absent, no direct legacy solid_xyz3d comparison yet. Original internal slices are reserved/ignored. |
| tangent_plane3d | core | vc_linearization, vc_plot_linearization | Candidate plane, normals and sections; differentiability is conditional. |
| total_differential_nd | core | vc_linearization | Callable differential and affine model; finite probes cannot certify differentiability. |
| xy_region | partial | vc_plot_double_integral | Planar sampled view available; independent strip/grid API and thin 3D plate absent. |

## Work before Phase III functional closure, in recommended order

1. **Related rates / implicit chain rule.** Recover missing-rate calculation
   with `vc_gradient`, explicit differentiability hypotheses, constraint
   feasibility evidence, denominator sensitivity and inconsistent/underdetermined
   cases. A gradient alone is not the recovered related-rates operation.
2. **Double Riemann partitions and prism geometry.** Recover rectangular
   partitions, signed sample-rule tables/refinement, independent tiles/prisms,
   and justified treatment of nonrectangular cells. Sampled corner minima/maxima
   are not certified Darboux bounds. Existing nested Simpson/trapezoid results
   do not substitute for this pedagogical algorithm.
3. **Region and solid representations.** Recover standalone region grids/thin
   patches and Cartesian/cylindrical/spherical face or surface representations,
   including the 3D stationary-candidate surface. Reuse existing calculation
   objects; do not silently call fibers a solid boundary. Add explicit old/new
   numerical/geometry bridges for `solid_xyz3d`, `xy_region`, `region_xyz0` and
   `solid_spherical3d`. Original `solid_xyz3d` internal-slice arguments are
   reserved/ignored, so that feature is an enhancement, not lost parity.
4. Reconcile the CSV matrix and shared examples again. Then prepare ONE
   consolidated human review; do not request per-block human reviews.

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
