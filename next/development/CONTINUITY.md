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

## Historical continuity snapshots

# One vectorialcalculus project: 1.0.5 to 2.0

Current matrix extension: the menu now includes 37 widgets and 21 comparisons.
The direct Hessian formula from original critical_points_nd/critical_points_2d
is recovered as a separate diagnostic engine, while its search/classification
remain deferred. The original private definition is evaluated without running
the optimizer. Jacobians extend the same coordinate-restriction engine to
vector-valued outputs; a scalar gradient is the one-row case. See PHASE-III.md.

Current local-model extension: the common menu now has 33 widgets, 18 numeric
comparisons and an explicit findings table. It recovers total_differential_nd,
tangent_plane3d and the coordinate tangents from plot_surface_with_tangents.
A confirmed original surface-grid transpose is documented and corrected only
in the reconstruction. See the current block in PHASE-III.md and ISSUES.md;
earlier counts below remain historical milestones.

Current extension (2026-11-02): the first Phase III block adds coordinate and
directional differential calculus to this same entry point. The menu now has
29 widgets, ten original/new comparisons and a gradient animation comparison
page. See PHASE-III.md. The 25-widget/seven-comparison descriptions below
record the preceding continuity milestone, not removal of the new examples.

The 47 original functions are mathematical/computational heritage. next/ is
the progressive reconstruction of the same package, not an unrelated project.
Both sources retain the original authors and coexist on rebuild-v2. The root
and master remain unchanged. No alias layer silently substitutes incompatible
old arguments or imports the old graphical/numerical coupling into the new API.

## Concrete bridges

| Original capability | Recovered route | Evidence |
| --- | --- | --- |
| secant_tangent shrinking steps | vc_secant_convergence, vc_plot_secant_convergence, vc_secant, vc_tangent | Same forward quotients; actual endpoint/chord geometry tested at every frame |
| riemann_rectangles2d | vc_partition, vc_riemann_convergence, vc_plot_riemann | Original/new rectangle animations share the x^2 example |
| riemann_sum_1d_plot | vc_riemann left/right/midpoint and independent tables | Three numerical comparisons on monotone x^2; endpoint labels are not general Darboux bounds |
| solid_of_revolution_y | vc_revolution, vc_surface_area, vc_plot_revolution | Shifted-axis cone volume, lateral and capped area match original computations |
| Spatial/vector heritage | 47-row CAPABILITIES map | All original exports preserved; unrecovered III/IV capabilities remain explicitly deferred |

Seven numerical comparisons execute original files read-only in an isolated
environment. Original automatic print calls are suppressed in that comparison
environment only; mathematical algorithms/arguments are not changed. Forward
slopes, three rectangle rules and three solid measures match. Legacy plots
and recovered plots appear in the same menu, alongside the phase examples.
The old solid's numeric path is compared with plot=FALSE; the reconstructed
3D mesh is used for its graphical recovery. No shim supplies undeclared old
operators or silently repairs original code.

Central chords use two actual endpoints. The old central slope was drawn
through (x0,f(x0)), which need not be that chord: for x^2 at 1 it misses the
chord's height 1+h^2 at the center. The reconstruction preserves the quotient
procedure and corrects its graphical interpretation. Abs at zero retains failed
tangent diagnostics despite its zero symmetric slope.

## Single review entry point

Open next.Rproj, then:

```r
source("inst/examples/project-review.R")
browseURL(project_review$index)
project_review$comparisons
project_review$map
print(project_review$plots$recovered_secant_forward)
print(project_review$plots$recovered_secant_central)
```

With original source present, the menu exports 25 widgets sharing one asset
directory: eight Phase I, eleven Phase II, two recovered secant procedures,
three original secant/Riemann examples and a recovered shifted-axis solid.
The CSV map covers all 47 original exports. No older assets are deleted.
Side-by-side pages compare the original and recovered secants/Riemann widgets.
An eight-result lesson follows f(x)=x^2 through slopes, differential/finite
change, Taylor, integral, accumulation and revolution volume. This supplies a
single curricular thread, rather than separate lists of disconnected features.
Without original source, comparisons are explicitly marked unexecuted.
The scripts target the source project and do not overwrite installed 1.0.5.

## Pending items addressed and retained

- Decreasing-step secant computation/animation is recovered. Frame geometry
  tests are evidence of software recovery, not human rendered visual approval.
- Three Windows R versions run the dependency-free compatibility smoke script:
  R 4.4.2, 4.5.0, 4.6.1. These are eleven analytical checks/source parsing each,
  not full testthat/Plotly certification on the older versions.
- Exact R 4.1 and non-Windows verification remain pending: those execution
  environments are unavailable locally. No remote CI was triggered/published.
- The reference manual is generated with R CMD Rd2pdf and TinyTeX, then all
  pages rendered for layout review. See STATUS.md for actual results/limitations.
- Human interactive visual inspection remains open for old/new examples.
- Higher Taylor orders remain a possible future mathematical extension, not
  silently implemented by repeated numerical differentiation. Existing orders
  1/2 are unchanged; a stable high-order design requires a separate decision.

No Phase III/IV implementation, merge, push, CRAN publication or original
function refactor occurs in this continuity work.

2026-11-03 block D: common menu now 40 widgets / 24 comparisons / 47-map. Three new stationary examples and original partial fx/fy/f0 comparisons keep the prior work connected. Conditional classifications, objective-history labels and the old surface-grid audit finding remain explicit.

2026-11-03 block E: common review targets 44 widgets, 28 comparisons and two original grid findings. Newton system recurrence is compared directly; original wrong contour orientation is explicitly corrected in the new view. The prior sections, examples and 47-map remain connected.

2026-11-03 block F: common review now 47 widgets / 34 numeric comparisons / 47-map / 4 findings. Lagrange multipliers and matrices are compared directly with original; missed maximum and infeasible minimum findings stay explicit. Original math and prior examples remain intact.
