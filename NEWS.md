# vectorialcalculus (development version, towards 3.0.0)

## Solids in any order of integration

* New `vc_solid_limits(order, x, y, z)` describes a solid by the limits of a
  triple integral in any of the six orders. The order is written as the
  differentials appear in the integral, innermost first (`"dz dy dx"` or
  `"zyx"`). Inner limits may depend on the outer variables, matched by
  argument name. `vc_integral()`, `vc_measure()`, `vc_contains()` and
  `plot()` accept it; the same solid written in two orders gives the same
  value and the same picture.
* `plot(solid, steps = TRUE)` and `plot(vc_integral(f, solid), steps = TRUE)`
  sweep the sections of a Cartesian solid in its order of integration,
  showing the columns of the innermost integral, the section area (or
  section integral) and the total accumulated so far, as in Fubini's theorem.

## Step-by-step animations

* Fixed: animations without a corner info box (particles, moving point on a curve) lost their moving traces, so Play did nothing. Animations over contour plots now redraw fully so the level curves stay visible.

* `steps` in `plot()` takes `TRUE` or the number of steps (`steps = 20`), and
  `speed` sets the pace (2 = twice as fast). This works for every animation,
  including the existing ones (Newton, Riemann sums, secants, accumulation,
  revolution).
* New animations: Taylor polynomials of growing order, limits (probes from
  both sides), a tangent line sliding along the curve (critical points,
  concavity, derivatives), arc length (finer and finer polygonal lines),
  work along a curve (W(t) accumulating), Frenet frame and osculating circle
  moving along the curve, a particle along any curve or streamline, and
  particles carried by a vector field in 2D and 3D.
* Vector calculus connections: the gradient field is drawn over the level
  curves it crosses at right angles; the divergence at a point shows a ring
  of particles whose area grows like e^(div t) (source) or shrinks (sink);
  the curl at a point shows a paddle wheel turning at curl/2.
* Each step shows its numbers (sum, slope, work, curvature, ...) in a box in
  the corner of the plot.

## Plot review

* Every `plot()` gets the same finish: title on the left with the caveat as
  a grey subtitle (no longer overlapping the legend), legend at the side
  with each entry once, equal axes that fill the panel, and 3D boxes that
  are not stretched into needles.
* New pictures for triple integrals in any coordinates (the solid), work
  along a curve (the field drawn on the curve) and Gauss' theorem (the box
  with its outward normals and face fluxes). Volumes of revolution show
  `V = ...` in the title.
* Point labels have a white background; the gradient arrow stays in view;
  solids are drawn with their edges; double Riemann prisms are colored by
  sign (the 2.0 plot mapped them to a random palette and warned).
* The default window for one-variable fields is [-3, 3].
* `plot(vc_riemann(...), steps = TRUE)` animates the refinement: the number
  of rectangles (or prisms) grows and the sum is shown next to the integral.
* Streamlines are drawn over their field (arrows in 2D, cones in 3D).
* Newton (one variable), limits, concavity and critical points of one
  variable have new single-panel pictures: tangents that go down to the
  axis (animated with `steps = TRUE`), the curve with the hole at the limit
  and the probes from each side, the curve colored by concavity with the
  inflection points, and labelled maxima and minima.
* Derivatives stop with a clear error where the function is not defined
  (for example `log(x)` at `-1`); missing `at` in `vc_newton()` and
  `vc_lagrange()` gives a clear error.

## Stage 7: migration and documentation

* The 47 names of version 1.0.5 (`gradient_scalar()`, `arc_length3d()`,
  `integrate_double_xy()`, ...) work again as deprecated wrappers around the
  3.0 API; each warns with its replacement (see `?vc_deprecated`). They
  return 3.0 objects and results and ignore the old styling arguments.
* New README and three vignettes that follow the courses: differential
  calculus, integral calculus, and multivariable and vector calculus.
* `vc_critical_points()` on single-expression fields of several variables
  now solves the exact gradient with Newton's method (2.0 solver) and
  classifies with the exact Hessian: faster and without rounding noise.
* The README of version 2.0 is kept in `development/README-2.0.md`.

## Stage 6: graphics

* `plot()` for scalar fields (curve, surface, contour or heat map), vector
  fields (arrows or cones), curves, surfaces, Taylor polynomials, regions
  and solids. It returns a plotly object that stays editable.
* `plot()` on results draws the operation with the version 2.0 plots
  (Newton, Riemann sums, critical points, concavity, Lagrange, related
  rates, limits, secants, accumulation, integrals in every coordinate
  system, line integrals, Gauss, solids of revolution) and the object with
  the evaluation points otherwise. `steps = TRUE` animates the operations
  that have a sequence.
* Layers `vc_add_point()`, `vc_add_vector()`, `vc_add_curve()`,
  `vc_add_surface()` and `vc_add_field()`, the look `vc_theme()`, and
  `autoplot()` methods for static ggplot2 figures.

## Stage 5: surfaces, potentials and export

* `vc_graph_surface()` (graph over any plane region, upward normal),
  `vc_revolve()` (its `vc_measure()` is the volume by washers or shells and
  `vc_surface_area()` the area of the swept surface), `vc_ruled_surface()`
  and `vc_surface_area()` for any surface.
* `vc_is_conservative()` (curl on sample points; zero curl is evidence, and
  simple connectivity stays a hypothesis), `vc_potential()` (a potential
  field built from segment line integrals), `vc_streamline()` (RK4
  trajectory returned as a curve) and `vc_osculating()` (radius, center and
  the circle as a curve).
* `vc_latex()` for expressions, objects and values, and `vc_as_json()` for
  apps (Shiny, webR). JSON is written without new dependencies.

## Stage 4: teaching operations

* `vc_limit()`, `vc_secant()` (one step or a shrinking sequence),
  `vc_taylor()` (a new scalar field; any order in one variable when the
  derivatives are exact, with coefficients written as fractions),
  `vc_tangent_plane()` and `vc_linearize()` (differential against the actual
  change).
* `vc_newton()` for equations and square systems, with the iteration table.
* `vc_critical_points()` on an interval or a box, `vc_concavity()`,
  `vc_lagrange()` and `vc_related_rates()`. Second derivative tests need the
  C2 hypothesis: `assume_c2 = NULL` takes it for single-expression fields.
* `vc_riemann()` in one and two variables, with refinement tables for
  several `n`; `vc_accumulate()` builds the accumulation function A(x) (integral of f from a to x) or checks
  the fundamental theorem; `vc_integral(method = )` compares quadrature rules.

## Stage 3: curves, integrals and theorems

* Curves: `vc_arc_length()`, `vc_curvature()`, `vc_torsion()` and
  `vc_frenet()`, with exact derivatives when the curve is one expression.
  Plane curves are treated as curves in z = 0. `vc_norm()` on a curve or
  vector field gives the speed or magnitude as a scalar field, so
  `r |> vc_derivative() |> vc_norm() |> vc_integral()` is the arc length.
* `vc_integral()` integrates a scalar field over any region of the package
  (interval, rectangle, type I/II, polar, box, solids in Cartesian,
  cylindrical and spherical form), choosing the Jacobian from the region,
  or over a `vc_surface()` (dS).
* `vc_line_integral()` (scalar ds or vector work, piece by piece on
  piecewise curves such as `vc_boundary()`) and `vc_flux()`.
* `vc_green()` (any plane region, through its boundary), `vc_stokes()`
  (parametric patch) and `vc_gauss()` (box) report both sides of the
  theorem and their difference.

## Stage 2: differential operations and results

* Chainable operations: `vc_partial()`, `vc_derivative()` (order 1 to 3, for
  one-variable fields and curves), `vc_gradient()`, `vc_directional()`,
  `vc_hessian()`, `vc_laplacian()`, `vc_jacobian()`, `vc_divergence()` and
  `vc_curl()` (2D and 3D). Without `at` they return the derived object;
  with `at` they return a `vc_result`.
* Fields written as one expression are differentiated exactly with
  `stats::D()` and each step is shown as a formula. Other functions use the
  2.0 finite-difference engine, which switches to one-sided differences at
  the border of a domain. Exact derivatives given by the user (`grad`,
  `jacobian`, `d1`...) are used when there is no expression.
* `vc_result` methods: `print()`, `summary()` (steps and 2.0 diagnostics),
  `as.data.frame()`, `as_tibble()`, `vc_value()` and `vc_steps()`.
  `vc_steps()` also lists the steps of a chain of operations on an object.
* `at` accepts a point, a matrix or a data frame; several points give one
  row each.
* `vc_control()` now leaves `tol` and `rel_tol` as `NULL` (each operation's
  default) and `warn = FALSE`, since results print the outcome of their
  checks.

## Stage 1: objects, regions and vectors

* New S3 objects: `vc_scalar_field()`, `vc_vector_field()`, `vc_curve()` and
  `vc_surface()`. Functions can be written as `\(x, y) ...` or as `\(p) ...`
  with `vars`; one-variable functions are scalar fields with n = 1.
* Domains: a region or a logical predicate. Evaluating outside the domain, or
  where the function is not finite, is an error that names the point.
* `vc_evaluate()` takes one point, a matrix, a data frame, or a vector of
  values for one-variable objects, and returns a number, a named vector or a
  data frame.
* Regions: `vc_interval()`, `vc_rectangle()`, `vc_cuboid()`, `vc_region_x()`,
  `vc_region_y()`, `vc_region_polar()`, `vc_solid()`, `vc_solid_cylindrical()`
  and `vc_solid_spherical()`, with `vc_contains()`, `vc_measure()` and
  `vc_boundary()` (plane regions and intervals for now).
* Vectors: `vc_dot()`, `vc_cross()`, `vc_norm()`, `vc_unit()`, `vc_angle()`.
* `vc_control()` groups tolerances, steps and sample sizes.
* Messages are in English by default; `options(vectorialcalculus.lang = "es")` switches them to Spanish.
* The 107 functions of 2.0 are no longer exported. They are the internal
  engine, renamed `.vc2_*`, and their mathematics and tests are unchanged.
