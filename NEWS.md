# vectorialcalculus (development version, towards 3.0.0)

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
