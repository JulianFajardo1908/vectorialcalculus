dep <- function(expr) {
  w <- NULL
  val <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  })
  expect_true(any(grepl("deprecated", w)))
  val
}

test_that("1.0.5 names still work and point to the 3.0 API", {
  X <- function(t) cos(t); Y <- function(t) sin(t); Z <- function(t) t
  expect_equal(vc_value(dep(arc_length3d(X, Y, Z, 0, 2 * pi))), 2 * sqrt(2) * pi, tolerance = 1e-8)
  fr <- dep(frenet_frame3d(X, Y, Z, 0, 1, t_points = c(0, 1)))
  expect_equal(nrow(fr$points), 2L)
  for (fn in list(tangent3d, normal3d, binormal3d)) expect_s3_class(dep(fn(X, Y, Z, 0, 1, t_points = 0)), "vc_result")
  ct <- dep(curvature_torsion3d(X, Y, Z, t0 = 1))
  expect_equal(vc_value(ct$curvature), 0.5, tolerance = 1e-6)
  expect_equal(vc_value(ct$torsion), 0.5, tolerance = 1e-3)
  expect_equal(nrow(dep(curve_sample3d(X, Y, Z, 0, 1, n_samples = 11))), 11L)
  expect_equal(vc_value(dep(osculating_circle3d(X, Y, Z, 0, 1, t_points = 0))[[1]])[[1]], 2, tolerance = 1e-8)
  cyl <- dep(cylindrical_surface3d(X, Y, function(t) 0, 0, 2 * pi, s_range = c(0, 1), dir = c(0, 0, 1)))
  expect_equal(vc_value(vc_surface_area(cyl)), 2 * pi, tolerance = 1e-6)

  f <- function(x, y) x^2 * y
  expect_equal(unname(vc_value(dep(gradient_scalar(function(p) p[1]^2 * p[2], c(1, 2))))), c(4, 1), tolerance = 1e-6)
  expect_equal(unname(vc_value(dep(partial_derivatives_surface(f, 1, 2)))), c(4, 1), tolerance = 1e-6)
  expect_equal(unname(vc_value(dep(gradient_direction2d(f, 1, 2)))), c(4, 1), tolerance = 1e-6)
  expect_equal(unname(vc_value(dep(total_differential_nd(function(p) sum(p^2), c(1, 2, 3))))), c(2, 4, 6),
               tolerance = 1e-6)
  expect_equal(vc_value(dep(directional_derivative3d(f, c(1, 2), c(1, 0)))), 4, tolerance = 1e-6)
  expect_s3_class(dep(tangent_plane3d(f, c(1, 2))), "vc_taylor")
  expect_equal(vc_value(dep(divergence_field(function(p) p, c(1, 2, 3)))), 3, tolerance = 1e-6)
  expect_equal(unname(vc_value(dep(curl3d(function(x, y, z) c(-y, x, 0), 0, 0, 0)))), c(0, 0, 2), tolerance = 1e-6)

  cp <- dep(critical_points_2d(function(x, y) x^2 + y^2, c(-1, 1), c(-1, 1)))
  expect_equal(vc_value(cp)$classification, "minimum")
  cpn <- dep(critical_points_nd(function(p) sum((p - 0.5)^2), rbind(c(0, 1), c(0, 1), c(0, 1)),
                                   assume_c2 = TRUE))
  expect_equal(vc_value(cpn)$classification, "minimum")
  lg <- dep(lagrange_check(function(p) p[1] * p[2], function(p) p[1] + p[2] - 2, c(1, 1),
                                 assume_c2 = TRUE))
  expect_equal(unname(vc_value(lg)), c(1, 1), tolerance = 1e-6)   # f and lambda
  lg2 <- dep(lagrange_check(function(p) sum(p^2), list(function(p) sum(p) - 3, function(p) p[1] - p[2]), c(1, 1, 1)))
  expect_equal(length(vc_value(lg2)), 3L)
  rr <- dep(related_rates_grad(function(p) p[1]^2 + p[2]^2 - 25, c(3, 4), known_rates = 2, solve_for = 2,
                                 assume_differentiable = TRUE))
  expect_equal(unname(vc_value(rr)), c(2, -1.5), tolerance = 1e-8)
  expect_equal(unname(vc_value(dep(newton_raphson2d(function(x, y) c(x^2 + y^2 - 4, x - y), c(1, 2))))),
               rep(sqrt(2), 2), tolerance = 1e-8)
  expect_equal(vc_value(dep(riemann_rectangles2d(function(x) x^2, 0, 1, n_vals = c(8, 4)))), 0.33203125)
  expect_equal(vc_value(dep(riemann_prisms3d(function(x, y) 1, function(x) 0, function(x) 1, 0, 1, N = 2))), 1)

  expect_equal(vc_value(dep(integrate_double_xy(function(x, y) x * y, 0, 1, function(x) 0, function(x) x))), 1 / 8,
               tolerance = 1e-8)
  expect_equal(vc_value(dep(integrate_double_xy(function(x, y) 1, 0, 1, function(y) 0, function(y) y,
                                                region_type = "type2"))), 0.5, tolerance = 1e-8)
  expect_equal(vc_value(dep(integrate_double_polar(function(x, y) 1, 0, 2 * pi, function(t) 0, function(t) 1))), pi,
               tolerance = 1e-8)
  expect_equal(vc_value(dep(integrate_triple_general(function(x, y, z) 1, 0, 1, function(x) 0, function(x) 1,
                                                     function(x, y) 0, function(x, y) 1))), 1, tolerance = 1e-8)
  circle <- function(t) c(cos(t), sin(t))
  expect_equal(vc_value(dep(line_integral2d(function(x, y) 1, circle, 0, 2 * pi))), 2 * pi, tolerance = 1e-8)
  expect_equal(vc_value(dep(line_integral_vector2d(function(x, y) c(-y, x), circle, 0, 2 * pi))), 2 * pi,
               tolerance = 1e-8)
  expect_equal(vc_value(dep(line_integral3d_work(function(x, y, z) c(0, 0, 1), function(t) c(t, t, t), 0, 1))), 1,
               tolerance = 1e-8)
  si <- dep(surface_integral_z(function(x, y) x + y, c(0, 1), c(0, 1), scalar_phi = function(x, y, z) 1,
                               vector_F = function(x, y, z) c(0, 0, 1)))
  expect_equal(vc_value(si$scalar), sqrt(3), tolerance = 1e-6)
  expect_equal(vc_value(si$flux), 1, tolerance = 1e-8)
  expect_equal(vc_value(dep(surface_parametric_area(function(u, v) u, function(u, v) v, function(u, v) 0,
                                                    c(0, 2), c(0, 3)))), 6, tolerance = 1e-8)
  expect_equal(vc_value(vc_measure(dep(solid_of_revolution_y(function(x) x, c(0, 1))))), pi / 3, tolerance = 1e-8)
  expect_s3_class(dep(solid_xyz3d(function(x) 0, function(x) 1, function(x, y) 0, function(x, y) 1, 0, 1)), "vc_region")
  expect_equal(vc_value(vc_measure(dep(solid_cylindrical3d(function(t) 0, function(t) 1, function(r, t) 0,
                                                           function(r, t) 1)))), pi, tolerance = 1e-6)
  expect_equal(vc_value(vc_measure(dep(solid_spherical3d(function(t, p) 0, function(t, p) 1)))), 4 * pi / 3,
               tolerance = 1e-5)
})

test_that("1.0.5 plotting names return plotly objects", {
  skip_if_not_installed("plotly")
  X <- function(t) cos(t); Y <- function(t) sin(t); Z <- function(t) t
  ps <- list(
    dep(plot_curve3d(curve_sample3d(X, Y, Z, 0, 1))),
    dep(osculating_ribbon3d(X, Y, Z, 0, 2)),
    dep(plot_surface_with_tangents(function(x, y) x * y, 1, 1)),
    dep(newton_raphson_anim(function(x) x^2 - 2, 1)),
    dep(secant_tangent(function(x) x^2, 1)),
    suppressWarnings(dep(riemann_sum_1d_plot(function(x) x^2, c(0, 1), n = 4))),
    suppressWarnings(dep(riemann_sum_2d_plot(function(x, y) x * y, c(0, 1), c(0, 1), nx = 3))),
    dep(xy_region(function(x) 0, function(x) x, 0, 1)),
    dep(region_xyz0(function(x) 0, function(x) x, 0, 1)),
    dep(vector_field3d(function(x, y, z) c(-y, x, 0), function(x) 0, function(x) 1, function(x, y) 0,
                       function(x, y) 1, 0, 1)),
    dep(streamline_and_field3d(function(x, y, z) c(-y, x, 0), function(x) -1, function(x) 1, function(x, y) 0,
                               function(x, y) 1, -1, 1, p = c(1, 0, 0), t_final = 1)))
  for (p in ps) expect_s3_class(p, "plotly")
})
