skip_if_not_installed("plotly")

built <- function(p) {
  expect_s3_class(p, "plotly")
  plotly::plotly_build(p)$x
}
types <- function(p) vapply(built(p)$data, function(tr) tr$type %||% "scatter", character(1))

test_that("objects are drawn as editable plotly objects", {
  expect_equal(types(plot(vc_scalar_field(\(x) sin(x)))), "scatter")
  f2 <- vc_scalar_field(\(x, y) x^2 - y^2)
  expect_equal(types(plot(f2)), "surface")
  expect_equal(types(plot(f2, type = "contour")), "contour")
  h <- built(plot(f2, type = "heatmap", region = vc_region_polar(c(0, 2 * pi), 0, 1)))
  expect_true(anyNA(h$data[[1]]$z))      # outside the disk is left empty
  sq <- built(plot(vc_scalar_field(\(x) sqrt(x), domain = vc_interval(0, Inf))))
  expect_gte(min(sq$data[[1]]$x), 0)
  expect_equal(types(plot(vc_vector_field(\(x, y) c(-y, x)))), c("scatter", "scatter"))
  expect_equal(types(plot(vc_vector_field(\(x, y, z) c(-y, x, z)))), "cone")
  expect_equal(types(plot(vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi))))[1], "scatter")
  expect_equal(types(plot(vc_curve(\(t) c(cos(t), sin(t), t), c(0, 2 * pi))))[1], "scatter3d")
  expect_equal(types(plot(vc_surface(\(u, v) c(u, v, u * v), c(0, 1), c(0, 1)))), "surface")
  expect_equal(types(plot(vc_taylor(\(x) exp(x), at = 0, order = 3))), rep("scatter", 3))
  expect_error(plot(vc_scalar_field(\(x, y, z) x)), class = "vc_error")
  expect_error(plot(vc_hessian(f2)), class = "vc_error")
  # still plotly: it can be edited
  p <- plotly::layout(plot(f2), title = "edited")
  expect_equal(built(p)$layout$title, "edited")
})

test_that("regions and solids", {
  regions <- list(vc_interval(0, 1), vc_rectangle(c(0, 1), c(0, 2)),
                  vc_region_x(c(0, 1), \(x) x^2, \(x) sqrt(x)), vc_region_y(c(0, 1), 0, \(y) y),
                  vc_region_polar(c(0, pi), 0.5, 1))
  for (R in regions) expect_true(length(built(plot(R))$data) >= 1L)
  solids <- list(vc_cuboid(c(0, 1), c(0, 1), c(0, 1)),
                 vc_solid(vc_region_x(c(0, 1), 0, \(x) x), 0, \(x, y) x + y),
                 vc_solid_cylindrical(vc_region_polar(c(0, 2 * pi), 0, 1), 0, \(r, t) 1 - r),
                 vc_solid_spherical(rho_inner = 0.5, rho_outer = 1, phi = c(0, pi / 2)))
  for (R in solids) {
    tp <- types(plot(R))
    expect_true(all(tp %in% c("surface", "scatter3d")) && sum(tp == "scatter3d") == 1L)  # faces + edges
  }
  expect_equal(sum(types(plot(solids[[4]])) == "surface"), 2L)        # outer and inner shells
})

test_that("results reuse the 2.0 plots, with steps", {
  nw <- vc_newton(\(x) x^2 - 2, at = 3)
  expect_null(built(plot(nw))$frames)
  expect_gt(length(built(plot(nw, steps = TRUE))$frames), 1L)
  expect_error(plot(nw, steps = NA), class = "vc_error")
  sys <- vc_newton(vc_vector_field(\(x, y) c(x^2 + y^2 - 4, x - y)), at = c(1, 2))
  expect_true(length(built(plot(sys))$data) > 1L)
  rs <- list(
    vc_critical_points(\(x) x^3 - 3 * x, vc_interval(-2, 2)),
    vc_critical_points(\(x, y) x^2 - y^2, vc_rectangle(c(-1, 1), c(-1, 1))),
    vc_concavity(\(x) x^3, vc_interval(-1, 1)),
    vc_lagrange(\(x, y) x * y, \(x, y) x + y - 2, at = c(1, 1)),
    vc_related_rates(\(x, y) x^2 + y^2 - 25, at = c(3, 4), rates = c(2, NA)),
    vc_riemann(\(x) x^2, vc_interval(0, 1), n = 4),
    vc_riemann(\(x) x^2, vc_interval(0, 1), n = c(4, 8)),
    vc_accumulate(\(x) x^2, at = c(0.5, 1)),
    vc_secant(\(x) x^2, at = 1, h = 0.5),
    vc_secant(\(x) x^2, at = 1, h = c(0.5, 0.1)),
    vc_limit(\(x) sin(x) / x, at = 0),
    vc_integral(sin, vc_interval(0, pi)),
    vc_integral(\(x, y) x * y, vc_region_x(c(0, 1), 0, \(x) x)),
    vc_integral(\(x, y) 1, vc_region_polar(c(0, 2 * pi), 0, 1)),
    vc_integral(\(x, y, z) 1, vc_cuboid(c(0, 1), c(0, 1), c(0, 1))),
    vc_integral(\(x, y, z) 1, vc_solid_spherical(rho_outer = 1)),
    vc_line_integral(vc_vector_field(\(x, y) c(-y, x)), vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi))),
    vc_flux(vc_vector_field(\(x, y, z) c(0, 0, z)), vc_surface(\(u, v) c(u, v, 1), c(0, 1), c(0, 1))),
    vc_green(vc_vector_field(\(x, y) c(-y, x)), vc_rectangle(c(0, 1), c(0, 1))),
    vc_gauss(vc_vector_field(\(x, y, z) c(x, y, z)), vc_cuboid(c(0, 1), c(0, 1), c(0, 1))),
    vc_gradient(\(x, y) x * y, at = c(1, 2)),
    vc_measure(vc_revolve(\(x) x, c(0, 1))),
    vc_osculating(vc_curve(\(t) c(cos(t), sin(t), t)), at = 0),
    vc_frenet(vc_curve(\(t) c(cos(t), sin(t), t)), at = 0),
    vc_is_conservative(vc_vector_field(\(x, y) c(-y, x))))
  for (r in rs) {
    p <- suppressWarnings(plot(r))     # 2.0 riemann2d palette warning is known
    expect_true(length(built(p)$data) >= 1L, info = r$operation)
  }
  r2 <- vc_riemann(\(x, y) x * y, vc_rectangle(c(0, 1), c(0, 1)), n = c(2, 4))
  expect_true(length(suppressWarnings(plotly::plotly_build(plot(r2)))$x$data) >= 1L)
})

test_that("layers and theme chain with pipes", {
  f2 <- vc_scalar_field(\(x, y) x^2 - y^2)
  p <- plot(f2, type = "contour") |>
    vc_add_point(c(0, 0), label = "saddle") |>
    vc_add_vector(c(1, 1), c(1, -1)) |>
    vc_add_curve(vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi))) |>
    vc_add_field(vc_vector_field(\(x, y) c(-y, x)))
  b <- built(p)
  expect_gte(length(b$data), 5L)
  q <- plot(vc_curve(\(t) c(cos(t), sin(t), t), c(0, 2 * pi))) |>
    vc_add_point(c(1, 0, 0)) |>
    vc_add_vector(c(1, 0, 0), c(0, 1, 1)) |>
    vc_add_surface(\(x, y) x * y, region = vc_rectangle(c(-1, 1), c(-1, 1)))
  tq <- types(q)
  expect_true(all(c("scatter3d", "cone", "surface") %in% tq))
  expect_error(vc_add_vector(plot(f2), c(0, 0), c(1, 1, 1)), class = "vc_error")
  th <- built(vc_theme(plot(vc_scalar_field(\(x) sin(x))), base_size = 17))
  expect_equal(th$layout$font$size, 17)
})

test_that("ggplot2 autoplot for static figures", {
  skip_if_not_installed("ggplot2")
  objs <- list(vc_scalar_field(\(x) sin(x)), vc_scalar_field(\(x, y) x * y),
               vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi)), vc_vector_field(\(x, y) c(-y, x)),
               vc_region_x(c(0, 1), \(x) x^2, \(x) sqrt(x)))
  for (o in objs) expect_s3_class(ggplot2::autoplot(o), "ggplot")
  expect_error(ggplot2::autoplot(vc_curve(\(t) c(t, t, t))), class = "vc_error")
  expect_error(ggplot2::autoplot(vc_cuboid(c(0, 1), c(0, 1), c(0, 1))), class = "vc_error")
})
