#' Deprecated names from version 1.0.5
#'
#' The 47 functions of version 1.0.5 keep working for one more version as thin
#' wrappers around the 3.0 API. Each call warns once with
#' [.Deprecated()] and names its replacement. They return the 3.0 objects
#' and results (or a plotly object for the functions that only drew a
#' picture), not the old lists, and they ignore the old styling arguments
#' (colors, line widths, scenes, frame times...): use [plot()],
#' `plotly::layout()` and the [vc_layers] instead.
#'
#' | 1.0.5 | 3.0 |
#' |---|---|
#' | `gradient_scalar(f, x0)` | `vc_gradient(f, at = x0)` |
#' | `divergence_field(F, x0)` | `vc_divergence(F, at = x0)` |
#' | `curl3d(F, x, y, z)` | `vc_curl(F, at = c(x, y, z))` |
#' | `arc_length3d(X, Y, Z, a, b)` | `vc_arc_length(vc_curve(r, c(a, b)))` |
#' | `frenet_frame3d(X, Y, Z, a, b, t)` | `vc_frenet(r, at = t)` |
#' | `line_integral3d_work(F, r, a, b)` | `vc_line_integral(F, vc_curve(r, c(a, b)))` |
#' | `integrate_double_xy(f, a, b, g1, g2)` | `vc_integral(f, vc_region_x(c(a, b), g1, g2))` |
#' | `plot_curve3d(data)` | `plot(vc_curve(r, c(a, b)))` |
#'
#' The complete correspondence is in `development/CAPABILITIES.md`.
#'
#' @param X,Y,Z Coordinate functions of a curve \eqn{r(t) = (X(t), Y(t), Z(t))}.
#' @param a,b Parameter interval (or, depending on the function, outer
#'   integration limits or axis position, as in 1.0.5).
#' @param f,g,field,F,r,gfun,xfun,yfun,zfun Functions with the 1.0.5 meaning.
#' @param ... Old arguments that no longer apply (styling, sampling).
#' @return The 3.0 object, result or plot that replaces the old output.
#' @keywords internal
#' @name vc_deprecated
NULL

.vc3_deprecated <- function(old, new) {
  .Deprecated(new, package = "vectorialcalculus",
              msg = sprintf("'%s()' is deprecated since vectorialcalculus 3.0.0. Use %s instead.", old, new))
}

.vc3_xyz <- function(X, Y, Z, a = NULL, b = NULL) {
  force(X); force(Y); force(Z)
  r <- function(t) c(X(t), Y(t), Z(t))
  vc_curve(r, t_range = if (is.null(a)) NULL else c(a, b))
}

# 1.0.5 functions often took f(x) with a vector x: give such functions as
# many variables as the point has.
.vc3_legacy_sf <- function(f, n) {
  if (n > 1L && length(.vc3_formals(f)$required) == 1L) {
    return(vc_scalar_field(f, vars = paste0("x", seq_len(n)), input = "vector"))
  }
  vc_scalar_field(f)
}

.vc3_legacy_vf <- function(F, n) {
  if (n > 1L && length(.vc3_formals(F)$required) == 1L) {
    return(vc_vector_field(F, vars = c("x", "y", "z", paste0("x", 4:9))[seq_len(n)], input = "vector"))
  }
  vc_vector_field(F)
}

.vc3_frame_part <- function(old, X, Y, Z, a, b, t_points) {
  .vc3_deprecated(old, "vc_frenet(curve, at = t)")
  vc_frenet(.vc3_xyz(X, Y, Z, a, b), at = t_points %||% seq(a, b, length.out = 5L))
}

#' @rdname vc_deprecated
#' @export
arc_length3d <- function(X, Y, Z, a, b, ...) {
  .vc3_deprecated("arc_length3d", "vc_arc_length(vc_curve(r, c(a, b)))")
  vc_arc_length(.vc3_xyz(X, Y, Z, a, b))
}

#' @rdname vc_deprecated
#' @param t_points Parameter values.
#' @export
tangent3d <- function(X, Y, Z, a, b, t_points = NULL, ...) .vc3_frame_part("tangent3d", X, Y, Z, a, b, t_points)

#' @rdname vc_deprecated
#' @export
normal3d <- function(X, Y, Z, a, b, t_points = NULL, ...) .vc3_frame_part("normal3d", X, Y, Z, a, b, t_points)

#' @rdname vc_deprecated
#' @export
binormal3d <- function(X, Y, Z, a, b, t_points = NULL, ...) .vc3_frame_part("binormal3d", X, Y, Z, a, b, t_points)

#' @rdname vc_deprecated
#' @export
frenet_frame3d <- function(X, Y, Z, a, b, t_points = NULL, ...) {
  .vc3_frame_part("frenet_frame3d", X, Y, Z, a, b, t_points)
}

#' @rdname vc_deprecated
#' @param t0 Parameter value.
#' @export
curvature_torsion3d <- function(X, Y, Z, t0, ...) {
  .vc3_deprecated("curvature_torsion3d", "vc_curvature() and vc_torsion()")
  C <- .vc3_xyz(X, Y, Z)
  list(curvature = vc_curvature(C, at = t0), torsion = vc_torsion(C, at = t0))
}

#' @rdname vc_deprecated
#' @param n_samples Number of samples.
#' @export
curve_sample3d <- function(X, Y, Z, a, b, n_samples = 100L, ...) {
  .vc3_deprecated("curve_sample3d", "vc_evaluate(vc_curve(r, c(a, b)), t)")
  ts <- seq(a, b, length.out = n_samples)
  data.frame(t = ts, x = vapply(ts, X, numeric(1)), y = vapply(ts, Y, numeric(1)), z = vapply(ts, Z, numeric(1)))
}

#' @rdname vc_deprecated
#' @param data Data frame with columns t, x, y, z.
#' @export
plot_curve3d <- function(data, ...) {
  .vc3_deprecated("plot_curve3d", "plot(vc_curve(r, c(a, b)))")
  .vc3_need_plotly()
  .vc3_axes3(plotly::plot_ly(x = data$x, y = data$y, z = data$z, type = "scatter3d", mode = "lines",
                             line = list(color = .vc3_pal[["main"]], width = 6)))
}

#' @rdname vc_deprecated
#' @param s_range,dir Ruling range and direction.
#' @export
cylindrical_surface3d <- function(X, Y, Z, a, b, s_range = c(0, 1), dir = c(0, 0, 1), ...) {
  .vc3_deprecated("cylindrical_surface3d", "vc_ruled_surface(curve, direction, s_range)")
  vc_ruled_surface(.vc3_xyz(X, Y, Z, a, b), direction = dir, s_range = s_range)
}

#' @rdname vc_deprecated
#' @export
osculating_circle3d <- function(X, Y, Z, a, b, t_points = NULL, ...) {
  .vc3_deprecated("osculating_circle3d", "vc_osculating(curve, at = t)")
  C <- .vc3_xyz(X, Y, Z, a, b)
  lapply(t_points %||% seq(a, b, length.out = 3L), function(t) vc_osculating(C, at = t))
}

#' @rdname vc_deprecated
#' @export
osculating_ribbon3d <- function(X, Y, Z, a, b, ...) {
  .vc3_deprecated("osculating_ribbon3d", "plot(curve) |> vc_add_curve(vc_osculating(curve, at = t)$circle)")
  C <- .vc3_xyz(X, Y, Z, a, b)
  p <- plot(C)
  for (t in seq(a, b, length.out = 7L)) {
    o <- tryCatch(vc_osculating(C, at = t), error = function(e) NULL)
    if (!is.null(o)) p <- vc_add_curve(p, o$circle, name = paste0("t = ", signif(t, 3)))
  }
  p
}

#' @rdname vc_deprecated
#' @param x0,y0,x,y,z,point Evaluation point.
#' @export
gradient_scalar <- function(f, x0, ...) {
  .vc3_deprecated("gradient_scalar", "vc_gradient(f, at = x0)")
  vc_gradient(.vc3_legacy_sf(f, length(x0)), at = x0)
}

#' @rdname vc_deprecated
#' @export
total_differential_nd <- function(f, x0, ...) {
  .vc3_deprecated("total_differential_nd", "vc_gradient(f, at = x0) or vc_linearize()")
  vc_gradient(.vc3_legacy_sf(f, length(x0)), at = x0)
}

#' @rdname vc_deprecated
#' @export
partial_derivatives_surface <- function(f, x0, y0, ...) {
  .vc3_deprecated("partial_derivatives_surface", "vc_gradient(f, at = c(x0, y0))")
  vc_gradient(vc_scalar_field(f), at = c(x0, y0))
}

#' @rdname vc_deprecated
#' @export
gradient_direction2d <- function(f, x0, y0, ...) {
  .vc3_deprecated("gradient_direction2d", "vc_gradient(f, at = c(x0, y0))")
  vc_gradient(vc_scalar_field(f), at = c(x0, y0))
}

#' @rdname vc_deprecated
#' @param v Direction.
#' @export
directional_derivative3d <- function(f, x0, v, ...) {
  .vc3_deprecated("directional_derivative3d", "vc_directional(f, u = v, at = x0)")
  vc_directional(.vc3_legacy_sf(f, length(x0)), u = v, at = x0)
}

#' @rdname vc_deprecated
#' @export
tangent_plane3d <- function(f, point, ...) {
  .vc3_deprecated("tangent_plane3d", "vc_tangent_plane(f, at = point)")
  vc_tangent_plane(vc_scalar_field(f), at = point)
}

#' @rdname vc_deprecated
#' @param xlim,ylim Plotting window.
#' @export
plot_surface_with_tangents <- function(f, x0, y0, xlim = x0 + c(-2, 2), ylim = y0 + c(-2, 2), ...) {
  .vc3_deprecated("plot_surface_with_tangents", "plot(f) |> vc_add_vector()")
  s <- vc_scalar_field(f)
  g <- vc_value(vc_gradient(s, at = c(x0, y0)))
  z0 <- vc_evaluate(s, c(x0, y0))
  plot(s, region = vc_rectangle(xlim, ylim)) |>
    vc_add_point(c(x0, y0, z0)) |>
    vc_add_vector(c(x0, y0, z0), c(1, 0, g[[1]]), name = "x tangent") |>
    vc_add_vector(c(x0, y0, z0), c(0, 1, g[[2]]), color = .vc3_pal[["good"]], name = "y tangent")
}

#' @rdname vc_deprecated
#' @export
divergence_field <- function(field, x0, ...) {
  .vc3_deprecated("divergence_field", "vc_divergence(F, at = x0)")
  vc_divergence(.vc3_legacy_vf(field, length(x0)), at = x0)
}

#' @rdname vc_deprecated
#' @export
curl3d <- function(field, x, y, z, ...) {
  .vc3_deprecated("curl3d", "vc_curl(F, at = c(x, y, z))")
  vc_curl(vc_vector_field(field), at = c(x, y, z))
}

#' @rdname vc_deprecated
#' @param assume_c2,assume_differentiable Smoothness hypotheses, as in
#'   [vc_lagrange()]; without them, functions of a vector are not classified.
#' @param bounds Matrix with one row c(min, max) per variable, or a list.
#' @export
critical_points_nd <- function(f, bounds, assume_c2 = NULL, ...) {
  .vc3_deprecated("critical_points_nd", "vc_critical_points(f, vc_rectangle() or vc_cuboid())")
  B <- if (is.list(bounds)) do.call(rbind, bounds) else as.matrix(bounds)
  R <- switch(as.character(nrow(B)), "2" = vc_rectangle(B[1, ], B[2, ]), "3" = vc_cuboid(B[1, ], B[2, ], B[3, ]),
              .vc3_stop("En 3.0 la b\u00fasqueda es en 2 o 3 variables.", "In 3.0 the search runs in 2 or 3 variables."))
  vc_critical_points(.vc3_legacy_sf(f, nrow(B)), R, assume_c2 = assume_c2)
}

#' @rdname vc_deprecated
#' @export
critical_points_2d <- function(f, xlim, ylim, ...) {
  .vc3_deprecated("critical_points_2d", "vc_critical_points(f, vc_rectangle(xlim, ylim))")
  vc_critical_points(vc_scalar_field(f), vc_rectangle(xlim, ylim))
}

#' @rdname vc_deprecated
#' @export
lagrange_check <- function(f, g, x, assume_c2 = NULL, ...) {
  .vc3_deprecated("lagrange_check", "vc_lagrange(f, g, at = x)")
  if (is.list(g)) {
    gs <- g
    g <- vc_vector_field(function(p) vapply(gs, function(gi) as.double(gi(p)), numeric(1)),
                         vars = paste0("x", seq_along(x)), input = "vector")
  }
  if (is.function(g) && length(.vc3_formals(g)$required) == 1L) g <- .vc3_legacy_sf(g, length(x))
  vc_lagrange(.vc3_legacy_sf(f, length(x)), g, at = x, assume_c2 = assume_c2)
}

#' @rdname vc_deprecated
#' @param known_rates,solve_for Known rates and the index of the unknown one.
#' @export
related_rates_grad <- function(g, x, known_rates, solve_for = NULL, assume_differentiable = NULL, ...) {
  .vc3_deprecated("related_rates_grad", "vc_related_rates(g, at = x, rates = c(..., NA))")
  n <- length(x)
  k <- if (is.null(solve_for)) n else if (is.character(solve_for)) match(solve_for, names(known_rates)) else solve_for
  rates <- if (length(known_rates) == n) replace(as.double(known_rates), k, NA) else
    append(as.double(known_rates), NA, after = k - 1L)
  vc_related_rates(.vc3_legacy_sf(g, n), at = x, rates = rates, assume_differentiable = assume_differentiable)
}

#' @rdname vc_deprecated
#' @param df,J Derivative or Jacobian (no longer needed).
#' @export
newton_raphson_anim <- function(f, x0, df = NULL, ...) {
  .vc3_deprecated("newton_raphson_anim", "plot(vc_newton(f, at = x0), steps = TRUE)")
  plot(vc_newton(vc_scalar_field(f), at = x0), steps = TRUE)
}

#' @rdname vc_deprecated
#' @export
newton_raphson2d <- function(f, x0, J = NULL, ...) {
  .vc3_deprecated("newton_raphson2d", "vc_newton(F, at = x0)")
  vc_newton(vc_vector_field(f), at = x0)
}

#' @rdname vc_deprecated
#' @param h_vals Steps.
#' @export
secant_tangent <- function(f, x0, h_vals = c(1, 0.5, 0.25, 0.1), ...) {
  .vc3_deprecated("secant_tangent", "plot(vc_secant(f, at = x0, h = h), steps = TRUE)")
  plot(vc_secant(vc_scalar_field(f), at = x0, h = h_vals), steps = TRUE)
}

#' @rdname vc_deprecated
#' @param n,n_vals,N,nx Number of subintervals.
#' @export
riemann_rectangles2d <- function(f, a, b, n_vals = c(4, 8, 16, 32), ...) {
  .vc3_deprecated("riemann_rectangles2d", "vc_riemann(f, vc_interval(a, b), n = n_vals)")
  vc_riemann(vc_scalar_field(f), vc_interval(a, b), n = sort(n_vals))
}

#' @rdname vc_deprecated
#' @param methods Old sample rule; only the midpoint survives as such.
#' @export
riemann_sum_1d_plot <- function(f, xlim, n = 10L, methods = "mid", ...) {
  .vc3_deprecated("riemann_sum_1d_plot", "plot(vc_riemann(f, vc_interval(a, b), n))")
  plot(vc_riemann(vc_scalar_field(f), vc_interval(xlim[1], xlim[2]), n = n))
}

#' @rdname vc_deprecated
#' @export
riemann_sum_2d_plot <- function(f, xlim, ylim, nx = 10L, ...) {
  .vc3_deprecated("riemann_sum_2d_plot", "plot(vc_riemann(f, vc_rectangle(xlim, ylim), n))")
  plot(vc_riemann(vc_scalar_field(f), vc_rectangle(xlim, ylim), n = nx))
}

#' @rdname vc_deprecated
#' @param f1,f2,H1,H2 Lower and upper boundaries y = H1(x), y = H2(x).
#' @export
riemann_prisms3d <- function(f, f1, f2, a, b, N = 8L, ...) {
  .vc3_deprecated("riemann_prisms3d", "vc_riemann(f, vc_region_x(c(a, b), f1, f2), n)")
  vc_riemann(vc_scalar_field(f), vc_region_x(c(a, b), f1, f2), n = N)
}

#' @rdname vc_deprecated
#' @param const_min,const_max,limit1,limit2,region_type Region of integration.
#' @export
integrate_double_xy <- function(f, const_min, const_max, limit1, limit2, region_type = "type1", ...) {
  .vc3_deprecated("integrate_double_xy", "vc_integral(f, vc_region_x() or vc_region_y())")
  R <- if (identical(region_type, "type2")) vc_region_y(c(const_min, const_max), limit1, limit2) else
    vc_region_x(c(const_min, const_max), limit1, limit2)
  vc_integral(vc_scalar_field(f), R)
}

#' @rdname vc_deprecated
#' @param theta_min,theta_max,r_limit1,r_limit2 Polar region.
#' @export
integrate_double_polar <- function(f, theta_min, theta_max, r_limit1, r_limit2, ...) {
  .vc3_deprecated("integrate_double_polar", "vc_integral(f, vc_region_polar(theta, r_inner, r_outer))")
  vc_integral(vc_scalar_field(f), vc_region_polar(c(theta_min, theta_max), r_limit1, r_limit2))
}

#' @rdname vc_deprecated
#' @param x_min,x_max,y_limit1,y_limit2,z_limit1,z_limit2 Solid of integration.
#' @export
integrate_triple_general <- function(f, x_min, x_max, y_limit1, y_limit2, z_limit1, z_limit2, ...) {
  .vc3_deprecated("integrate_triple_general", "vc_integral(f, vc_solid(vc_region_x(...), bottom, top))")
  vc_integral(vc_scalar_field(f), vc_solid(vc_region_x(c(x_min, x_max), y_limit1, y_limit2), z_limit1, z_limit2))
}

#' @rdname vc_deprecated
#' @export
line_integral2d <- function(f, r, a, b, ...) {
  .vc3_deprecated("line_integral2d", "vc_line_integral(f, along = vc_curve(r, c(a, b)))")
  vc_line_integral(vc_scalar_field(f), along = vc_curve(r, c(a, b)))
}

#' @rdname vc_deprecated
#' @export
line_integral_vector2d <- function(field, r, a, b, ...) {
  .vc3_deprecated("line_integral_vector2d", "vc_line_integral(F, along = vc_curve(r, c(a, b)))")
  vc_line_integral(vc_vector_field(field), along = vc_curve(r, c(a, b)))
}

#' @rdname vc_deprecated
#' @export
line_integral3d_work <- function(field, r, a, b, ...) {
  .vc3_deprecated("line_integral3d_work", "vc_line_integral(F, along = vc_curve(r, c(a, b)))")
  vc_line_integral(vc_vector_field(field), along = vc_curve(r, c(a, b)))
}

#' @rdname vc_deprecated
#' @param scalar_phi,vector_F,orientation Integrand and normal of the graph.
#' @export
surface_integral_z <- function(gfun, xlim, ylim, scalar_phi = NULL, vector_F = NULL, orientation = "up", ...) {
  .vc3_deprecated("surface_integral_z", "vc_integral() or vc_flux() on vc_graph_surface()")
  S <- vc_graph_surface(vc_scalar_field(gfun), vc_rectangle(xlim, ylim))
  list(surface = S,
       scalar = if (!is.null(scalar_phi)) vc_integral(vc_scalar_field(scalar_phi), S),
       flux = if (!is.null(vector_F)) vc_flux(vc_vector_field(vector_F), S,
                                              orientation = if (identical(orientation, "down")) "reverse" else "forward"))
}

#' @rdname vc_deprecated
#' @param urange,vrange Parameter ranges.
#' @export
surface_parametric_area <- function(xfun, yfun, zfun, urange, vrange, ...) {
  .vc3_deprecated("surface_parametric_area", "vc_surface_area(vc_surface(s, u_range, v_range))")
  force(xfun); force(yfun); force(zfun)
  vc_surface_area(vc_surface(function(u, v) c(xfun(u, v), yfun(u, v), zfun(u, v)), urange, vrange))
}

#' @rdname vc_deprecated
#' @export
solid_of_revolution_y <- function(f, xlim, a = 0, ...) {
  .vc3_deprecated("solid_of_revolution_y", "vc_revolve(f, interval, at = a)")
  vc_revolve(vc_scalar_field(f), xlim, axis = "x", at = a)
}

#' @rdname vc_deprecated
#' @param G1,G2,Z1,Z2 Bottom and top heights.
#' @export
solid_xyz3d <- function(H1, H2, G1, G2, a, b, ...) {
  .vc3_deprecated("solid_xyz3d", "vc_solid(vc_region_x(c(a, b), H1, H2), G1, G2)")
  vc_solid(vc_region_x(c(a, b), H1, H2), G1, G2)
}

#' @rdname vc_deprecated
#' @param R1,R2,th_min,th_max Radii and angles.
#' @export
solid_cylindrical3d <- function(R1, R2, Z1, Z2, th_min = 0, th_max = 2 * pi, ...) {
  .vc3_deprecated("solid_cylindrical3d", "vc_solid_cylindrical(vc_region_polar(theta, R1, R2), Z1, Z2)")
  vc_solid_cylindrical(vc_region_polar(c(th_min, th_max), R1, R2), Z1, Z2)
}

#' @rdname vc_deprecated
#' @param theta_range,phi_range Angles.
#' @export
solid_spherical3d <- function(R1, R2, theta_range = c(0, 2 * pi), phi_range = c(0, pi), ...) {
  .vc3_deprecated("solid_spherical3d", "vc_solid_spherical(theta, phi, R1, R2)")
  vc_solid_spherical(theta_range, phi_range, R1, R2)
}

#' @rdname vc_deprecated
#' @export
xy_region <- function(H1, H2, a, b, ...) {
  .vc3_deprecated("xy_region", "plot(vc_region_x(c(a, b), H1, H2))")
  plot(vc_region_x(c(a, b), H1, H2))
}

#' @rdname vc_deprecated
#' @param z0 Height of the plane.
#' @export
region_xyz0 <- function(H1, H2, a, b, z0 = 0, ...) {
  .vc3_deprecated("region_xyz0", "plot(vc_region_x(c(a, b), H1, H2))")
  plot(vc_solid(vc_region_x(c(a, b), H1, H2), z0, z0))
}

.vc3_box_of <- function(H1, H2, G1, G2, a, b) {
  xs <- seq(a, b, length.out = 21)
  ys <- range(c(vapply(xs, H1, numeric(1)), vapply(xs, H2, numeric(1))))
  P <- expand.grid(x = xs, s = seq(0, 1, length.out = 5))
  zs <- unlist(lapply(seq_len(nrow(P)), function(i) {
    y <- H1(P$x[i]) + P$s[i] * (H2(P$x[i]) - H1(P$x[i])); c(G1(P$x[i], y), G2(P$x[i], y))
  }))
  zr <- range(zs)
  if (diff(ys) == 0) ys <- ys + c(-0.5, 0.5)
  if (diff(zr) == 0) zr <- zr + c(-0.5, 0.5)
  vc_cuboid(c(a, b), ys, zr)
}

#' @rdname vc_deprecated
#' @export
vector_field3d <- function(F, H1, H2, G1, G2, a, b, ...) {
  .vc3_deprecated("vector_field3d", "plot(vc_vector_field(F), region = vc_cuboid(...))")
  plot(vc_vector_field(F), region = .vc3_box_of(H1, H2, G1, G2, a, b))
}

#' @rdname vc_deprecated
#' @param p,t_final Start of the streamline and final time.
#' @export
streamline_and_field3d <- function(field, H1, H2, G1, G2, a, b, p, t_final = 1, ...) {
  .vc3_deprecated("streamline_and_field3d", "plot(F) |> vc_add_curve(vc_streamline(F, from, t_range))")
  Fv <- vc_vector_field(field)
  plot(Fv, region = .vc3_box_of(H1, H2, G1, G2, a, b)) |>
    vc_add_curve(vc_streamline(Fv, from = p, t_range = c(0, t_final)))
}
