#' Green, Stokes and Gauss theorems, side by side
#'
#' Each function computes both sides of the theorem separately and reports
#' them with their difference, so the theorem can be checked numerically
#' and each side can be inspected with `vc_steps()` and `summary()`.
#'
#' * `vc_green(F, region)`: circulation \eqn{\oint_C F \cdot dr} along the
#'   positively oriented boundary of a plane region, and
#'   \eqn{\iint_R (Q_x - P_y)\,dA}. Any plane region of the package works
#'   (rectangle, type I, type II, polar); the boundary is [vc_boundary()].
#' * `vc_stokes(F, surface)`: circulation along the boundary of a parametric
#'   patch and the flux of \eqn{\nabla \times F} through it.
#' * `vc_gauss(F, region)`: outward flux through the six faces of a box
#'   ([vc_cuboid()]) and \eqn{\iiint_E \nabla \cdot F\,dV}.
#'
#' Agreement within the tolerance is numerical evidence, not a proof that
#' the hypotheses of the theorem hold.
#'
#' @param field A vector field (2D for Green, 3D for Stokes and Gauss).
#' @param region A plane region (Green) or a box (Gauss).
#' @param surface A [vc_surface()].
#' @param orientation `"forward"` or `"reverse"` normal (and boundary) for
#'   Stokes.
#' @inheritParams vc_differential
#' @return A [vc_result] with both sides in `vc_value()` and their difference.
#' @examples
#' F <- vc_vector_field(\(x, y) c(-y, x))
#' F |> vc_green(vc_region_polar(c(0, 2 * pi), 0, 1))     # both sides 2 * pi
#'
#' G <- vc_vector_field(\(x, y, z) c(-y, x, 0))
#' G |> vc_stokes(vc_surface(\(u, v) c(u, v, 1 - u^2 - v^2), c(-1, 1), c(-1, 1)))
#'
#' H <- vc_vector_field(\(x, y, z) c(x, y, z))
#' H |> vc_gauss(vc_cuboid(c(0, 1), c(0, 1), c(0, 1)))      # both sides 3
#' @name vc_theorems
NULL

.vc3_theorem <- function(op, label, F, sides, side_labels, difference, tolerance, reliable,
                         method, raw, steps, where, geometry = NULL) {
  r <- .vc3_value_result(op, label, F, sides, reliable, method, raw, steps,
                         region_text = where, extra_class = "vc_theorem")
  r$side_labels <- side_labels
  r$difference <- difference
  r$tolerance <- tolerance
  r$geometry <- geometry
  r
}

#' @export
print.vc_theorem <- function(x, ...) {
  cat(x$label, "\n", sep = "")
  if (!is.null(x$region_text)) cat("  ", x$region_text, "\n", sep = "")
  w <- max(nchar(x$side_labels))
  for (i in seq_along(x$value)) {
    cat("  ", formatC(x$side_labels[i], width = -w), " = ",
        format(signif(x$value[[i]], 7)), "\n", sep = "")
  }
  cat("  ", .vc3_txt("diferencia: ", "difference: "), format(signif(x$difference, 3)),
      if (!is.null(x$tolerance)) paste0(" (", .vc3_txt("tolerancia ", "tolerance "),
                                        format(signif(x$tolerance, 3)), ")"), "\n", sep = "")
  cat("  ", .vc3_txt("m\u00e9todo: ", "method: "), .vc3_method_text(x$methods[1]), "\n", sep = "")
  if (!all(x$reliable)) {
    cat("  \u26a0 ", .vc3_txt("alguna comprobaci\u00f3n num\u00e9rica no pas\u00f3; vea summary()",
                              "some numerical check did not pass; see summary()"), "\n", sep = "")
  }
  invisible(x)
}

.vc3_theorem_field <- function(field, n, op) {
  F <- .vc3_as_field(field)
  .vc3_require(F, "vc_vector_field", op)
  if (F$n != n || !identical(F$m, as.integer(n))) {
    .vc3_stop("%s necesita un campo vectorial de R^%d en R^%d.",
              "%s needs a vector field from R^%d to R^%d.", op, n, n)
  }
  F
}

.vc3_fn_or_null <- function(sym) {
  if (is.null(sym)) return(NULL)
  f <- .vc3_sym_fn(sym)
  function(p) f(p)
}

#' @rdname vc_theorems
#' @export
vc_green <- function(field, region, control = NULL, ...) {
  F <- .vc3_theorem_field(field, 2L, "vc_green()")
  if (!inherits(region, c("vc_rectangle", "vc_region_x", "vc_region_y", "vc_region_polar"))) {
    .vc3_stop("vc_green() necesita una regi\u00f3n plana: vc_rectangle(), vc_region_x(), vc_region_y() o vc_region_polar().",
              "vc_green() needs a plane region: vc_rectangle(), vc_region_x(), vc_region_y() or vc_region_polar().")
  }
  C <- vc_boundary(region)
  line <- vc_line_integral(F, along = C, control = control)
  rot <- vc_curl(F, control = control)
  dbl <- vc_integral(rot, region, control = control)
  sides <- c(circulation = line$value, double_integral = dbl$value)
  diff <- sides[[1]] - sides[[2]]
  tol <- (line$error %||% 0) + (dbl$error %||% 0)
  labels <- c(paste0("\u222e_C ", F$symbol, " \u00b7 dr"), "\u222c_R (Q_x - P_y) dA")
  steps <- c(.vc3_define_step(F),
             paste0(.vc3_txt("Frontera orientada positivamente: ", "Positively oriented boundary: "),
                    length(C$breaks) - 1L, .vc3_txt(" tramos", " pieces")),
             paste0(labels[1], " = ", format(signif(sides[[1]], 7))),
             utils::tail(vc_steps(rot)$description, 1L),
             paste0(labels[2], " = ", format(signif(sides[[2]], 7))),
             paste0(.vc3_txt("Diferencia: ", "Difference: "), format(signif(diff, 3))))
  .vc3_theorem("green", .vc3_txt("Teorema de Green", "Green's theorem"), F, sides, labels, diff,
               NULL, line$reliable && dbl$reliable, "composed",
               list(line_integral = line, double_integral = dbl), steps, format(region), geometry = region)
}

#' @rdname vc_theorems
#' @export
vc_stokes <- function(field, surface, orientation = c("forward", "reverse"), control = NULL, ...) {
  F <- .vc3_theorem_field(field, 3L, "vc_stokes()")
  if (!inherits(surface, "vc_surface")) {
    .vc3_stop("'surface' debe crearse con vc_surface().", "'surface' must be created with vc_surface().")
  }
  orientation <- match.arg(orientation)
  ctl <- .vc3_control(control)
  q <- .vc3_quad_args(ctl)
  n <- ctl$n %||% 8L
  curl <- vc_curl(F)
  res <- .vc2_stokes(function(v) F$fn(stats::setNames(v, F$vars)), function(p) surface$fn(p),
                     surface$u_range, surface$v_range,
                     jacobian = .vc3_surface_jacobian(surface), curl = .vc3_fn_or_null(curl$exact),
                     orientation = orientation, h = ctl$h, n_boundary = ctl$n %||% 16L,
                     n_outer = n, n_inner = n, abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  sides <- c(circulation = res$circulation, curl_flux = res$curl_flux)
  labels <- c(paste0("\u222e_\u2202S ", F$symbol, " \u00b7 dr"),
              paste0("\u222c_S (\u2207\u00d7", F$symbol, ") \u00b7 n dS"))
  steps <- c(.vc3_define_step(F),
             paste0(.vc3_txt("Superficie: ", "Surface: "), .vc3_surface_text(surface)),
             utils::tail(vc_steps(curl)$description, 1L),
             paste0(labels[1], " = ", format(signif(sides[[1]], 7))),
             paste0(labels[2], " = ", format(signif(sides[[2]], 7))),
             paste0(.vc3_txt("Diferencia: ", "Difference: "), format(signif(res$difference, 3))))
  .vc3_theorem("stokes", .vc3_txt("Teorema de Stokes", "Stokes' theorem"), F, sides, labels,
               res$difference, res$tolerance, isTRUE(res$within_tolerance), "nested", res, steps,
               .vc3_surface_text(surface), geometry = surface)
}

#' @rdname vc_theorems
#' @export
vc_gauss <- function(field, region, control = NULL, ...) {
  F <- .vc3_theorem_field(field, 3L, "vc_gauss()")
  if (!inherits(region, "vc_cuboid") || any(!is.finite(c(region$xlim, region$ylim, region$zlim)))) {
    .vc3_stop("vc_gauss() necesita por ahora una caja acotada creada con vc_cuboid().",
              "vc_gauss() currently needs a bounded box created with vc_cuboid().")
  }
  ctl <- .vc3_control(control)
  q <- .vc3_quad_args(ctl)
  n <- ctl$n %||% 4L
  div <- vc_divergence(F)
  res <- .vc2_gauss(function(v) F$fn(stats::setNames(v, F$vars)), region$xlim, region$ylim,
                    region$zlim, divergence = .vc3_fn_or_null(div$exact), h = ctl$h,
                    n_outer = n, n_middle = n, n_inner = n, abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  sides <- c(outward_flux = res$outward_flux, divergence_integral = res$volume_divergence)
  labels <- c(paste0("\u222f_\u2202E ", F$symbol, " \u00b7 n dS"),
              paste0("\u222d_E \u2207\u00b7", F$symbol, " dV"))
  steps <- c(.vc3_define_step(F),
             paste0(.vc3_txt("Regi\u00f3n: ", "Region: "), format(region)),
             paste0(.vc3_txt("Flujo por las seis caras: ", "Flux through the six faces: "),
                    paste(format(signif(unlist(res$face_flux), 4)), collapse = ", ")),
             utils::tail(vc_steps(div)$description, 1L),
             paste0(labels[1], " = ", format(signif(sides[[1]], 7))),
             paste0(labels[2], " = ", format(signif(sides[[2]], 7))),
             paste0(.vc3_txt("Diferencia: ", "Difference: "), format(signif(res$difference, 3))))
  .vc3_theorem("gauss", .vc3_txt("Teorema de Gauss (divergencia)", "Gauss' (divergence) theorem"), F,
               sides, labels, res$difference, res$tolerance, isTRUE(res$within_tolerance), "nested",
               res, steps, format(region), geometry = region)
}
