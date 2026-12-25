#' Integrals over regions, curves and surfaces
#'
#' * `vc_integral(f, region)`: integral of a scalar field over a region. The
#'   region decides the kind of integral and the Jacobian: an interval gives
#'   \eqn{\int f\,dx}; rectangles, type I/II and polar regions give
#'   \eqn{\iint f\,dA} (with \eqn{r\,dr\,d\theta} in polar form); boxes and
#'   solids give \eqn{\iiint f\,dV} (with \eqn{r} or \eqn{\rho^2\sin\varphi} in
#'   cylindrical and spherical form). A [vc_surface()] as region gives the
#'   surface integral \eqn{\iint f\,dS}. For a one-variable field whose domain
#'   is a bounded interval, `region` may be omitted.
#' * `vc_line_integral(field, along)`: \eqn{\int_C f\,ds} for a scalar field,
#'   or the work \eqn{\int_C F \cdot dr} for a vector field, along a
#'   [vc_curve()] with finite `t_range` in its orientation. Piecewise curves
#'   such as [vc_boundary()] are integrated piece by piece.
#' * `vc_flux(field, surface)`: \eqn{\iint_S F \cdot n\,dS} with the normal
#'   \eqn{s_u \times s_v} (or its opposite with `orientation = "reverse"`).
#'
#' All of them use the quadrature engines of version 2.0 unchanged and
#' return a [vc_result] whose `summary()` shows the error estimate and the
#' refinement diagnostics.
#'
#' @param x,field A scalar or vector field, or a plain function.
#' @param region A region ([vc_regions]) or a [vc_surface()].
#' @param along A [vc_curve()] with a finite `t_range`.
#' @param surface A [vc_surface()].
#' @param method For a one-variable integral, `"adaptive"` (default),
#'   `"simpson"` or `"trapezoid"`. Several methods return a comparison table.
#' @param orientation `"forward"` (normal \eqn{s_u \times s_v}) or `"reverse"`.
#' @inheritParams vc_differential
#' @return A [vc_result].
#' @examples
#' f <- vc_scalar_field(\(x, y) x * y)
#' f |> vc_integral(vc_region_x(c(0, 1), 0, \(x) x))          # 1/8
#' vc_scalar_field(\(x, y) 1) |> vc_integral(vc_region_polar(c(0, 2 * pi), 0, 1))
#' vc_scalar_field(\(x, y, z) z) |> vc_integral(vc_solid_spherical(rho_outer = 1, phi = c(0, pi / 2)))
#' sin |> vc_integral(vc_interval(0, pi))                      # 2
#'
#' F <- vc_vector_field(\(x, y) c(-y, x))
#' circle <- vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi))
#' F |> vc_line_integral(along = circle)                       # 2 * pi
#'
#' G <- vc_vector_field(\(x, y, z) c(0, 0, z))
#' S <- vc_surface(\(u, v) c(u, v, 1), c(0, 1), c(0, 1))
#' G |> vc_flux(S)                                             # 1
#' @name vc_integrals
NULL

#' @rdname vc_integrals
#' @export
vc_integral <- function(x, region = NULL, control = NULL, method = NULL, ...) UseMethod("vc_integral")

#' @export
vc_integral.function <- function(x, ...) vc_integral(.vc3_as_field(x), ...)

#' @export
vc_integral.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_integral()")

#' @export
vc_integral.vc_vector_field <- function(x, ...) {
  .vc3_stop("Un campo vectorial se integra con vc_line_integral() (trabajo) o vc_flux() (flujo).",
            "A vector field is integrated with vc_line_integral() (work) or vc_flux() (flux).")
}

.vc3_quad_args <- function(ctl) {
  list(abs_tol = ctl$tol %||% 1e-8, rel_tol = ctl$rel_tol %||% 1e-8)
}

.vc3_check_region_domain <- function(f, R) {
  if (is.null(f$domain)) return(invisible(TRUE))
  pts <- if (R$dim == 2L) .vc3_region_grid(R, 5L) else matrix(.vc3_region_center(R), nrow = 1L)
  for (i in seq_len(nrow(pts))) {
    p <- pts[i, ]
    names(p) <- f$vars
    if (!isTRUE(.vc3_in_domain(f, p))) {
      .vc3_stop("La regi\u00f3n sale del dominio de %s: el punto %s no est\u00e1 en \u00e9l.",
                "The region leaves the domain of %s: the point %s is not in it.",
                f$symbol, .vc3_format_point(p))
    }
  }
  invisible(TRUE)
}

#' @export
vc_integral.vc_scalar_field <- function(x, region = NULL, control = NULL, method = NULL, ...) {
  ctl <- .vc3_control(control)
  if (is.null(region)) {
    d <- x$domain
    if (x$n == 1L && !is.null(d) && d$type == "region" && all(is.finite(d$region$xlim))) {
      region <- d$region
    } else {
      .vc3_stop("Indique la regi\u00f3n de integraci\u00f3n, por ejemplo vc_rectangle(c(0, 1), c(0, 1)).",
                "Give the integration region, for example vc_rectangle(c(0, 1), c(0, 1)).")
    }
  }
  if (inherits(region, "vc_surface")) return(.vc3_surface_scalar(x, region, ctl))
  if (inherits(region, "vc_curve")) return(vc_line_integral(x, along = region, control = control))
  if (!inherits(region, "vc_region")) {
    .vc3_stop("'region' debe ser una regi\u00f3n (vc_interval(), vc_rectangle(), ...) o una superficie.",
              "'region' must be a region (vc_interval(), vc_rectangle(), ...) or a surface.")
  }
  if (region$dim != x$n) {
    .vc3_stop("%s tiene %d variables pero la regi\u00f3n es de dimensi\u00f3n %d.",
              "%s has %d variables but the region has dimension %d.", x$symbol, x$n, region$dim)
  }
  if (region$kind %in% c("interval", "rectangle", "cuboid") &&
      any(!is.finite(unlist(region[c("xlim", "ylim", "zlim")])))) {
    .vc3_stop("La regi\u00f3n de integraci\u00f3n debe ser acotada.", "The integration region must be bounded.")
  }
  .vc3_check_region_domain(x, region)
  f <- function(v) x$fn(stats::setNames(v, x$vars))
  if (!is.null(method)) {
    if (region$kind != "interval") {
      .vc3_stop("'method' solo se usa en integrales de una variable.",
                "'method' is only used for one-variable integrals.")
    }
    method <- match.arg(method, c("adaptive", "simpson", "trapezoid"), several.ok = TRUE)
    if (length(method) > 1L) return(.vc3_integral_compare(x, region, method, ctl))
  }
  q <- .vc3_quad_args(ctl)
  n <- ctl$n
  nn <- function(default) if (is.null(n)) default else n
  R <- region
  res <- switch(R$kind,
    interval = .vc2_integrate(function(z) f(z), R$xlim, method = method %||% "adaptive",
                              n = nn(32L), abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    rectangle = .vc2_double_integrate(f, R$xlim, function(z) R$ylim[1], function(z) R$ylim[2],
                                      order = "yx", n_outer = nn(16L), n_inner = nn(16L),
                                      abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    region_x = .vc2_double_integrate(f, R$xlim, R$lower, R$upper, order = "yx",
                                     n_outer = nn(16L), n_inner = nn(16L),
                                     abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    region_y = .vc2_double_integrate(f, R$ylim, R$left, R$right, order = "xy",
                                     n_outer = nn(16L), n_inner = nn(16L),
                                     abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    region_polar = .vc2_polar_integrate(f, R$theta, R$r_inner, R$r_outer,
                                        n_outer = nn(16L), n_inner = nn(16L),
                                        abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    cuboid = .vc2_triple_integrate(f, R$xlim, function(z) R$ylim[1], function(z) R$ylim[2],
                                   function(v) R$zlim[1], function(v) R$zlim[2], order = "zyx",
                                   n_outer = nn(8L), n_middle = nn(8L), n_inner = nn(8L),
                                   abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    solid = .vc3_solid_integral(f, R, nn, q),
    solid_limits = .vc2_triple_integrate(f, R$outer_lim, R$mid_lo, R$mid_hi,
      function(v) R$in_lo(v[1], v[2]), function(v) R$in_hi(v[1], v[2]),
      order = paste(R$order, collapse = ""), n_outer = nn(8L), n_middle = nn(8L), n_inner = nn(8L),
      abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    solid_cylindrical = .vc2_cylindrical_integrate(
      f, R$base$theta, R$base$r_inner, R$base$r_outer,
      function(v) R$bottom(v[2], v[1]), function(v) R$top(v[2], v[1]),
      n_outer = nn(8L), n_middle = nn(8L), n_inner = nn(8L), abs_tol = q$abs_tol, rel_tol = q$rel_tol),
    solid_spherical = .vc2_spherical_integrate(
      f, R$theta, function(t) R$phi[1], function(t) R$phi[2],
      function(v) R$rho_inner(v[1], v[2]), function(v) R$rho_outer(v[1], v[2]),
      n_outer = nn(8L), n_middle = nn(16L), n_inner = nn(8L), abs_tol = q$abs_tol, rel_tol = q$rel_tol))
  sign <- c("\u222b", "\u222c", "\u222d")[R$dim]
  dmeasure <- c(paste0("d", x$vars[1]), "dA", "dV")[R$dim]
  label <- paste0(sign, " ", x$symbol, " ", dmeasure)
  jac <- switch(R$kind,
    region_polar = "dA = r dr d\u03b8",
    solid_cylindrical = "dV = r dz dr d\u03b8",
    solid_spherical = "dV = \u03c1\u00b2 sen(\u03c6) d\u03c1 d\u03c6 d\u03b8",
    solid = if (R$base$kind == "region_polar") "dV = r dz dr d\u03b8" else NULL,
    NULL)
  if (!is.null(jac) && .vc3_lang() == "en") jac <- sub("sen", "sin", jac)
  steps <- c(x$history %||% .vc3_define_step(x),
             paste0(.vc3_txt("Regi\u00f3n: ", "Region: "), format(R)),
             if (!is.null(jac)) paste0(.vc3_txt("Cambio de variables: ", "Change of variables: "), jac),
             if (R$kind == "solid_limits") paste0(.vc3_txt("Orden de integraci\u00f3n: ", "Order of integration: "),
                                                  .vc3_order_iterated(R, x$symbol)),
             paste0(label, " = ", format(signif(res$estimate, 7))))
  method <- if (R$kind == "interval") (method %||% "adaptive") else "nested"
  r <- .vc3_value_result("integral", label, x, res$estimate, isTRUE(res$tolerance_met), method, res,
                         steps, error = res$error_estimate, region_text = format(R))
  r$domain <- R
  r
}

.vc3_integral_compare <- function(x, R, methods, ctl) {
  q <- .vc3_quad_args(ctl)
  res <- .vc2_integral_compare(function(z) x$fn(stats::setNames(z, x$vars)), R$xlim, methods = methods,
                               n = ctl$n %||% 32L, abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  tab <- res$table
  label <- paste0("\u222b ", x$symbol, " d", x$vars[1])
  steps <- c(x$history %||% .vc3_define_step(x), paste0(.vc3_txt("Regi\u00f3n: ", "Region: "), format(R)),
             paste0(.vc3_txt("Se comparan los m\u00e9todos: ", "Compare the methods: "),
                    paste(methods, collapse = ", ")))
  .vc3_value_result("integral", label, x, tab, TRUE, "engine", res, steps, table = tab,
                    region_text = format(R))
}

.vc3_solid_integral <- function(f, R, nn, q) {
  b <- R$base
  top <- R$top; bottom <- R$bottom
  args <- list(n_outer = nn(8L), n_middle = nn(8L), n_inner = nn(8L),
               abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  switch(b$kind,
    rectangle = do.call(.vc2_triple_integrate, c(list(f, b$xlim, function(z) b$ylim[1],
      function(z) b$ylim[2], function(v) bottom(v[1], v[2]), function(v) top(v[1], v[2]),
      order = "zyx"), args)),
    region_x = do.call(.vc2_triple_integrate, c(list(f, b$xlim, b$lower, b$upper,
      function(v) bottom(v[1], v[2]), function(v) top(v[1], v[2]), order = "zyx"), args)),
    region_y = do.call(.vc2_triple_integrate, c(list(f, b$ylim, b$left, b$right,
      function(v) bottom(v[2], v[1]), function(v) top(v[2], v[1]), order = "zxy"), args)),
    region_polar = do.call(.vc2_cylindrical_integrate, c(list(f, b$theta, b$r_inner, b$r_outer,
      function(v) bottom(v[2] * cos(v[1]), v[2] * sin(v[1])),
      function(v) top(v[2] * cos(v[1]), v[2] * sin(v[1]))), args)))
}

# ---- surfaces ------------------------------------------------------------------

.vc3_surface_jacobian <- function(s) {
  if (is.null(s$exact)) return(s$derivatives$jacobian)
  sym <- .vc3_sym_stack(list(.vc3_sym_d(s$exact, 1L), .vc3_sym_d(s$exact, 2L)))
  if (is.null(sym)) return(s$derivatives$jacobian)
  f <- .vc3_sym_fn(sym)
  function(p) matrix(f(p), 3L, 2L)
}

.vc3_surface_scalar <- function(x, S, ctl) {
  if (x$n != 3L) {
    .vc3_stop("Para integrar sobre una superficie, %s debe ser un campo de (x, y, z).",
              "To integrate over a surface, %s must be a field of (x, y, z).", x$symbol)
  }
  q <- .vc3_quad_args(ctl)
  n <- ctl$n %||% 16L
  res <- .vc2_surface_integral(function(p) S$fn(p), S$u_range, S$v_range,
                               f = function(v) x$fn(stats::setNames(v, x$vars)), type = "scalar",
                               jacobian = .vc3_surface_jacobian(S), h = ctl$h,
                               n_outer = n, n_inner = n, abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  label <- paste0("\u222c_S ", x$symbol, " dS")
  steps <- c(x$history %||% .vc3_define_step(x),
             paste0(.vc3_txt("Superficie: ", "Surface: "), .vc3_surface_text(S)),
             "dS = |s_u \u00d7 s_v| du dv",
             paste0(label, " = ", format(signif(res$estimate, 7))))
  r <- .vc3_value_result("integral", label, x, res$estimate, isTRUE(res$integral$tolerance_met),
                         "nested", res, steps, error = res$integral$error_estimate,
                         region_text = .vc3_surface_text(S))
  r$surface <- S
  r
}

.vc3_surface_text <- function(S) {
  args <- if (S$input == "vector") "p" else paste(S$vars, collapse = ", ")
  if (!is.null(S$rule)) return(S$rule)
  paste0("s(", args, ") = ", .vc3_body_text(S$f) %||% .vc3_txt("<funci\u00f3n>", "<function>"), ", ",
         format(S$domain$region, plain = TRUE))
}

#' @rdname vc_integrals
#' @export
vc_flux <- function(field, surface, orientation = c("forward", "reverse"), control = NULL, ...) {
  F <- .vc3_as_field(field)
  .vc3_require(F, "vc_vector_field", "vc_flux()")
  if (!inherits(surface, "vc_surface")) {
    .vc3_stop("'surface' debe crearse con vc_surface().", "'surface' must be created with vc_surface().")
  }
  if (F$n != 3L || !identical(F$m, 3L)) {
    .vc3_stop("El flujo necesita un campo de R^3 en R^3.", "Flux needs a field from R^3 to R^3.")
  }
  orientation <- match.arg(orientation)
  ctl <- .vc3_control(control)
  q <- .vc3_quad_args(ctl)
  n <- ctl$n %||% 8L
  res <- .vc2_surface_integral(function(p) surface$fn(p), surface$u_range, surface$v_range,
                               f = function(v) F$fn(stats::setNames(v, F$vars)), type = "flux",
                               jacobian = .vc3_surface_jacobian(surface), orientation = orientation,
                               h = ctl$h, n_outer = n, n_inner = n,
                               abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  label <- paste0("\u222c_S ", F$symbol, " \u00b7 n dS")
  normal <- if (orientation == "forward") "n dS = (s_u \u00d7 s_v) du dv" else "n dS = (s_v \u00d7 s_u) du dv"
  steps <- c(F$history %||% .vc3_define_step(F),
             paste0(.vc3_txt("Superficie: ", "Surface: "), .vc3_surface_text(surface)),
             normal, paste0(label, " = ", format(signif(res$estimate, 7))))
  r <- .vc3_value_result("flux", label, F, res$estimate, isTRUE(res$integral$tolerance_met), "nested",
                    res, steps, error = res$integral$error_estimate,
                    region_text = .vc3_surface_text(surface))
  r$surface <- surface
  r
}

# ---- line integrals ------------------------------------------------------------

#' @rdname vc_integrals
#' @export
vc_line_integral <- function(field, along, control = NULL, ...) {
  F <- .vc3_as_field(field)
  .vc3_require(F, c("vc_scalar_field", "vc_vector_field"), "vc_line_integral()")
  C <- along
  if (!inherits(C, "vc_curve")) {
    .vc3_stop("'along' debe ser una curva creada con vc_curve() o vc_boundary().",
              "'along' must be a curve created with vc_curve() or vc_boundary().")
  }
  if (any(!is.finite(C$t_range))) {
    .vc3_stop("La curva necesita un intervalo finito t_range.", "The curve needs a finite t_range.")
  }
  if (is.na(C$m) || C$m != F$n) {
    .vc3_stop("La curva est\u00e1 en R^%s pero %s tiene %d variables.",
              "The curve lies in R^%s but %s has %d variables.", format(C$m), F$symbol, F$n)
  }
  work <- inherits(F, "vc_vector_field")
  if (work && !identical(F$m, F$n)) {
    .vc3_stop("Para el trabajo, %s debe tener tantas componentes como variables.",
              "For work, %s must have as many components as variables.", F$symbol)
  }
  ctl <- .vc3_control(control)
  q <- .vc3_quad_args(ctl)
  ts <- seq(C$t_range[1], C$t_range[2], length.out = 9)
  for (t in ts) {
    p <- stats::setNames(as.double(C$fn(t)), F$vars)
    if (!isTRUE(.vc3_in_domain(F, p))) {
      .vc3_stop("La curva sale del dominio de %s en %s.", "The curve leaves the domain of %s at %s.",
                F$symbol, .vc3_format_point(p))
    }
  }
  d1 <- .vc3_curve_derivs(C)$d1
  f <- function(v) F$fn(stats::setNames(v, F$vars))
  pieces <- if (is.null(C$breaks)) list(C$t_range) else
    lapply(seq_len(length(C$breaks) - 1L), function(i) C$breaks[i:(i + 1L)])
  results <- lapply(pieces, function(iv) {
    .vc2_line_integral(f, function(t) C$fn(t), iv, type = if (work) "work" else "scalar",
                       velocity = d1, h = ctl$h, method = "adaptive",
                       abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  })
  value <- sum(vapply(results, `[[`, numeric(1), "estimate"))
  ok <- all(vapply(results, function(r) isTRUE(r$integral$tolerance_met), logical(1)))
  err <- sum(vapply(results, function(r) r$integral$error_estimate %||% NA_real_, numeric(1)))
  r <- C$symbol
  label <- if (work) paste0("\u222b_C ", F$symbol, " \u00b7 dr") else paste0("\u222b_C ", F$symbol, " ds")
  integrand <- if (work) paste0(F$symbol, "(", r, "(t)) \u00b7 ", r, "\u2032(t)") else
    paste0(F$symbol, "(", r, "(t)) |", r, "\u2032(t)|")
  steps <- c(F$history %||% .vc3_define_step(F),
             paste0(.vc3_txt("Curva: ", "Curve: "), C$label %||% .vc3_rule_text_curve(C),
                    ", t ", .vc3_txt("en ", "in "), .vc3_lim(C$t_range)),
             if (length(pieces) > 1L) paste0(.vc3_txt("Se integra por tramos: ", "Integrated piece by piece: "),
                                             paste(format(signif(vapply(results, `[[`, numeric(1), "estimate"), 6)),
                                                   collapse = " + ")),
             paste0(label, " = \u222b ", integrand, " dt = ", format(signif(value, 7))))
  r <- .vc3_value_result("line_integral", label, F, value, ok, "adaptive",
                         if (length(results) == 1L) results[[1]] else list(pieces = results, note = NULL),
                         steps, error = err, region_text = C$label)
  r$curve <- C
  r
}

.vc3_rule_text_curve <- function(C) {
  if (!is.null(C$history)) return(.vc3_rule_text(C))
  paste0(C$symbol, "(", C$vars, ") = ", .vc3_body_text(C$f) %||% .vc3_txt("<funci\u00f3n>", "<function>"))
}
