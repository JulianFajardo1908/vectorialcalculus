#' Surfaces from graphs, revolutions and rulings
#'
#' * `vc_graph_surface(f, region)`: the graph \eqn{z = f(x, y)} over a
#'   rectangle, a type I or II region or a polar region, as a [vc_surface()]
#'   whose normal \eqn{s_u \times s_v} points up.
#' * `vc_revolve(f, interval, axis, at)`: revolves the plane region between
#'   \eqn{y = f(x)} and \eqn{y = g(x)} (by default \eqn{g = 0}, the
#'   \eqn{x}-axis) around the horizontal line \eqn{y = at} (`axis = "x"`) or
#'   the vertical line \eqn{x = at} (`axis = "y"`). The result is the surface
#'   swept by the graph of `f`, and also remembers the solid:
#'   `vc_measure()` gives its volume (washers or shells) and
#'   `vc_surface_area()` the area of the swept surface.
#' * `vc_ruled_surface(curve, direction, s_range)`: the cylinder
#'   \eqn{s(t, v) = r(t) + v\,d} through a curve along a fixed direction.
#' * `vc_surface_area(x)`: area \eqn{\iint |s_u \times s_v|\,du\,dv} of any
#'   surface.
#'
#' Every result is a surface, so it works with [vc_integral()] (\eqn{dS}),
#' [vc_flux()] and the plots.
#'
#' @inheritParams vc_differential
#' @param f A scalar field (two variables for `vc_graph_surface()`, one for
#'   `vc_revolve()`) or a plain function.
#' @param region A 2D region of [vc_regions].
#' @param interval Two numbers \eqn{a < b}, or a [vc_interval()].
#' @param axis `"x"` (horizontal axis \eqn{y = at}) or `"y"` (vertical axis
#'   \eqn{x = at}).
#' @param at Position of the axis.
#' @param inner Lower boundary \eqn{g} of the revolved region (a function or a
#'   number); `NULL` means \eqn{g = 0}.
#' @param curve A [vc_curve()] with finite `t_range`.
#' @param direction Direction of the rulings (a vector of length 3).
#' @param s_range Range of the ruling parameter.
#' @param x A [vc_surface()].
#' @return A [vc_surface()], or a [vc_result] for `vc_surface_area()`.
#' @examples
#' paraboloid <- vc_graph_surface(\(x, y) x^2 + y^2, vc_region_polar(c(0, 2 * pi), 0, 1))
#' vc_surface_area(paraboloid)             # pi * (5 * sqrt(5) - 1) / 6
#'
#' cone <- vc_revolve(\(x) x, c(0, 1))
#' vc_measure(cone)                        # pi / 3
#' vc_surface_area(cone)                   # pi * sqrt(2)
#' vc_measure(vc_revolve(\(x) x^2, c(0, 1), axis = "y"))   # shells: pi / 2
#'
#' helix <- vc_curve(\(t) c(cos(t), sin(t), 0), c(0, 2 * pi))
#' vc_ruled_surface(helix, direction = c(0, 0, 1), s_range = c(0, 2)) |> vc_surface_area()
#' @name vc_surfaces
NULL

# Central differences for the tangent vectors s_u and s_v of a derived surface
# (a 3 x 2 matrix). One fixed step per direction keeps surface integrals fast;
# the truncation error is of order h^2 times the third derivatives, far below
# the quadrature error.
.vc3_surface_fd <- function(fn) {
  force(fn)
  function(p) {
    p <- as.double(p)
    vapply(1:2, function(k) {
      h <- 6e-6 * max(1, abs(p[k]))
      e <- c(0, 0); e[k] <- h
      (as.double(fn(p + e)) - as.double(fn(p - e))) / (2 * h)
    }, numeric(3))
  }
}

.vc3_new_surface <- function(fun, u_range, v_range, rule, extra = list(), cls = NULL) {
  s <- vc_surface(fun, u_range, v_range, input = "coordinates")
  s$exact <- NULL
  s$derivatives <- list(jacobian = .vc3_surface_fd(s$fn))
  s$rule <- rule
  for (nm in names(extra)) s[[nm]] <- extra[[nm]]
  class(s) <- c(cls, class(s))
  s
}

#' @rdname vc_surfaces
#' @export
vc_graph_surface <- function(f, region) {
  x <- .vc3_as_field(f)
  .vc3_require(x, "vc_scalar_field", "vc_graph_surface()")
  if (x$n != 2L || !inherits(region, "vc_region") || region$dim != 2L) {
    .vc3_stop("vc_graph_surface() necesita un campo de dos variables y una regi\u00f3n plana.",
              "vc_graph_surface() needs a field of two variables and a plane region.")
  }
  g <- function(a, b) x$fn(stats::setNames(c(a, b), x$vars))
  v1 <- x$vars[1]; v2 <- x$vars[2]
  rule <- paste0("(", v1, ", ", v2, ", ", x$symbol, "(", v1, ", ", v2, ")), (", v1, ", ", v2, ") \u2208 ",
                 format(region, plain = TRUE))
  R <- region
  s <- switch(R$kind,
    rectangle = .vc3_new_surface(function(u, v) c(u, v, g(u, v)), .vc3_range(R$xlim, "xlim"),
                                 .vc3_range(R$ylim, "ylim"), rule),
    region_x = .vc3_new_surface(function(u, v) {
      y <- R$lower(u) + v * (R$upper(u) - R$lower(u))
      c(u, y, g(u, y))
    }, R$xlim, c(0, 1), rule),
    # u in [0, 1] runs from the left to the right boundary and v over y, so
    # that s_u x s_v points up, as for the other regions.
    region_y = .vc3_new_surface(function(u, v) {
      xx <- R$left(v) + u * (R$right(v) - R$left(v))
      c(xx, v, g(xx, v))
    }, c(0, 1), R$ylim, rule),
    region_polar = .vc3_new_surface(function(u, v) {
      r <- R$r_inner(v) + u * (R$r_outer(v) - R$r_inner(v))
      c(r * cos(v), r * sin(v), g(r * cos(v), r * sin(v)))
    }, c(0, 1), R$theta, rule),
    .vc3_stop("Regi\u00f3n no admitida.", "Unsupported region."))
  s$graph <- list(field = x, region = R)
  s
}

.vc3_fun1 <- function(g, what) {
  if (is.null(g)) return(function(t) 0)
  if (is.numeric(g) && length(g) == 1L && is.finite(g)) return(local({ k <- g; function(t) k }))
  G <- .vc3_as_field(g)
  if (!inherits(G, "vc_scalar_field") || G$n != 1L) {
    .vc3_stop("'%s' debe ser un n\u00famero o una funci\u00f3n de una variable.",
              "'%s' must be a number or a function of one variable.", what)
  }
  function(t) G$fn(t)
}

#' @rdname vc_surfaces
#' @export
vc_revolve <- function(f, interval, axis = c("x", "y"), at = 0, inner = NULL) {
  x <- .vc3_field1(f, "vc_revolve()")
  axis <- match.arg(axis)
  lim <- .vc3_range(if (inherits(interval, "vc_interval")) interval$xlim else interval, "interval")
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) .vc3_stop("'at' debe ser un n\u00famero.", "'at' must be a number.")
  f1 <- .vc3_f1(x)
  g1 <- .vc3_fun1(inner, "inner")
  v <- x$vars
  if (axis == "x") {
    fun <- function(u, v) { h <- f1(u) - at; c(u, at + h * cos(v), h * sin(v)) }
    rule <- paste0(.vc3_txt("gr\u00e1fica de ", "graph of "), x$symbol, " ", .vc3_txt("girada alrededor de y = ",
                   "revolved around y = "), .vc3_num(at))
  } else {
    fun <- function(u, v) { h <- u - at; c(at + h * cos(v), f1(u), h * sin(v)) }
    rule <- paste0(.vc3_txt("gr\u00e1fica de ", "graph of "), x$symbol, " ", .vc3_txt("girada alrededor de x = ",
                   "revolved around x = "), .vc3_num(at))
  }
  .vc3_new_surface(fun, lim, c(0, 2 * pi), rule,
                   extra = list(revolution = list(field = x, f = f1, g = g1, inner = inner, interval = lim,
                                                  axis = axis, at = at)),
                   cls = "vc_revolution")
}

#' @export
vc_measure.vc_revolution <- function(region, control = NULL, ...) {
  rv <- region$revolution
  q <- .vc3_quad_args(.vc3_control(control))
  res <- .vc2_revolution(rv$f, rv$interval, g = rv$g, variable = "x",
                         axis = if (rv$axis == "x") "horizontal" else "vertical", axis_at = rv$at,
                         abs_tol = q$abs_tol, rel_tol = q$rel_tol)
  x <- rv$field
  shells <- identical(res$method, "shells")
  formula <- if (shells) {
    paste0("V = \u222b 2\u03c0 |", x$vars, " - ", .vc3_num(rv$at), "| |", x$symbol, "(", x$vars, ") - g(",
           x$vars, ")| d", x$vars)
  } else {
    paste0("V = \u222b \u03c0 (R(", x$vars, ")\u00b2 - r(", x$vars, ")\u00b2) d", x$vars)
  }
  steps <- c(x$history %||% .vc3_define_step(x),
             paste0(.vc3_txt("Regi\u00f3n entre ", "Region between "), x$symbol, " ",
                    .vc3_txt("y g en ", "and g on "), .vc3_lim(rv$interval)),
             paste0(.vc3_txt("M\u00e9todo: ", "Method: "), if (shells) .vc3_txt("capas cil\u00edndricas", "cylindrical shells")
                    else .vc3_txt("arandelas (discos)", "washers (disks)")),
             formula,
             paste0("V = ", format(signif(res$estimate, 7))))
  r <- .vc3_value_result("volume", .vc3_txt("Volumen del s\u00f3lido de revoluci\u00f3n",
                                             "Volume of the solid of revolution"),
                         x, res$estimate, isTRUE(res$integral$tolerance_met %||% TRUE), "adaptive", res, steps,
                         error = res$integral$error_estimate, region_text = region$rule)
  r$inner_fn <- rv$g
  r
}

#' @rdname vc_surfaces
#' @export
vc_ruled_surface <- function(curve, direction, s_range = c(0, 1)) {
  .vc3_require_curve(curve, "vc_ruled_surface()")
  if (any(!is.finite(curve$t_range))) {
    .vc3_stop("La curva necesita un intervalo finito.", "The curve needs a finite interval.")
  }
  d <- .vc3_vec(direction, "direction")
  if (length(d) != 3L || all(d == 0)) {
    .vc3_stop("'direction' debe ser un vector no nulo de R^3.", "'direction' must be a nonzero vector of R^3.")
  }
  r3 <- .vc3_curve3(function(t) curve$fn(t), curve$m)
  rule <- paste0("r(t) + v (", paste(vapply(d, .vc3_num, character(1)), collapse = ", "), ")")
  .vc3_new_surface(function(u, v) r3(u) + v * d, curve$t_range, .vc3_range(s_range, "s_range"), rule,
                   extra = list(curve = curve, direction = d))
}

#' @rdname vc_surfaces
#' @export
vc_surface_area <- function(x, control = NULL, ...) {
  if (!inherits(x, "vc_surface")) {
    .vc3_stop("vc_surface_area() necesita una superficie (vc_surface(), vc_graph_surface(), vc_revolve()).",
              "vc_surface_area() needs a surface (vc_surface(), vc_graph_surface(), vc_revolve()).")
  }
  if (inherits(x, "vc_revolution") && x$revolution$axis == "x") {
    rv <- x$revolution
    fx <- rv$field
    q <- .vc3_quad_args(.vc3_control(control))
    d <- .vc3_sym_d(fx$exact, 1L)
    df <- if (is.null(d)) NULL else local({ g <- .vc3_sym_fn(d); function(z) g(z) })
    res <- .vc2_surface_area(rv$f, rv$interval, axis_at = rv$at, df = df, abs_tol = q$abs_tol,
                             rel_tol = q$rel_tol)
    steps <- c(fx$history %||% .vc3_define_step(fx),
               if (!is.null(d)) paste0(fx$symbol, "\u2032(", fx$vars, ") = ", .vc3_sym_text(d)),
               paste0("S = \u222b 2\u03c0 |", fx$symbol, "(", fx$vars, ") - ", .vc3_num(rv$at), "| \u221a(1 + ",
                      fx$symbol, "\u2032(", fx$vars, ")\u00b2) d", fx$vars, ", ", fx$vars, " \u2208 ",
                      .vc3_lim(rv$interval)),
               paste0("S = ", format(signif(res$estimate, 7))))
    return(.vc3_value_result("surface_area", .vc3_txt("\u00c1rea de la superficie de revoluci\u00f3n",
                                                      "Area of the surface of revolution"),
                             fx, res$estimate, TRUE, if (is.null(df)) "adaptive" else "formula", res, steps,
                             region_text = x$rule))
  }
  one <- vc_scalar_field(function(x, y, z) 1)
  r <- vc_integral(one, x, control = control)
  r$operation <- "surface_area"
  r$label <- .vc3_txt("\u00c1rea de la superficie", "Surface area")
  r$steps <- c(paste0(.vc3_txt("Superficie: ", "Surface: "), x$rule %||% "s(u, v)"),
               "S = \u222c |s_u \u00d7 s_v| du dv",
               paste0("S = ", format(signif(vc_value(r), 7))))
  class(r) <- c("vc_surface_area", "vc_result")
  r
}
