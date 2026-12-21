#' Geometry of curves
#'
#' * `vc_arc_length(x)`: length \eqn{\int_a^b |r'(t)|\,dt} over `t_range`.
#' * `vc_curvature(x)`: \eqn{\kappa(t) = |r' \times r''| / |r'|^3}.
#' * `vc_torsion(x)`: \eqn{\tau(t) = (r' \times r'') \cdot r''' / |r' \times r''|^2}.
#' * `vc_frenet(x, at)`: unit tangent \eqn{T}, principal normal \eqn{N} and
#'   binormal \eqn{B}, as the rows of a matrix.
#' * `vc_norm(x)` on a curve or vector field gives the scalar field
#'   \eqn{|r(t)|} or \eqn{|F|}, so that `vc_norm(vc_derivative(r))` is the
#'   speed and its `vc_integral()` the length, step by step.
#'
#' Plane curves are treated as curves in the plane \eqn{z = 0}, so their
#' torsion is zero. When the curve is one expression, such as
#' `\(t) c(cos(t), sin(t), t)`, its derivatives are exact; otherwise the 2.0
#' engine approximates them. Without `at`, `vc_curvature()` and `vc_torsion()`
#' return a scalar field of `t`.
#'
#' @inheritParams vc_differential
#' @param x A [vc_curve()] (or, for `vc_norm()`, also a vector field).
#' @return A [vc_result], or a scalar field of `t`.
#' @examples
#' helix <- vc_curve(\(t) c(cos(t), sin(t), t), t_range = c(0, 2 * pi))
#' vc_arc_length(helix)                 # 2 * sqrt(2) * pi
#' helix |> vc_curvature(at = 1)        # 1/2
#' helix |> vc_torsion(at = 1)          # 1/2
#' helix |> vc_frenet(at = 0)
#' helix |> vc_derivative() |> vc_norm() |> vc_integral()
#' @name vc_curves
NULL

# Exact derivative functions of a curve (or NULL), from its expression or
# from the derivatives supplied by the user.
.vc3_curve_derivs <- function(x) {
  out <- list(d1 = NULL, d2 = NULL, d3 = NULL)
  sym <- x$exact
  for (k in 1:3) {
    if (!is.null(sym)) sym <- .vc3_sym_d(sym, 1L)
    nm <- paste0("d", k)
    if (!is.null(sym)) {
      out[[nm]] <- local({ f <- .vc3_sym_fn(sym); function(t) f(t) })
    } else if (!is.null(x$derivatives[[nm]])) {
      out[[nm]] <- x$derivatives[[nm]]
    }
  }
  out
}

.vc3_curve3 <- function(f, m) {
  if (is.null(f)) return(NULL)
  force(f)
  if (identical(m, 2L)) function(t) c(f(t), 0) else function(t) f(t)
}

.vc3_require_curve <- function(x, op) {
  if (!inherits(x, "vc_curve")) {
    .vc3_stop("%s necesita una curva creada con vc_curve().",
              "%s needs a curve created with vc_curve().", op)
  }
  if (is.na(x$m) || !x$m %in% 2:3) {
    .vc3_stop("%s se aplica a curvas en el plano o en el espacio.",
              "%s applies to curves in the plane or in space.", op)
  }
}

.vc3_curve_engine_args <- function(x) {
  d <- .vc3_curve_derivs(x)
  list(curve = .vc3_curve3(function(t) x$fn(t), x$m), d1 = .vc3_curve3(d$d1, x$m),
       d2 = .vc3_curve3(d$d2, x$m), d3 = .vc3_curve3(d$d3, x$m),
       exact = !is.null(d$d1) && !is.null(d$d2))
}

#' @rdname vc_curves
#' @export
vc_arc_length <- function(x, control = NULL, ...) {
  .vc3_require_curve(x, "vc_arc_length()")
  ctl <- .vc3_control(control)
  if (any(!is.finite(x$t_range))) {
    .vc3_stop("La longitud necesita un intervalo finito: vc_curve(r, t_range = c(a, b)).",
              "Arc length needs a finite interval: vc_curve(r, t_range = c(a, b)).")
  }
  a <- .vc3_curve_engine_args(x)
  inner <- if (is.null(x$breaks)) NULL else x$breaks[-c(1L, length(x$breaks))]
  res <- .vc2_curve_length(a$curve, x$t_range, velocity = a$d1, h = ctl$h,
                           breaks = if (length(inner)) inner else NULL, method = "adaptive",
                           abs_tol = ctl$tol %||% 1e-8, rel_tol = ctl$rel_tol %||% 1e-8)
  speed <- vc_norm(vc_derivative(x))
  steps <- c(vc_steps(speed)$description,
             paste0("L = \u222b ", .vc3_speed_text(x), " dt ", .vc3_txt("en ", "over "),
                    .vc3_lim(x$t_range), " = ", format(signif(res$estimate, 7))))
  .vc3_value_result("arc_length", .vc3_txt("Longitud de arco", "Arc length"), x, res$estimate,
                    isTRUE(res$integral$tolerance_met), "adaptive", res, steps,
                    error = res$integral$error_estimate,
                    region_text = paste0("t ", .vc3_txt("en ", "in "), .vc3_lim(x$t_range)))
}

.vc3_speed_text <- function(x) paste0("|", x$symbol, "\u2032(", x$vars, ")|")

.vc3_curve_scalar <- function(x, at, ctl, op, label, formula, pick) {
  .vc3_require_curve(x, paste0("vc_", op, "()"))
  a <- .vc3_curve_engine_args(x)
  pointwise <- function(p) {
    t <- unname(p[[1]])
    ct <- .vc2_curvature_torsion(a$curve, t, velocity = a$d1, acceleration = a$d2,
                                 jerk = a$d3, h = ctl$h)
    v <- pick(ct)
    list(value = v$value, reliable = identical(v$status, "ok"),
         method = if (a$exact) "formula" else "central", raw = ct)
  }
  step <- paste0(label, "(", x$vars, ") = ", formula)
  .vc3_apply(x, at, ctl, op, label, pointwise, "vc_scalar_field", NULL, 1L, step = step)
}

#' @rdname vc_curves
#' @export
vc_curvature <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  r <- x$symbol
  .vc3_curve_scalar(x, at, ctl, "curvature", "\u03ba",
                    paste0("|", r, "\u2032 \u00d7 ", r, "\u2033| / |", r, "\u2032|\u00b3"),
                    function(ct) list(value = ct$curvature, status = ct$curvature_status))
}

#' @rdname vc_curves
#' @export
vc_torsion <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  r <- x$symbol
  .vc3_curve_scalar(x, at, ctl, "torsion", "\u03c4",
                    paste0("(", r, "\u2032 \u00d7 ", r, "\u2033) \u00b7 ", r, "\u2034 / |", r,
                           "\u2032 \u00d7 ", r, "\u2033|\u00b2"),
                    function(ct) list(value = ct$torsion, status = ct$torsion_status))
}

#' @rdname vc_curves
#' @export
vc_frenet <- function(x, at, control = NULL, ...) {
  .vc3_require_curve(x, "vc_frenet()")
  if (missing(at)) {
    .vc3_stop("vc_frenet() necesita 'at', el valor de t.", "vc_frenet() needs 'at', the value of t.")
  }
  ctl <- .vc3_control(control)
  a <- .vc3_curve_engine_args(x)
  pointwise <- function(p) {
    fr <- .vc2_frenet_frame(a$curve, unname(p[[1]]), velocity = a$d1, acceleration = a$d2, h = ctl$h)
    M <- rbind(fr$tangent, fr$normal, fr$binormal)
    list(value = as.vector(M), reliable = identical(fr$status, "ok") && all(is.finite(M)),
         method = if (a$exact) "formula" else "central", raw = fr)
  }
  r <- x$symbol
  step <- paste0("T = ", r, "\u2032/|", r, "\u2032|,  B = (", r, "\u2032 \u00d7 ", r, "\u2033)/|",
                 r, "\u2032 \u00d7 ", r, "\u2033|,  N = B \u00d7 T")
  dims <- list(d = c(3L, 3L), names = list(c("T", "N", "B"), c("x", "y", "z")))
  .vc3_apply(x, at, ctl, "frenet", .vc3_txt("Triedro de Frenet", "Frenet frame"), pointwise,
             "vc_matrix_field", NULL, 9L, dims = dims, step = step)
}

#' @export
vc_norm.vc_object <- function(u, ...) {
  x <- u
  if (!inherits(x, c("vc_curve", "vc_vector_field"))) {
    .vc3_stop("vc_norm() se aplica a vectores, curvas y campos vectoriales.",
              "vc_norm() applies to vectors, curves and vector fields.")
  }
  sym <- NULL
  if (!is.null(x$exact)) {
    sq <- lapply(x$exact$exprs, function(e) call("^", e, 2))
    e <- .vc3_sym_clean(call("sqrt", Reduce(function(a, b) call("+", a, b), sq)))
    sym <- list(exprs = list(e), vars = x$exact$vars, env = x$exact$env)
  }
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    list(value = .vc_norm(as.double(x$fn(p))), reliable = TRUE, method = "evaluation", raw = NULL)
  }
  args <- paste(x$vars, collapse = ", ")
  label <- paste0("|", x$symbol, "|")
  step <- if (is.null(sym)) paste0(label, "(", args, ") = |", x$symbol, "(", args, ")|") else NULL
  .vc3_apply(x, NULL, vc_control(), "norm", label, pointwise, "vc_scalar_field", sym, 1L,
             step = step)
}
