#' Limits, secants, Taylor polynomials and linearization
#'
#' Operations of differential calculus on scalar fields, mostly of one
#' variable (\eqn{n = 1}):
#'
#' * `vc_limit(f, at, side)`: numerical probe of
#'   \eqn{\lim_{x \to a} f(x)} from the left, the right or both sides.
#' * `vc_secant(f, at, h)`: slope of the secant through \eqn{a} and \eqn{a + h}.
#'   With several values of `h` it shows how the slopes approach the derivative.
#' * `vc_taylor(f, at, order)`: Taylor polynomial of order 1 (tangent line or
#'   plane) or 2, returned as a new scalar field that can be evaluated,
#'   differentiated or plotted. `vc_tangent_plane()` is the order-1 case for
#'   \eqn{n = 2}.
#' * `vc_linearize(f, at, dx)`: compares the differential
#'   \eqn{df = \nabla f(a) \cdot dx} with the actual change
#'   \eqn{\Delta f = f(a + dx) - f(a)}.
#'
#' These are numerical explorations: a stable probe does not prove that a
#' limit exists, as the `summary()` of each result recalls.
#'
#' @inheritParams vc_differential
#' @param side `"both"`, `"left"` or `"right"`.
#' @param h Step or steps for the secant.
#' @param dx Increment of the variables.
#' @param order Order of the polynomial: 1 or 2 for several variables; in
#'   one variable up to 10 when the derivatives are exact, else up to 3.
#' @return A [vc_result], or for `vc_taylor()` a `vc_scalar_field`.
#' @examples
#' vc_limit(\(x) sin(x) / x, at = 0)
#' vc_secant(\(x) x^2, at = 1, h = 0.5)
#' vc_secant(\(x) x^2, at = 1, h = 2^-(1:6))
#' p <- vc_taylor(\(x) exp(x), at = 0, order = 2)
#' p
#' vc_evaluate(p, 0.1)
#' vc_tangent_plane(\(x, y) x^2 + y^2, at = c(1, 2))
#' vc_linearize(\(x, y) x^2 * y, at = c(1, 2), dx = c(0.1, -0.1))
#' @name vc_calculus1
NULL

.vc3_field1 <- function(x, op) {
  x <- .vc3_as_field(x)
  if (!inherits(x, "vc_scalar_field") || x$n != 1L) {
    .vc3_stop("%s se aplica a campos escalares de una variable, como \\(x) x^2.",
              "%s applies to scalar fields of one variable, such as \\(x) x^2.", op)
  }
  x
}

.vc3_f1 <- function(x) function(z) x$fn(stats::setNames(z, x$vars))

.vc3_scalar_at <- function(at, name = "at") {
  if (!is.numeric(at) || length(at) != 1L || !is.finite(at)) {
    .vc3_stop("'%s' debe ser un n\u00famero finito.", "'%s' must be a finite number.", name)
  }
  as.double(at)
}

#' @rdname vc_calculus1
#' @export
vc_limit <- function(x, at, side = c("both", "left", "right"), control = NULL, ...) {
  x <- .vc3_field1(x, "vc_limit()")
  a <- .vc3_scalar_at(at)
  side <- match.arg(side)
  ctl <- .vc3_control(control)
  res <- .vc2_limit(.vc3_f1(x), a, side = side, h = ctl$h,
                    atol = ctl$tol %||% 1e-6, rtol = ctl$rel_tol %||% 1e-4)
  arrow <- switch(side, both = "", left = "\u207b", right = "\u207a")
  label <- paste0("lim ", x$vars, "\u2192", .vc3_num(a), arrow, " ", x$symbol, "(", x$vars, ")")
  tab <- res$samples
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Se eval\u00faa ", "Evaluate "), x$symbol,
                    .vc3_txt(" en puntos cada vez m\u00e1s cercanos a ", " at points closer and closer to "),
                    .vc3_num(a)),
             if (!is.null(res$left$estimate)) paste0(.vc3_txt("Por la izquierda: ", "From the left: "),
                                                     format(signif(res$left$estimate, 7))),
             if (!is.null(res$right$estimate)) paste0(.vc3_txt("Por la derecha: ", "From the right: "),
                                                      format(signif(res$right$estimate, 7))),
             paste0(label, " \u2248 ", format(signif(res$estimate, 7))))
  .vc3_value_result("limit", label, x, res$estimate, is.finite(res$estimate) &&
                      grepl("compatible", res$status), "engine", res, steps, status = res$status)
}

#' @rdname vc_calculus1
#' @export
vc_secant <- function(x, at, h, control = NULL, ...) {
  x <- .vc3_field1(x, "vc_secant()")
  a <- .vc3_scalar_at(at)
  if (!is.numeric(h) || !length(h) || any(!is.finite(h)) || any(h == 0)) {
    .vc3_stop("'h' debe ser uno o varios n\u00fameros finitos distintos de cero.",
              "'h' must be one or more finite nonzero numbers.")
  }
  f1 <- .vc3_f1(x)
  exact <- .vc3_sym_d(x$exact, 1L)
  dref <- if (is.null(exact)) NULL else .vc3_sym_fn(exact)(a)
  if (length(h) == 1L) {
    res <- .vc2_secant(f1, a, a + h)
    label <- .vc3_txt("Pendiente de la secante", "Secant slope")
    steps <- c(.vc3_define_step(x),
               paste0("m = (", x$symbol, "(", .vc3_num(a + h), ") - ", x$symbol, "(", .vc3_num(a), ")) / ",
                      format(signif(h, 6)), " = ", format(signif(res$slope, 7))))
    return(.vc3_value_result("secant", label, x, res$slope, TRUE, "evaluation", res, steps,
                             region_text = paste0(x$vars, " = ", .vc3_num(a), " \u2192 ",
                                                  .vc3_num(a + h))))
  }
  if (any(h < 0) && any(h > 0)) {
    .vc3_stop("Use pasos 'h' todos positivos (por la derecha) o todos negativos (por la izquierda).",
              "Use steps 'h' that are all positive (from the right) or all negative (from the left).")
  }
  method <- if (all(h > 0)) "forward" else "backward"
  res <- .vc2_secant_convergence(f1, a, steps = abs(h), method = method, h = .vc3_ctl_h(control))
  tab <- res$table
  if (!is.null(dref)) tab$derivative <- dref
  last <- tab$slope[nrow(tab)]
  label <- .vc3_txt("Secantes que se acercan a la tangente", "Secants approaching the tangent")
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Pendientes para h = ", "Slopes for h = "),
                    paste(format(signif(h, 3)), collapse = ", ")),
             paste0(.vc3_txt("\u00daltima pendiente: ", "Last slope: "), format(signif(last, 7))),
             if (!is.null(dref)) paste0(x$symbol, "\u2032(", .vc3_num(a), ") = ", format(signif(dref, 7))))
  .vc3_value_result("secant", label, x, last, TRUE, "evaluation", res, steps, table = tab)
}

.vc3_ctl_h <- function(control) if (is.null(control)) NULL else .vc3_control(control)$h

# Show a coefficient as a fraction p/q when it is one (to rounding error), so
# that exact Taylor polynomials read like the textbook: 1/6 * x^3.
.vc3_rational <- function(v) {
  if (!is.finite(v) || v == round(v)) return(v)
  for (q in c(2:12, 16L, 20L, 24L, 30L, 32L, 36L, 40L, 48L, 60L, 64L, 72L, 120L, 128L, 240L, 360L,
              720L, 1440L, 5040L, 40320L, 362880L, 3628800L)) {
    p <- round(v * q)
    if (abs(v * q - p) <= 1e-9 * max(1, abs(v * q))) return(call("/", p, as.numeric(q)))
  }
  v
}

.vc3_poly_term <- function(coef, factors, exact = FALSE) {
  coef <- signif(coef, 15)
  k <- if (exact) .vc3_rational(coef) else coef
  if (!length(factors)) return(k)
  body <- Reduce(function(a, b) call("*", a, b), factors)
  if (coef == 1) body else call("*", k, body)
}

.vc3_shift <- function(var, a) {
  if (a == 0) as.name(var) else call("(", call("-", as.name(var), signif(a, 15)))
}

#' @rdname vc_calculus1
#' @export
vc_taylor <- function(x, at, order = 2L, control = NULL, ...) {
  x <- .vc3_as_field(x)
  .vc3_require(x, "vc_scalar_field", "vc_taylor()")
  max_order <- if (x$n > 1L) 2L else if (!is.null(x$exact)) 10L else 3L
  if (length(order) != 1L || !order %in% seq_len(max_order)) {
    .vc3_stop("'order' debe ser un entero entre 1 y %d para este campo.",
              "'order' must be an integer from 1 to %d for this field.", max_order)
  }
  order <- as.integer(order)
  pts <- .vc3_points(at, x$vars)
  if (!pts$single) .vc3_stop("'at' debe ser un solo punto.", "'at' must be a single point.")
  a <- stats::setNames(pts$points[1, ], x$vars)
  f0 <- vc_evaluate(x, a)
  g <- vc_gradient(x, at = a, control = control)
  reliable <- all(g$reliable)
  grad <- as.double(vc_value(g))
  ex <- !is.null(x$exact)
  terms <- list(.vc3_poly_term(f0, list(), ex))
  shifts <- lapply(seq_len(x$n), function(i) .vc3_shift(x$vars[i], a[[i]]))
  for (i in seq_len(x$n)) if (grad[i] != 0) terms[[length(terms) + 1L]] <- .vc3_poly_term(grad[i], shifts[i], ex)
  methods <- g$methods
  if (order >= 2L) {
    H <- vc_hessian(x, at = a, control = control)
    reliable <- reliable && all(H$reliable)
    methods <- c(methods, H$methods)
    M <- vc_value(H)
    for (i in seq_len(x$n)) for (j in i:x$n) {
      cij <- if (i == j) M[i, i] / 2 else M[i, j]
      if (cij == 0) next
      fac <- if (i == j) list(call("^", shifts[[i]], 2)) else shifts[c(i, j)]
      terms[[length(terms) + 1L]] <- .vc3_poly_term(cij, fac, ex)
    }
  }
  if (order > 2L) {
    d <- x$exact
    for (k in seq_len(order)) {
      if (!is.null(d)) d <- .vc3_sym_d(d, 1L)
      if (k < 3L) next
      ck <- if (!is.null(d)) .vc3_sym_fn(d)(a) else vc_value(vc_derivative(x, at = a, order = 3L,
                                                                           control = control))
      if (is.null(d)) methods <- c(methods, "central")
      ck <- as.double(ck) / factorial(k)
      if (ck != 0) terms[[length(terms) + 1L]] <- .vc3_poly_term(ck, list(call("^", shifts[[1]], as.numeric(k))), ex)
    }
  }
  e <- .vc3_sym_clean(Reduce(function(p, q) call("+", p, q), terms))
  sym <- list(exprs = list(e), vars = x$vars, env = baseenv())
  label <- paste0("T", order, "_", x$symbol)
  fn <- .vc3_sym_fn(sym)
  what <- if (order == 1L) {
    if (x$n == 1L) .vc3_txt("recta tangente", "tangent line") else if (x$n == 2L)
      .vc3_txt("plano tangente", "tangent plane") else .vc3_txt("aproximaci\u00f3n lineal", "linear approximation")
  } else .vc3_txt(paste("polinomio de Taylor de orden", order), paste("Taylor polynomial of order", order))
  history <- c(x$history %||% .vc3_define_step(x),
               utils::tail(g$steps, 1L),
               if (order >= 2L) .vc3_txt("Se eval\u00faa la hessiana en el punto", "Evaluate the Hessian at the point"),
               paste0(label, "(", paste(x$vars, collapse = ", "), ") = ", .vc3_sym_text(sym)))
  structure(list(f = NULL, fn = function(p) fn(p), n = x$n, m = 1L, vars = x$vars,
                 input = "coordinates", domain = NULL, exact = sym, derivatives = list(),
                 symbol = label, history = history, parent = x, operation = "taylor",
                 center = a, order = as.integer(order), reliable = reliable,
                 methods = unique(methods), what = what),
            class = c("vc_taylor", "vc_scalar_field", "vc_object"))
}

#' @export
print.vc_taylor <- function(x, ...) {
  cat(.vc3_txt("Aproximaci\u00f3n: ", "Approximation: "), x$what, .vc3_txt(" de ", " of "),
      x$parent$symbol, .vc3_txt(" en ", " at "), .vc3_format_point(x$center), "\n", sep = "")
  cat("  ", x$symbol, "(", paste(x$vars, collapse = ", "), ") = ", .vc3_sym_text(x$exact), "\n", sep = "")
  cat("  ", .vc3_txt("derivadas: ", "derivatives: "),
      paste(vapply(x$methods, .vc3_method_text, character(1)), collapse = "; "), "\n", sep = "")
  if (!isTRUE(x$reliable)) {
    cat("  \u26a0 ", .vc3_txt("alguna comprobaci\u00f3n num\u00e9rica no pas\u00f3",
                              "some numerical check did not pass"), "\n", sep = "")
  }
  invisible(x)
}

#' @rdname vc_calculus1
#' @export
vc_tangent_plane <- function(x, at, control = NULL, ...) {
  x <- .vc3_as_field(x)
  .vc3_require(x, "vc_scalar_field", "vc_tangent_plane()")
  if (x$n != 2L) {
    .vc3_stop("El plano tangente es para campos de dos variables; use vc_taylor(order = 1).",
              "The tangent plane is for fields of two variables; use vc_taylor(order = 1).")
  }
  vc_taylor(x, at = at, order = 1L, control = control)
}

#' @rdname vc_calculus1
#' @export
vc_linearize <- function(x, at, dx, control = NULL, ...) {
  x <- .vc3_as_field(x)
  .vc3_require(x, "vc_scalar_field", "vc_linearize()")
  pts <- .vc3_points(at, x$vars)
  if (!pts$single) .vc3_stop("'at' debe ser un solo punto.", "'at' must be a single point.")
  a <- stats::setNames(pts$points[1, ], x$vars)
  if (missing(dx)) {
    .vc3_stop("Indique el incremento 'dx' (por ejemplo dx = c(0.1, -0.1)); para el plano tangente use vc_taylor(order = 1).",
              "Give the increment 'dx' (for example dx = c(0.1, -0.1)); for the tangent plane use vc_taylor(order = 1).")
  }
  dx <- .vc3_vec(dx, "dx")
  if (length(dx) != x$n) .vc3_stop("'dx' debe tener %d componentes.", "'dx' must have %d components.", x$n)
  g <- vc_gradient(x, at = a, control = control)
  grad <- as.double(vc_value(g))
  f0 <- vc_evaluate(x, a)
  f1 <- vc_evaluate(x, a + as.double(dx))
  df <- sum(grad * dx)
  value <- c(df = df, delta_f = f1 - f0, difference = (f1 - f0) - df)
  steps <- c(x$history %||% .vc3_define_step(x), utils::tail(g$steps, 1L),
             paste0("df = \u2207", x$symbol, " \u00b7 dx = ", format(signif(df, 7))),
             paste0("\u0394", x$symbol, " = ", x$symbol, "(a + dx) - ", x$symbol, "(a) = ",
                    format(signif(f1 - f0, 7))),
             paste0("\u0394", x$symbol, " - df = ", format(signif(value[[3]], 3))))
  .vc3_value_result("linearize", .vc3_txt("Diferencial y cambio real", "Differential and actual change"),
                    x, value, all(g$reliable), g$methods[1], g$raw[[1]], steps,
                    region_text = paste0("a = ", .vc3_format_point(a), ", dx = ",
                                         .vc3_format_value(as.double(dx))))
}
