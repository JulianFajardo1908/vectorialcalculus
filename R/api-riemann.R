#' Riemann sums and accumulation functions
#'
#' * `vc_riemann(f, region, n, method)`: Riemann sum of a scalar field over an
#'   interval (one variable) or a rectangle or type I region (two variables).
#'   With several values of `n` it returns a refinement table that shows the
#'   sums approaching the integral.
#' * `vc_accumulate(f, from)`: accumulation function
#'   \eqn{A(x) = \int_{a}^{x} f(s)\,ds}. Without `at` it is a new scalar field;
#'   with `at` it also checks the fundamental theorem of calculus,
#'   \eqn{A'(x) = f(x)}.
#'
#' @inheritParams vc_differential
#' @param f A scalar field or a function.
#' @param region [vc_interval()], [vc_rectangle()] or [vc_region_x()].
#' @param n Number of subintervals (in two variables, per side). Several
#'   values give a refinement table.
#' @param method Sample point: `"midpoint"`, `"left"` or `"right"` in one
#'   variable; `"midpoint"`, `"lower_left"`, `"upper_right"`, `"sample_min"`,
#'   `"sample_max"` or `"sample_mean"` in two.
#' @param from Lower limit \eqn{a} of the accumulation function.
#' @return A [vc_result], or for `vc_accumulate()` without `at` a scalar field.
#' @examples
#' vc_riemann(\(x) x^2, vc_interval(0, 1), n = 4)
#' vc_riemann(\(x) x^2, vc_interval(0, 1), n = c(4, 8, 16, 32))
#' vc_riemann(\(x, y) x * y, vc_rectangle(c(0, 1), c(0, 1)), n = 4)
#' A <- vc_accumulate(\(x) x^2, from = 0)
#' vc_evaluate(A, 3)                    # 9
#' vc_accumulate(\(x) x^2, from = 0, at = 1)
#' @name vc_riemann_sums
NULL

#' @rdname vc_riemann_sums
#' @export
vc_riemann <- function(f, region, n = 10L, method = "midpoint", control = NULL, ...) {
  x <- .vc3_as_field(f)
  .vc3_require(x, "vc_scalar_field", "vc_riemann()")
  if (!is.numeric(n) || !length(n) || any(n < 1) || any(n != round(n))) {
    .vc3_stop("'n' debe ser uno o varios enteros positivos.", "'n' must be one or more positive integers.")
  }
  n <- as.integer(n)
  if (!inherits(region, c("vc_interval", "vc_rectangle", "vc_region_x")) || region$dim != x$n) {
    .vc3_stop("vc_riemann() usa vc_interval() en una variable y vc_rectangle() o vc_region_x() en dos.",
              "vc_riemann() uses vc_interval() for one variable and vc_rectangle() or vc_region_x() for two.")
  }
  sign <- if (x$n == 1L) "\u03a3" else "\u03a3\u03a3"
  exact <- tryCatch(suppressWarnings(vc_value(vc_integral(x, region, control = control))),
                    error = function(e) NULL)
  if (x$n == 1L) {
    lim <- .vc3_range(region$xlim, "region")
    method <- match.arg(method, c("midpoint", "left", "right"))
    f1 <- .vc3_f1(x)
    if (length(n) == 1L) {
      res <- .vc2_riemann(f1, lim, n = n, method = method)
      tab <- res$table
      value <- res$estimate
    } else {
      res <- .vc2_riemann_convergence(f1, lim, n_values = n, method = method, reference = exact)
      tab <- res$table
      value <- utils::tail(tab$estimate, 1L)
    }
  } else {
    method <- match.arg(method, c("midpoint", "lower_left", "upper_right", "sample_min",
                                  "sample_max", "sample_mean"))
    fv <- function(v) x$fn(stats::setNames(v, x$vars))
    if (region$kind == "rectangle") {
      xlim <- .vc3_range(region$xlim, "xlim"); ylim <- .vc3_range(region$ylim, "ylim")
      lower <- upper <- NULL
    } else {
      xlim <- region$xlim
      s <- seq(xlim[1], xlim[2], length.out = 201)
      ylim <- range(c(vapply(s, region$lower, numeric(1)), vapply(s, region$upper, numeric(1))))
      if (diff(ylim) == 0) ylim <- ylim + c(-0.5, 0.5)
      lower <- region$lower; upper <- region$upper
    }
    if (length(n) == 1L) {
      res <- .vc2_riemann2d(fv, xlim, ylim, nx = n, ny = n, method = method, lower = lower, upper = upper)
      tab <- res$table[, intersect(c("x_left", "x_right", "y_bottom", "y_top", "sample_x", "sample_y",
                                     "value", "contribution"), names(res$table)), drop = FALSE]
      value <- res$estimate
    } else {
      res <- .vc2_riemann2d_convergence(fv, xlim, ylim, n_values = n, method = method,
                                        lower = lower, upper = upper, reference = exact)
      tab <- res$table
      value <- utils::tail(tab$estimate, 1L)
    }
  }
  label <- paste0(.vc3_txt("Suma de Riemann ", "Riemann sum "), sign, " ", x$symbol, " (", method, ")")
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Regi\u00f3n: ", "Region: "), format(region)),
             paste0(.vc3_txt("Particiones: n = ", "Partitions: n = "), paste(n, collapse = ", ")),
             paste0(label, " = ", format(signif(value, 7))),
             if (!is.null(exact)) paste0(.vc3_txt("Integral (referencia): ", "Integral (reference): "),
                                         format(signif(exact, 7))))
  r <- .vc3_value_result("riemann", label, x, value, TRUE, "evaluation", res, steps, table = tab,
                         region_text = format(region))
  r$reference <- exact
  r$n <- n
  r$region <- region
  r$rule <- method
  if (x$n == 2L) r$grid <- list(xlim = xlim, ylim = ylim, lower = lower, upper = upper)
  r
}

#' @rdname vc_riemann_sums
#' @export
vc_accumulate <- function(f, from = 0, at = NULL, control = NULL, ...) {
  x <- .vc3_field1(f, "vc_accumulate()")
  a <- .vc3_scalar_at(from, "from")
  ctl <- .vc3_control(control)
  f1 <- .vc3_f1(x)
  q <- .vc3_quad_args(ctl)
  label <- paste0("A(", x$vars, ")")
  def <- paste0(label, " = \u222b_", .vc3_num(a), "^", x$vars, " ", x$symbol, "(s) ds")
  if (is.null(at)) {
    fn <- function(p) .vc2_accumulation(f1, unname(p[[1]]), lower = a, abs_tol = q$abs_tol,
                                        rel_tol = q$rel_tol)$table$estimate[1]
    history <- c(x$history %||% .vc3_define_step(x), def)
    return(structure(list(f = NULL, fn = fn, n = 1L, m = 1L, vars = x$vars, input = "coordinates",
                          domain = x$domain, exact = NULL, derivatives = list(), symbol = "A",
                          history = history, parent = x, operation = "accumulate", rule = def),
                     class = c("vc_scalar_field", "vc_object")))
  }
  pts <- .vc3_points(at, x$vars)$points[, 1]
  res <- .vc2_fundamental(f1, pts, lower = a, abs_tol = q$abs_tol, rel_tol = q$rel_tol, h = ctl$h)
  tb <- res$table
  acc <- .vc2_accumulation(f1, tb$x, lower = a, abs_tol = q$abs_tol, rel_tol = q$rel_tol)$table$estimate
  tab <- data.frame(x = tb$x, A = acc, dA = tb$estimate, f = tb$value, agreement = tb$agreement)
  names(tab)[1] <- x$vars
  value <- if (nrow(tab) == 1L) c(A = tab$A, dA = tab$dA, f = tab$f) else tab
  steps <- c(x$history %||% .vc3_define_step(x), def,
             .vc3_txt("Teorema fundamental: A\u2032(x) = f(x)", "Fundamental theorem: A\u2032(x) = f(x)"),
             sprintf("%s = %s: A = %s, A\u2032 = %s, %s = %s", x$vars, format(signif(tab[[1]], 6)),
                     format(signif(tab$A, 7)), format(signif(tab$dA, 7)), x$symbol, format(signif(tab$f, 7))))
  .vc3_value_result("accumulate", .vc3_txt("Funci\u00f3n de acumulaci\u00f3n", "Accumulation function"),
                    x, value, all(tb$agreement), "adaptive", res, steps,
                    table = if (nrow(tab) > 1L) tab else NULL, status = tb$status[1])
}
