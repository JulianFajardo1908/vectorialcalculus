#' Roots, critical points, concavity and constrained extrema
#'
#' * `vc_newton(x, at)`: Newton's method from the starting point `at`, for an
#'   equation \eqn{f(x) = 0} (scalar field of one variable) or a square
#'   system \eqn{F(p) = 0} (vector field with \eqn{n = m}). The steps list
#'   every iteration.
#' * `vc_critical_points(f, region)`: finds and classifies critical points in
#'   an interval (one variable) or a box (several variables).
#' * `vc_concavity(f, region)`: intervals where \eqn{f''} is positive or
#'   negative and candidate inflection points.
#' * `vc_lagrange(f, g, at)`: checks a candidate for an extremum of `f`
#'   subject to \eqn{g = 0} and gives the multipliers.
#' * `vc_related_rates(g, at, rates)`: on a relation \eqn{g = 0}, solves the
#'   unknown rate (marked `NA`) from the known ones by the chain rule.
#'
#' Classifying with second derivatives needs the function to be twice
#' continuously differentiable (\eqn{C^2}). That is a hypothesis, not
#' something a computer can check. `assume_c2 = NULL` takes it as given when
#' the function is a single expression differentiable with [stats::D()] (as
#' in a textbook exercise) and not otherwise; set it to `TRUE` or `FALSE` to
#' state it yourself. Without it, candidates are reported as inconclusive.
#'
#' @inheritParams vc_differential
#' @param x,f A scalar field (or, for `vc_newton()`, also a vector field).
#' @param region An interval (one variable) or a bounded rectangle or box.
#' @param g Constraint: a scalar field, or a vector field for several
#'   constraints, with the same variables as `f`. For `vc_related_rates()`, the
#'   relation \eqn{g = 0}.
#' @param rates Rates of change of each variable, with `NA` for the unknown one.
#' @param assume_c2,assume_differentiable Smoothness hypothesis; see Details.
#' @return A [vc_result].
#' @examples
#' vc_newton(\(x) x^2 - 2, at = 1)
#' vc_critical_points(\(x) x^3 - 3 * x, vc_interval(-2, 2))
#' vc_concavity(\(x) x^3, vc_interval(-1, 1))
#' vc_critical_points(\(x, y) x^2 - y^2, vc_rectangle(c(-1, 1), c(-1, 1)))
#' vc_lagrange(\(x, y) x + y, \(x, y) x^2 + y^2 - 2, at = c(1, 1))
#' # A ladder of length 5: x^2 + y^2 = 25, x' = 2 when x = 3, y = 4
#' vc_related_rates(\(x, y) x^2 + y^2 - 25, at = c(3, 4), rates = c(2, NA))
#' @name vc_optimization
NULL

.vc3_assume <- function(flag, ...) {
  if (!is.null(flag)) {
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) {
      .vc3_stop("La hip\u00f3tesis de suavidad debe ser NULL, TRUE o FALSE.",
                "The smoothness hypothesis must be NULL, TRUE or FALSE.")
    }
    return(flag)
  }
  all(vapply(list(...), function(o) !is.null(o$exact), logical(1)))
}

.vc3_assume_step <- function(flag) {
  if (flag) .vc3_txt("Hip\u00f3tesis: la funci\u00f3n es C\u00b2 (se usa el criterio de la segunda derivada)",
                     "Hypothesis: the function is C\u00b2 (second derivative test used)")
  else .vc3_txt("Sin hip\u00f3tesis C\u00b2: la clasificaci\u00f3n queda inconclusa",
                "No C\u00b2 hypothesis: classification stays inconclusive")
}

#' @rdname vc_optimization
#' @export
vc_newton <- function(x, at, control = NULL, ...) {
  if (missing(at)) {
    .vc3_stop("Falta 'at': el punto inicial de Newton.", "Missing 'at': the starting point for Newton.")
  }
  x <- .vc3_as_field(x)
  ctl <- .vc3_control(control)
  tol <- ctl$tol %||% 1e-8
  if (inherits(x, "vc_scalar_field")) {
    if (x$n != 1L) {
      .vc3_stop("Para varias variables, escriba el sistema como campo vectorial F(p) = 0.",
                "For several variables, write the system as a vector field F(p) = 0.")
    }
    a <- .vc3_scalar_at(at)
    d <- .vc3_sym_d(x$exact, 1L)
    df <- if (is.null(d)) NULL else local({ g <- .vc3_sym_fn(d); function(z) g(z) })
    res <- .vc2_newton(.vc3_f1(x), a, df = df, h = ctl$h, f_tol = tol, x_tol = tol)
    it <- res$iterations
    steps <- c(.vc3_define_step(x),
               if (!is.null(d)) paste0(x$symbol, "\u2032(", x$vars, ") = ", .vc3_sym_text(d)),
               paste0(x$vars, "\u2099\u208a\u2081 = ", x$vars, "\u2099 - ", x$symbol, "(", x$vars,
                      "\u2099) / ", x$symbol, "\u2032(", x$vars, "\u2099)"),
               sprintf("%s%d = %s,  %s = %s", x$vars, it$n, format(signif(it$x, 10)), x$symbol,
                       format(signif(it$fx, 3))))
    label <- paste0(.vc3_txt("Ra\u00edz de ", "Root of "), x$symbol, " (Newton)")
    return(.vc3_value_result("newton", label, x, res$estimate, isTRUE(res$converged),
                             if (is.null(df)) "central" else "symbolic", res, steps, status = res$status,
                             table = it))
  }
  .vc3_square(x, "vc_newton()")
  pts <- .vc3_points(at, x$vars)
  a <- pts$points[1, ]
  J <- .vc3_jacobian_sym(x)
  jac <- if (is.null(J)) NULL else local({ g <- .vc3_sym_fn(J); n <- x$n; function(p) matrix(g(p), n, n) })
  res <- .vc2_newton_system(function(v) x$fn(stats::setNames(v, x$vars)), a, jacobian = jac,
                            h = ctl$h, f_tol = tol, x_tol = tol)
  P <- res$points
  steps <- c(.vc3_define_step(x),
             paste0("p\u2099\u208a\u2081 = p\u2099 - J", x$symbol, "(p\u2099)\u207b\u00b9 ", x$symbol, "(p\u2099)"),
             vapply(seq_len(nrow(P)), function(i) {
               paste0("p", i - 1L, " = ", .vc3_format_point(stats::setNames(P[i, ], x$vars)))
             }, character(1)))
  est <- stats::setNames(res$estimate, x$vars)
  .vc3_value_result("newton", paste0(.vc3_txt("Soluci\u00f3n de ", "Solution of "), x$symbol, " = 0 (Newton)"),
                    x, est, isTRUE(res$converged), if (is.null(jac)) "central" else "symbolic", res, steps,
                    status = res$status, table = res$iterations)
}

#' @rdname vc_optimization
#' @export
vc_critical_points <- function(f, region, assume_c2 = NULL, control = NULL, ...) {
  x <- .vc3_as_field(f)
  .vc3_require(x, "vc_scalar_field", "vc_critical_points()")
  if (!inherits(region, "vc_region") || region$dim != x$n) {
    .vc3_stop("'region' debe ser una regi\u00f3n de dimensi\u00f3n %d (vc_interval(), vc_rectangle() o vc_cuboid()).",
              "'region' must be a region of dimension %d (vc_interval(), vc_rectangle() or vc_cuboid()).", x$n)
  }
  ctl <- .vc3_control(control)
  c2 <- .vc3_assume(assume_c2, x)
  if (x$n == 1L) {
    lim <- .vc3_range(region$xlim, "region")
    res <- .vc2_critical_points(.vc3_f1(x), lim, h = ctl$h)
    tab <- res$points
    if (!c2 && nrow(tab)) tab$classification <- "inconclusive"
    names(tab)[names(tab) == "x"] <- x$vars
    steps <- c(.vc3_define_step(x),
               paste0(.vc3_txt("Se buscan ceros de ", "Search for zeros of "), x$symbol, "\u2032 ",
                      .vc3_txt("en ", "in "), .vc3_lim(lim)),
               .vc3_assume_step(c2),
               paste0(.vc3_txt("Candidatos: ", "Candidates: "), nrow(tab)))
    return(.vc3_value_result("critical_points", paste0(.vc3_txt("Puntos cr\u00edticos de ", "Critical points of "),
                                                       x$symbol), x, tab, TRUE, "engine", res, steps,
                             status = res$status, table = tab, region_text = format(region)))
  }
  if (!region$kind %in% c("rectangle", "cuboid")) {
    .vc3_stop("En varias variables, la b\u00fasqueda se hace en un rect\u00e1ngulo o una caja.",
              "With several variables, the search runs on a rectangle or a box.")
  }
  lims <- region[c("xlim", "ylim", "zlim")[seq_len(x$n)]]
  if (any(!is.finite(unlist(lims)))) .vc3_stop("La regi\u00f3n debe ser acotada.", "The region must be bounded.")
  k <- if (x$n == 2L) 5L else 3L
  grids <- lapply(lims, function(l) l[1] + (seq_len(k) - 0.5) / k * diff(l))
  starts <- as.matrix(expand.grid(grids))
  colnames(starts) <- x$vars
  exact <- .vc3_exact_stationary(x, starts, c2)
  if (!is.null(exact)) {
    res <- exact$raw
    tab <- exact$table
    method <- "symbolic"
  } else {
    res <- suppressWarnings(.vc2_stationary_points(function(v) x$fn(stats::setNames(v, x$vars)), starts,
                                                   assume_c2 = c2, h = ctl$h, warn = FALSE))
    P <- res$points
    tab <- if (length(P)) cbind(as.data.frame(matrix(P, ncol = x$n, dimnames = list(NULL, x$vars))),
                                res$table[, c("value", "classification")]) else
      data.frame(matrix(numeric(), 0, x$n, dimnames = list(NULL, x$vars)), value = numeric(),
                 classification = character())
    method <- "engine"
  }
  if (nrow(tab)) tab <- tab[vc_contains(region, as.matrix(tab[x$vars])), , drop = FALSE]
  rownames(tab) <- NULL
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Se busca \u2207", "Search for \u2207"), x$symbol, " = 0 ",
                    .vc3_txt("desde ", "from "), nrow(starts), .vc3_txt(" puntos iniciales en ", " starting points in "),
                    format(region)),
             .vc3_assume_step(c2),
             if (method == "symbolic") .vc3_txt("Newton sobre el gradiente exacto desde cada punto inicial",
                                                "Newton's method on the exact gradient from each starting point"),
             .vc3_txt("Se clasifica con los valores propios de la hessiana",
                      "Classify with the eigenvalues of the Hessian"),
             paste0(.vc3_txt("Candidatos: ", "Candidates: "), nrow(tab)))
  .vc3_value_result("critical_points", paste0(.vc3_txt("Puntos cr\u00edticos de ", "Critical points of "), x$symbol),
                    x, tab, TRUE, method, res, steps, table = tab, region_text = format(region))
}

# For a single-expression field: solve grad f = 0 with the 2.0 Newton system
# solver using the exact gradient and Hessian, then classify with the exact
# Hessian (only under the C2 hypothesis). NULL when it does not apply.
.vc3_exact_stationary <- function(x, starts, c2) {
  if (is.null(x$exact)) return(NULL)
  G <- .vc3_sym_stack(lapply(seq_len(x$n), function(j) .vc3_sym_d(x$exact, j)))
  if (is.null(G)) return(NULL)
  H <- .vc3_sym_stack(lapply(seq_len(x$n), function(j) .vc3_sym_d(G, j)))
  if (is.null(H)) return(NULL)
  gf <- .vc3_sym_fn(G); hf <- .vc3_sym_fn(H); n <- x$n
  runs <- lapply(seq_len(nrow(starts)), function(i) {
    tryCatch(suppressWarnings(.vc2_newton_system(function(v) gf(v), starts[i, ],
                                                 jacobian = function(v) matrix(hf(v), n, n),
                                                 f_tol = 1e-12, x_tol = 1e-12)),
             error = function(e) NULL)
  })
  ok <- vapply(runs, function(r) !is.null(r) && isTRUE(r$converged), logical(1))
  P <- do.call(rbind, lapply(runs[ok], function(r) as.double(r$estimate)))
  if (is.null(P)) P <- matrix(numeric(), 0, n)
  keep <- matrix(numeric(), 0, n)
  for (i in seq_len(nrow(P))) {
    if (!nrow(keep) || all(apply(keep, 1, function(q) max(abs(q - P[i, ])) > 1e-6 * max(1, abs(q))))) {
      keep <- rbind(keep, P[i, ])
    }
  }
  keep[abs(keep) < 1e-12] <- 0
  cls <- vapply(seq_len(nrow(keep)), function(i) {
    if (!c2) return("inconclusive")
    e <- eigen(matrix(hf(keep[i, ]), n, n), symmetric = TRUE, only.values = TRUE)$values
    tol <- 1e-9 * max(1, abs(e))
    if (all(e > tol)) "minimum" else if (all(e < -tol)) "maximum" else
      if (any(e > tol) && any(e < -tol)) "saddle" else "inconclusive"
  }, character(1))
  tab <- data.frame(matrix(keep, ncol = n, dimnames = list(NULL, x$vars)),
                    value = vapply(seq_len(nrow(keep)), function(i) x$fn(stats::setNames(keep[i, ], x$vars)), numeric(1)),
                    classification = cls)
  list(table = tab, raw = list(type = "exact_stationary_points", runs = runs, starts = starts))
}

#' @rdname vc_optimization
#' @export
vc_concavity <- function(f, region, control = NULL, ...) {
  x <- .vc3_field1(f, "vc_concavity()")
  if (!inherits(region, "vc_interval")) {
    .vc3_stop("'region' debe ser un intervalo: vc_interval(a, b).", "'region' must be an interval: vc_interval(a, b).")
  }
  lim <- .vc3_range(region$xlim, "region")
  ctl <- .vc3_control(control)
  res <- .vc2_concavity(.vc3_f1(x), lim, h = ctl$h)
  tab <- res$regions
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Se estudia el signo de ", "Study the sign of "), x$symbol, "\u2033 ",
                    .vc3_txt("en ", "on "), .vc3_lim(lim)),
             paste0(.vc3_txt("Puntos de inflexi\u00f3n candidatos: ", "Candidate inflection points: "),
                    if (nrow(res$inflections)) paste(format(signif(res$inflections$x, 6)), collapse = ", ") else "-"))
  r <- .vc3_value_result("concavity", paste0(.vc3_txt("Concavidad de ", "Concavity of "), x$symbol), x,
                         tab, TRUE, "engine", res, steps, status = res$status, table = tab,
                         region_text = format(region))
  r$inflections <- res$inflections
  r
}

.vc3_constraint_fn <- function(g, vars) {
  G <- .vc3_as_field(g)
  if (G$n != length(vars)) {
    .vc3_stop("La restricci\u00f3n debe tener las mismas %d variables que f.",
              "The constraint must have the same %d variables as f.", length(vars))
  }
  list(field = G, fn = function(v) G$fn(stats::setNames(v, G$vars)))
}

# Exact Hessians of one expression at a point.
.vc3_sym_hessian_at <- function(sym, a) {
  n <- length(sym$vars)
  H <- matrix(0, n, n)
  for (i in seq_len(n)) {
    di <- .vc3_sym_d(sym, i)
    for (j in i:n) H[i, j] <- H[j, i] <- as.double(.vc3_sym_fn(.vc3_sym_d(di, j))(a))
  }
  H
}

# When f and g are single expressions, the 2.0 engine's numerical Hessians can
# fail its roundoff checks even for polynomials. Redo the reduced second
# derivative test with exact Hessians (same rule as the engine:
# L = f - sum(lambda_i g_i), eigenvalues of Z' H_L Z on the tangent space).
# Returns the updated engine result, or NULL when the exact test does not apply.
.vc3_lagrange_exact <- function(res, f, g, a) {
  if (is.null(f$exact) || is.null(g$exact) || !isTRUE(res$feasible) || !isTRUE(res$stationary_evidence) ||
      !isTRUE(res$regular) || is.null(res$tangent_basis) || !length(res$tangent_basis)) return(NULL)
  HL <- .vc3_sym_hessian_at(f$exact, a)
  for (k in seq_along(g$exact$exprs)) {
    gk <- list(exprs = g$exact$exprs[k], vars = g$exact$vars, env = g$exact$env)
    HL <- HL - res$lambda[[k]] * .vc3_sym_hessian_at(gk, a)
  }
  Z <- res$tangent_basis
  e <- eigen(crossprod(Z, HL %*% Z), symmetric = TRUE, only.values = TRUE)$values
  margin <- 1e-10 * max(1, abs(e))
  cls <- if (all(e > margin)) "minimum" else if (all(e < -margin)) "maximum" else
    if (any(e > margin) && any(e < -margin)) "saddle" else "inconclusive"
  out <- res
  out$eigenvalues <- e
  out$classification <- cls
  out$reason <- if (cls == "inconclusive") "Reduced second derivative test is inconclusive." else
    "Regular equality-constrained second derivative test with exact Hessians (C2 assumed)."
  out
}

#' @rdname vc_optimization
#' @export
vc_lagrange <- function(f, g, at, assume_c2 = NULL, control = NULL, ...) {
  if (missing(at)) {
    .vc3_stop("Falta 'at': el punto candidato que se va a evaluar.", "Missing 'at': the candidate point to assess.")
  }
  x <- .vc3_as_field(f)
  .vc3_require(x, "vc_scalar_field", "vc_lagrange()")
  G <- .vc3_constraint_fn(g, x$vars)
  pts <- .vc3_points(at, x$vars)
  a <- pts$points[1, ]
  ctl <- .vc3_control(control)
  c2 <- .vc3_assume(assume_c2, x, G$field)
  res <- suppressWarnings(.vc2_lagrange(function(v) x$fn(stats::setNames(v, x$vars)), G$fn, a,
                                        assume_c2 = c2, h = ctl$h, warn = FALSE))
  ex <- if (c2) .vc3_lagrange_exact(res, x, G$field, a)
  exact_test <- !is.null(ex)
  if (exact_test) res <- ex
  value <- c(stats::setNames(res$value, x$symbol), stats::setNames(res$lambda, paste0("lambda", seq_along(res$lambda))))
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Restricci\u00f3n: ", "Constraint: "), .vc3_rule_text(G$field), " = 0"),
             paste0("\u2207", x$symbol, " = \u03bb \u2207g  \u2192  \u03bb = ",
                    paste(format(signif(res$lambda, 6)), collapse = ", ")),
             .vc3_assume_step(c2),
             if (exact_test) .vc3_txt("Hessiana reducida con derivadas exactas: ",
                                      "Reduced Hessian with exact derivatives: ") else NULL,
             if (exact_test) paste0("  ", .vc3_txt("valores propios ", "eigenvalues "),
                                    paste(format(signif(res$eigenvalues, 6)), collapse = ", ")) else NULL,
             paste0(.vc3_txt("Clasificaci\u00f3n: ", "Classification: "), res$classification,
                    if (!is.null(res$reason) && nzchar(res$reason)) paste0(" (", res$reason, ")")))
  r <- .vc3_value_result("lagrange", .vc3_txt("Multiplicadores de Lagrange", "Lagrange multipliers"), x, value,
                    isTRUE(res$feasible) && isTRUE(res$stationary_evidence), "engine", res, steps,
                    status = res$classification, region_text = paste0(.vc3_txt("en ", "at "), .vc3_format_point(
                      stats::setNames(a, x$vars))))
  r$constraint <- G
  r
}

#' @rdname vc_optimization
#' @export
vc_related_rates <- function(g, at, rates, assume_differentiable = NULL, control = NULL, ...) {
  G <- .vc3_as_field(g)
  .vc3_require(G, "vc_scalar_field", "vc_related_rates()")
  pts <- .vc3_points(at, G$vars)
  a <- pts$points[1, ]
  if (length(rates) != G$n) {
    .vc3_stop("'rates' debe tener %d valores, con NA en la tasa desconocida.",
              "'rates' must have %d values, with NA for the unknown rate.", G$n)
  }
  ctl <- .vc3_control(control)
  dflag <- .vc3_assume(assume_differentiable, G)
  res <- suppressWarnings(.vc2_related_rates(function(v) G$fn(stats::setNames(v, G$vars)), a,
                                             as.double(rates), assume_differentiable = dflag,
                                             h = ctl$h, warn = FALSE))
  rates_out <- stats::setNames(res$rates, paste0("d", G$vars, "/dt"))
  steps <- c(paste0(.vc3_txt("Relaci\u00f3n: ", "Relation: "), .vc3_rule_text(G), " = 0"),
             paste0(.vc3_txt("Regla de la cadena: ", "Chain rule: "),
                    paste0("\u2207", G$symbol, " \u00b7 (", paste(names(rates_out), collapse = ", "), ") = 0")),
             paste0(.vc3_txt("Tasas: ", "Rates: "),
                    paste(names(rates_out), "=", format(signif(rates_out, 6)), collapse = ", ")))
  .vc3_value_result("related_rates", .vc3_txt("Razones de cambio relacionadas", "Related rates"), G,
                    rates_out, identical(res$status, "solved"), "engine", res, steps, status = res$status,
                    region_text = paste0(.vc3_txt("en ", "at "), .vc3_format_point(stats::setNames(a, G$vars))))
}
