#' Conservative fields, potentials, streamlines and osculating circles
#'
#' * `vc_is_conservative(F, region)`: checks whether the curl of a 2D or 3D
#'   field vanishes on sample points of `region` (by default a grid on
#'   \eqn{[-2, 2]^n} inside the domain). A nonzero curl shows the field is not
#'   conservative. A zero curl at the samples is evidence, not a proof: the
#'   field is conservative when the curl is zero on a simply connected domain,
#'   and that hypothesis is yours to check (think of
#'   \eqn{(-y, x)/(x^2 + y^2)}).
#' * `vc_potential(F, base)`: a potential
#'   \eqn{\varphi(p) = \int_0^1 F(a + t(p - a)) \cdot (p - a)\,dt} along
#'   segments from the base point \eqn{a}. It is a new scalar field, so
#'   `vc_gradient()` checks it. Valid when the field is conservative on a
#'   star-shaped domain around \eqn{a}.
#' * `vc_streamline(F, from, t_range)`: solves \eqn{r' = F(r)},
#'   \eqn{r(t_0) = from} with fixed-step Runge-Kutta 4 and returns the
#'   trajectory as a [vc_curve()] (interpolated by splines between the steps).
#' * `vc_osculating(curve, at)`: radius \eqn{1/\kappa} and center
#'   \eqn{r + N/\kappa} of the osculating circle, which is also returned as a
#'   curve in `$circle`.
#'
#' @inheritParams vc_differential
#' @param field A vector field (or a function returning a vector).
#' @param region Optional 2D or 3D region whose sample points are checked.
#' @param base Base point \eqn{a} of the potential (default: the origin).
#' @param from Starting point of the streamline.
#' @param t_range Time interval; the first value is the starting time.
#' @param n Number of Runge-Kutta steps.
#' @param curve A [vc_curve()].
#' @return A [vc_result], a scalar field (`vc_potential()` without `at`) or a
#'   curve (`vc_streamline()`).
#' @examples
#' F <- vc_vector_field(\(x, y) c(2 * x * y, x^2))
#' vc_is_conservative(F)
#' phi <- vc_potential(F)
#' vc_evaluate(phi, c(1, 2))                  # x^2 y = 2
#' phi |> vc_gradient(at = c(1, 2))           # back to F(1, 2) = (4, 1)
#' vc_is_conservative(vc_vector_field(\(x, y) c(-y, x)))
#'
#' rot <- vc_vector_field(\(x, y) c(-y, x))
#' s <- vc_streamline(rot, from = c(1, 0), t_range = c(0, 2 * pi))
#' vc_arc_length(s)                           # 2 * pi
#'
#' helix <- vc_curve(\(t) c(cos(t), sin(t), t), c(0, 2 * pi))
#' vc_osculating(helix, at = 0)               # radius 2, center (-1, 0, 0)
#' @name vc_fields
NULL

.vc3_sample_points <- function(x, region) {
  if (!is.null(region)) {
    if (!inherits(region, "vc_region") || region$dim != x$n) {
      .vc3_stop("'region' debe ser una regi\u00f3n de dimensi\u00f3n %d.", "'region' must be a region of dimension %d.", x$n)
    }
    P <- if (region$dim == 2L) .vc3_region_grid(region, 6L) else {
      lims <- region[c("xlim", "ylim", "zlim")]
      lims <- lapply(lims, function(l) if (all(is.finite(l))) l else c(-2, 2))
      as.matrix(expand.grid(lapply(lims, function(l) seq(l[1], l[2], length.out = 5L))))
    }
    P <- P[vc_contains(region, P), , drop = FALSE]
  } else {
    g <- seq(-2, 2, length.out = if (x$n == 2L) 7L else 5L) + 0.0137
    P <- as.matrix(expand.grid(rep(list(g), x$n)))
  }
  P <- unname(as.matrix(P))
  ok <- vapply(seq_len(nrow(P)), function(i) isTRUE(tryCatch(.vc3_in_domain(x, P[i, ]), error = function(e) FALSE)),
               logical(1))
  P[ok, , drop = FALSE]
}

#' @rdname vc_fields
#' @export
vc_is_conservative <- function(field, region = NULL, control = NULL, ...) {
  x <- .vc3_as_field(field)
  .vc3_require(x, "vc_vector_field", "vc_is_conservative()")
  m <- .vc3_square(x, "vc_is_conservative()")
  if (!m %in% 2:3) {
    .vc3_stop("Se estudian campos de 2 o 3 variables.", "Fields of 2 or 3 variables are studied.")
  }
  ctl <- .vc3_control(control)
  P <- .vc3_sample_points(x, region)
  if (!nrow(P)) .vc3_stop("No hay puntos de muestra en el dominio.", "No sample points in the domain.")
  curl <- vc_curl(x, control = control)
  vals <- lapply(seq_len(nrow(P)), function(i) {
    tryCatch(as.double(curl$fn(stats::setNames(P[i, ], x$vars))), error = function(e) NA_real_)
  })
  keep <- vapply(vals, function(v) all(is.finite(v)), logical(1))
  P <- P[keep, , drop = FALSE]
  vals <- vals[keep]
  size <- vapply(vals, function(v) sqrt(sum(v^2)), numeric(1))
  scale <- max(1, vapply(seq_len(nrow(P)), function(i) {
    max(abs(x$fn(stats::setNames(P[i, ], x$vars))))
  }, numeric(1)))
  exact <- !is.null(x$exact)
  tol <- ctl$tol %||% (if (exact) 1e-10 else 1e-5) * scale
  worst <- which.max(size)
  zero <- size[worst] <= tol
  value <- zero
  status <- if (zero) "curl_zero_at_samples" else "curl_nonzero"
  label <- if (m == 2L) paste0("\u2202Q/\u2202", x$vars[1], " - \u2202P/\u2202", x$vars[2]) else
    paste0("\u2207\u00d7", x$symbol)
  steps <- c(.vc3_define_step(x),
             paste0(.vc3_txt("Rotacional: ", "Curl: "), label,
                    if (!is.null(curl$exact)) paste0(" = ", .vc3_sym_text(curl$exact))),
             paste0(.vc3_txt("Se eval\u00faa en ", "Evaluated at "), nrow(P),
                    .vc3_txt(" puntos; m\u00e1ximo |rot| = ", " points; largest |curl| = "),
                    format(signif(size[worst], 3)), .vc3_txt(" en ", " at "),
                    .vc3_format_point(stats::setNames(P[worst, ], x$vars))),
             if (zero) .vc3_txt("El rotacional es cero en las muestras. Si el dominio es simplemente conexo, el campo es conservativo (hip\u00f3tesis que no se comprueba aqu\u00ed).",
                                "The curl is zero at the samples. If the domain is simply connected, the field is conservative (a hypothesis not checked here).")
             else .vc3_txt("El rotacional no es cero: el campo no es conservativo.",
                           "The curl is not zero: the field is not conservative."))
  r <- .vc3_value_result("conservative", paste0(.vc3_txt("\u00bfEs conservativo ", "Is "), x$symbol,
                                                .vc3_txt("?", " conservative?")),
                         x, value, TRUE, if (exact) "symbolic" else "central", list(points = P, curl = size),
                         steps, status = status,
                         region_text = if (!is.null(region)) format(region) else NULL)
  r$witness <- if (!zero) stats::setNames(P[worst, ], x$vars) else NULL
  r
}

#' @rdname vc_fields
#' @export
vc_potential <- function(field, base = NULL, at = NULL, control = NULL, ...) {
  x <- .vc3_as_field(field)
  .vc3_require(x, "vc_vector_field", "vc_potential()")
  .vc3_square(x, "vc_potential()")
  a <- if (is.null(base)) rep(0, x$n) else .vc3_vec(base, "base")
  if (length(a) != x$n) .vc3_stop("'base' debe tener %d coordenadas.", "'base' must have %d coordinates.", x$n)
  q <- .vc3_quad_args(.vc3_control(control))
  Fv <- function(p) as.double(x$fn(stats::setNames(p, x$vars)))
  fn <- function(p) {
    d <- as.double(p) - a
    if (all(d == 0)) return(0)
    g <- function(t) vapply(t, function(s) sum(Fv(a + s * d) * d), numeric(1))
    .vc2_integrate(g, c(0, 1), method = "adaptive", abs_tol = q$abs_tol, rel_tol = q$rel_tol)$estimate
  }
  rule <- paste0("\u03c6(p) = \u222b\u2080\u00b9 ", x$symbol, "(a + t (p - a)) \u00b7 (p - a) dt, a = ",
                 .vc3_format_point(stats::setNames(a, x$vars)))
  phi <- structure(list(f = NULL, fn = fn, n = x$n, m = 1L, vars = x$vars, input = "coordinates",
                        domain = x$domain, exact = NULL, derivatives = list(), symbol = "\u03c6",
                        history = c(.vc3_define_step(x),
                                    .vc3_txt("Hip\u00f3tesis: el campo es conservativo en un dominio estrellado alrededor de a",
                                             "Hypothesis: the field is conservative on a star-shaped domain around a"),
                                    rule),
                        parent = x, operation = "potential", rule = rule),
                   class = c("vc_scalar_field", "vc_object"))
  if (is.null(at)) return(phi)
  pts <- .vc3_points(at, x$vars)
  p <- pts$points[1, ]
  v <- fn(p)
  .vc3_value_result("potential", paste0("\u03c6", .vc3_txt(" en ", " at "), .vc3_format_point(stats::setNames(p, x$vars))),
                    phi, v, TRUE, "adaptive", NULL, c(phi$history, paste0("\u03c6 = ", format(signif(v, 7)))))
}

#' @rdname vc_fields
#' @export
vc_streamline <- function(field, from, t_range = c(0, 1), n = 200L) {
  x <- .vc3_as_field(field)
  .vc3_require(x, "vc_vector_field", "vc_streamline()")
  m <- .vc3_square(x, "vc_streamline()")
  if (!m %in% 2:3) .vc3_stop("Las l\u00edneas de flujo se trazan en 2D o 3D.", "Streamlines are traced in 2D or 3D.")
  p0 <- .vc3_vec(from, "from")
  if (length(p0) != m) .vc3_stop("'from' debe tener %d coordenadas.", "'from' must have %d coordinates.", m)
  tr <- as.double(t_range)
  if (length(tr) != 2L || any(!is.finite(tr)) || tr[1] == tr[2]) {
    .vc3_stop("'t_range' deben ser dos tiempos finitos distintos.", "'t_range' must be two different finite times.")
  }
  F3 <- function(p) {
    v <- as.double(x$fn(stats::setNames(p[seq_len(m)], x$vars)))
    if (m == 2L) c(v, 0) else v
  }
  res <- .vc2_streamline(F3, if (m == 2L) c(p0, 0) else p0, tr, n = n)
  S <- res$samples
  o <- order(S$t)
  sp <- lapply(c("x", "y", "z")[seq_len(m)], function(k) stats::splinefun(S$t[o], S[[k]][o], method = "fmm"))
  r <- function(t) vapply(sp, function(f) f(t), numeric(1))
  crv <- vc_curve(r, t_range = sort(tr))
  crv$rule <- paste0(.vc3_txt("l\u00ednea de flujo de ", "streamline of "), x$symbol, .vc3_txt(" desde ", " from "),
                     .vc3_format_point(stats::setNames(p0, x$vars)), ", t \u2208 ", .vc3_lim(tr))
  crv$history <- c(.vc3_define_step(x),
                   paste0("r\u2032(t) = ", x$symbol, "(r(t)), r(", .vc3_num(tr[1]), ") = ",
                          .vc3_format_point(stats::setNames(p0, x$vars))),
                   paste0(.vc3_txt("Runge-Kutta 4 con ", "Runge-Kutta 4 with "), n,
                          .vc3_txt(" pasos (sin estimaci\u00f3n de error)", " steps (no error estimate)")))
  crv$samples <- S[, c("t", c("x", "y", "z")[seq_len(m)], "speed")]
  crv$field <- x
  crv
}

#' @rdname vc_fields
#' @export
vc_osculating <- function(curve, at, control = NULL, ...) {
  .vc3_require_curve(curve, "vc_osculating()")
  t0 <- .vc3_scalar_at(at)
  k <- vc_curvature(curve, at = t0, control = control)
  kappa <- as.double(vc_value(k))
  if (!is.finite(kappa) || kappa <= 1e-12) {
    .vc3_stop("La curvatura en t = %s es cero: no hay c\u00edrculo osculador (la curva es localmente recta).",
              "The curvature at t = %s is zero: there is no osculating circle (the curve is locally straight).",
              .vc3_num(t0))
  }
  fr <- vc_value(vc_frenet(curve, at = t0, control = control))
  p <- as.double(curve$fn(t0))
  m <- length(p)
  Tn <- fr[1, seq_len(m)]; N <- fr[2, seq_len(m)]
  R <- 1 / kappa
  ctr <- p + R * N
  circ <- local({ c0 <- ctr; RR <- R; a <- -N; b <- Tn; function(s) c0 + RR * (cos(s) * a + sin(s) * b) })
  circle <- vc_curve(circ, t_range = c(0, 2 * pi))
  circle$rule <- paste0(.vc3_txt("c\u00edrculo osculador en t = ", "osculating circle at t = "), .vc3_num(t0))
  cn <- c("x", "y", "z")[seq_len(m)]
  value <- c(radius = R, stats::setNames(ctr, paste0("center_", cn)))
  steps <- c(.vc3_define_step(curve),
             paste0("\u03ba(", .vc3_num(t0), ") = ", format(signif(kappa, 7))),
             paste0("R = 1/\u03ba = ", format(signif(R, 7))),
             paste0("N = ", .vc3_format_value(N)),
             paste0(.vc3_txt("Centro = r(t) + R N = ", "Center = r(t) + R N = "),
                    .vc3_format_point(stats::setNames(ctr, cn))))
  r <- .vc3_value_result("osculating", .vc3_txt("C\u00edrculo osculador", "Osculating circle"), curve, value,
                         all(k$reliable), k$methods[1], NULL, steps,
                         region_text = paste0("t = ", .vc3_num(t0)))
  r$circle <- circle
  r
}
