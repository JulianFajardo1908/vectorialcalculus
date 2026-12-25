#' Regions for integrating and plotting
#'
#' A region is the set over which a field is integrated or drawn. Each
#' constructor stores the iterated limits and the coordinate system, so that
#' integrals can choose the Jacobian (\eqn{1}, \eqn{r} or
#' \eqn{\rho^2 \sin\varphi}) from the region itself. Regions can also be used
#' as the `domain` of a field.
#'
#' Limits may be numbers or functions:
#' * `vc_region_x()` (type I): `lower` and `upper` are functions of `x`.
#' * `vc_region_y()` (type II): `left` and `right` are functions of `y`.
#' * `vc_region_polar()`: `r_inner` and `r_outer` are functions of `theta`.
#' * `vc_solid()`: `bottom` and `top` are functions of `(x, y)`.
#' * `vc_solid_cylindrical()`: `bottom` and `top` are functions of
#'   `(r, theta)`, or of `(x, y)` if their arguments are named `x` and `y`.
#' * `vc_solid_spherical()`: `rho_inner` and `rho_outer` are functions of
#'   `(theta, phi)`, where `phi` is measured from the positive `z` axis.
#'
#' @param a,b Endpoints of an interval, `a < b`.
#' @param xlim,ylim,zlim Intervals `c(a, b)`.
#' @param lower,upper Lower and upper limits for `y` in a type I region.
#' @param left,right Left and right limits for `x` in a type II region.
#' @param theta Angular interval in radians, of length at most \eqn{2\pi}.
#' @param r_inner,r_outer Inner and outer radius.
#' @param base A two-dimensional region (rectangle, type I, type II or polar)
#'   for `vc_solid()`, or a polar region for `vc_solid_cylindrical()`.
#' @param bottom,top Lower and upper limits for `z`.
#' @param phi Polar-angle interval within \eqn{[0, \pi]}.
#' @param rho_inner,rho_outer Inner and outer spherical radius.
#' @return An object of class `vc_region` with a subclass for its kind.
#' @seealso [vc_contains()], [vc_measure()], [vc_boundary()]
#' @examples
#' T <- vc_region_x(c(0, 1), lower = 0, upper = \(x) x)
#' T
#' vc_measure(T)
#' vc_contains(T, rbind(c(0.5, 0.25), c(0.5, 0.75)))
#'
#' D <- vc_region_polar(c(0, 2 * pi), r_outer = 1)
#' vc_measure(D)        # pi
#'
#' ball <- vc_solid_spherical(rho_outer = 1)
#' vc_measure(ball)     # 4 * pi / 3
#' @name vc_regions
NULL

.vc3_new_region <- function(kind, dim, coords, ...) {
  vars <- c("x", "y", "z")[seq_len(dim)]
  structure(list(kind = kind, dim = as.integer(dim), coords = coords, vars = vars, ...),
            class = c(paste0("vc_", kind), "vc_region"))
}

#' @rdname vc_regions
#' @export
vc_interval <- function(a, b) {
  lim <- .vc3_range(c(a, b), "c(a, b)", finite = FALSE)
  .vc3_new_region("interval", 1L, "cartesian", xlim = lim)
}

#' @rdname vc_regions
#' @export
vc_rectangle <- function(xlim, ylim) {
  .vc3_new_region("rectangle", 2L, "cartesian",
                  xlim = .vc3_range(xlim, "xlim", finite = FALSE),
                  ylim = .vc3_range(ylim, "ylim", finite = FALSE))
}

#' @rdname vc_regions
#' @export
vc_cuboid <- function(xlim, ylim, zlim) {
  .vc3_new_region("cuboid", 3L, "cartesian",
                  xlim = .vc3_range(xlim, "xlim", finite = FALSE),
                  ylim = .vc3_range(ylim, "ylim", finite = FALSE),
                  zlim = .vc3_range(zlim, "zlim", finite = FALSE))
}

#' @rdname vc_regions
#' @export
vc_region_x <- function(xlim, lower, upper) {
  xlim <- .vc3_range(xlim, "xlim")
  R <- .vc3_new_region("region_x", 2L, "cartesian", xlim = xlim,
                       lower = .vc3_bound(lower, "lower"), upper = .vc3_bound(upper, "upper"),
                       text = list(lower = .vc3_bound_text(lower), upper = .vc3_bound_text(upper)))
  .vc3_check_order(R$lower, R$upper, xlim, "x", "lower", "upper")
  R
}

#' @rdname vc_regions
#' @export
vc_region_y <- function(ylim, left, right) {
  ylim <- .vc3_range(ylim, "ylim")
  R <- .vc3_new_region("region_y", 2L, "cartesian", ylim = ylim,
                       left = .vc3_bound(left, "left"), right = .vc3_bound(right, "right"),
                       text = list(left = .vc3_bound_text(left), right = .vc3_bound_text(right)))
  .vc3_check_order(R$left, R$right, ylim, "y", "left", "right")
  R
}

#' @rdname vc_regions
#' @export
vc_region_polar <- function(theta, r_inner = 0, r_outer) {
  theta <- .vc3_theta(theta)
  R <- .vc3_new_region("region_polar", 2L, "polar", theta = theta,
                       r_inner = .vc3_bound(r_inner, "r_inner"),
                       r_outer = .vc3_bound(r_outer, "r_outer"),
                       text = list(r_inner = .vc3_bound_text(r_inner),
                                   r_outer = .vc3_bound_text(r_outer)))
  .vc3_check_order(R$r_inner, R$r_outer, theta, "theta", "r_inner", "r_outer", nonneg = TRUE)
  R
}

#' @rdname vc_regions
#' @export
vc_solid <- function(base, bottom, top) {
  if (!inherits(base, c("vc_rectangle", "vc_region_x", "vc_region_y", "vc_region_polar"))) {
    .vc3_stop("'base' debe ser una regi\u00f3n plana: vc_rectangle(), vc_region_x(), vc_region_y() o vc_region_polar().",
              "'base' must be a plane region: vc_rectangle(), vc_region_x(), vc_region_y() or vc_region_polar().")
  }
  if (inherits(base, "vc_rectangle") && any(!is.finite(c(base$xlim, base$ylim)))) {
    .vc3_stop("La base de un s\u00f3lido debe ser acotada.", "The base of a solid must be bounded.")
  }
  R <- .vc3_new_region("solid", 3L, "cartesian", base = base,
                       bottom = .vc3_bound(bottom, "bottom", 2L), top = .vc3_bound(top, "top", 2L),
                       text = list(bottom = .vc3_bound_text(bottom), top = .vc3_bound_text(top)))
  .vc3_check_heights(R)
  R
}

#' @rdname vc_regions
#' @export
vc_solid_cylindrical <- function(base, bottom, top) {
  if (!inherits(base, "vc_region_polar")) {
    .vc3_stop("'base' debe ser una regi\u00f3n polar creada con vc_region_polar().",
              "'base' must be a polar region created with vc_region_polar().")
  }
  R <- .vc3_new_region("solid_cylindrical", 3L, "cylindrical", base = base,
                       bottom = .vc3_height_rt(bottom, "bottom"),
                       top = .vc3_height_rt(top, "top"),
                       text = list(bottom = .vc3_bound_text(bottom), top = .vc3_bound_text(top)))
  .vc3_check_heights(R)
  R
}

#' @rdname vc_regions
#' @export
vc_solid_spherical <- function(theta = c(0, 2 * pi), phi = c(0, pi), rho_inner = 0, rho_outer) {
  theta <- .vc3_theta(theta)
  phi <- .vc3_range(phi, "phi")
  if (phi[1] < 0 || phi[2] > pi + 1e-12) {
    .vc3_stop("'phi' debe estar dentro de [0, pi] (se mide desde el eje z positivo).",
              "'phi' must lie within [0, pi] (it is measured from the positive z axis).")
  }
  phi[2] <- min(phi[2], pi)
  R <- .vc3_new_region("solid_spherical", 3L, "spherical", theta = theta, phi = phi,
                       rho_inner = .vc3_bound(rho_inner, "rho_inner", 2L),
                       rho_outer = .vc3_bound(rho_outer, "rho_outer", 2L),
                       text = list(rho_inner = .vc3_bound_text(rho_inner),
                                   rho_outer = .vc3_bound_text(rho_outer)))
  grid <- expand.grid(t = seq(theta[1], theta[2], length.out = 7),
                      p = seq(phi[1], phi[2], length.out = 7))
  lo <- mapply(function(t, p) R$rho_inner(t, p), grid$t, grid$p)
  hi <- mapply(function(t, p) R$rho_outer(t, p), grid$t, grid$p)
  .vc3_check_values(lo, hi, nonneg = TRUE, "rho_inner", "rho_outer",
                    sprintf("(theta = %s, phi = %s)", format(signif(grid$t, 4)), format(signif(grid$p, 4))))
  R
}

# ---- validation helpers ------------------------------------------------------

.vc3_theta <- function(theta) {
  theta <- .vc3_range(theta, "theta")
  if (diff(theta) > 2 * pi + 1e-12) {
    .vc3_stop("El intervalo angular 'theta' no puede medir m\u00e1s de 2*pi.",
              "The angular interval 'theta' cannot be longer than 2*pi.")
  }
  theta
}

.vc3_height_rt <- function(h, name) {
  force(h)
  if (!is.function(h)) return(.vc3_bound(h, name, 2L))
  fm <- .vc3_formals(h)$names
  if (length(fm) >= 2L && identical(fm[1:2], c("x", "y"))) {
    function(r, theta) h(r * cos(theta), r * sin(theta))
  } else {
    h
  }
}

.vc3_check_values <- function(lo, hi, nonneg, lo_name, hi_name, where) {
  bad <- !is.finite(lo) | !is.finite(hi)
  if (any(bad)) {
    .vc3_stop("Los l\u00edmites '%s' y '%s' no son finitos en %s.",
              "The limits '%s' and '%s' are not finite at %s.", lo_name, hi_name, where[which(bad)[1]])
  }
  if (nonneg && any(lo < -.vc3_tol(1))) {
    .vc3_stop("El radio '%s' es negativo en %s.", "The radius '%s' is negative at %s.",
              lo_name, where[which(lo < 0)[1]])
  }
  over <- lo > hi + 1e-10 * pmax(1, abs(lo), abs(hi))
  if (any(over)) {
    i <- which(over)[1]
    .vc3_stop("'%s' (%s) supera a '%s' (%s) en %s; revise el orden de los l\u00edmites.",
              "'%s' (%s) exceeds '%s' (%s) at %s; check the order of the limits.",
              lo_name, format(signif(lo[i], 6)), hi_name, format(signif(hi[i], 6)), where[i])
  }
  invisible(TRUE)
}

.vc3_check_order <- function(lo_f, hi_f, lim, var, lo_name, hi_name, nonneg = FALSE) {
  s <- seq(lim[1], lim[2], length.out = 9)
  lo <- vapply(s, function(z) .vc3_scalar_bound(lo_f(z), lo_name), numeric(1))
  hi <- vapply(s, function(z) .vc3_scalar_bound(hi_f(z), hi_name), numeric(1))
  .vc3_check_values(lo, hi, nonneg, lo_name, hi_name, paste(var, "=", format(signif(s, 4))))
}

.vc3_scalar_bound <- function(v, name) {
  if (!is.numeric(v) || length(v) != 1L) {
    .vc3_stop("El l\u00edmite '%s' debe devolver un solo n\u00famero.",
              "The limit '%s' must return a single number.", name)
  }
  as.double(v)
}

.vc3_check_heights <- function(R) {
  pts <- .vc3_region_grid(R$base, 5L)
  if (R$kind == "solid") {
    lo <- apply(pts, 1, function(p) R$bottom(p[1], p[2]))
    hi <- apply(pts, 1, function(p) R$top(p[1], p[2]))
  } else {
    rt <- cbind(sqrt(pts[, 1]^2 + pts[, 2]^2), attr(pts, "theta"))
    lo <- apply(rt, 1, function(p) R$bottom(p[1], p[2]))
    hi <- apply(rt, 1, function(p) R$top(p[1], p[2]))
  }
  .vc3_check_values(lo, hi, FALSE, "bottom", "top",
                    sprintf("(x = %s, y = %s)", format(signif(pts[, 1], 4)), format(signif(pts[, 2], 4))))
}

# Grid of points inside a bounded plane region (used for checks and probes).
.vc3_region_grid <- function(R, k = 5L) {
  s <- seq(0, 1, length.out = k)
  switch(R$kind,
    rectangle = {
      g <- as.matrix(expand.grid(x = R$xlim[1] + s * diff(R$xlim), y = R$ylim[1] + s * diff(R$ylim)))
      g
    },
    region_x = {
      xs <- R$xlim[1] + s * diff(R$xlim)
      do.call(rbind, lapply(xs, function(x) {
        lo <- R$lower(x); hi <- R$upper(x)
        cbind(x = x, y = lo + s * (hi - lo))
      }))
    },
    region_y = {
      ys <- R$ylim[1] + s * diff(R$ylim)
      do.call(rbind, lapply(ys, function(y) {
        lo <- R$left(y); hi <- R$right(y)
        cbind(x = lo + s * (hi - lo), y = y)
      }))
    },
    region_polar = {
      ts <- R$theta[1] + s * diff(R$theta)
      out <- do.call(rbind, lapply(ts, function(t) {
        lo <- R$r_inner(t); hi <- R$r_outer(t)
        r <- lo + s * (hi - lo)
        cbind(x = r * cos(t), y = r * sin(t), theta = t)
      }))
      g <- out[, 1:2, drop = FALSE]
      attr(g, "theta") <- out[, 3]
      g
    })
}

.vc3_finite_mid <- function(lim) {
  if (all(is.finite(lim))) mean(lim) else if (is.finite(lim[1])) lim[1] + 1 else
    if (is.finite(lim[2])) lim[2] - 1 else 0
}

# One interior point of a region, used to probe fields.
.vc3_region_center <- function(R) {
  switch(R$kind,
    interval = .vc3_finite_mid(R$xlim),
    rectangle = c(.vc3_finite_mid(R$xlim), .vc3_finite_mid(R$ylim)),
    cuboid = c(.vc3_finite_mid(R$xlim), .vc3_finite_mid(R$ylim), .vc3_finite_mid(R$zlim)),
    region_x = { x <- mean(R$xlim); c(x, (R$lower(x) + R$upper(x)) / 2) },
    region_y = { y <- mean(R$ylim); c((R$left(y) + R$right(y)) / 2, y) },
    region_polar = {
      t <- mean(R$theta); r <- (R$r_inner(t) + R$r_outer(t)) / 2
      c(r * cos(t), r * sin(t))
    },
    solid = {
      b <- .vc3_region_center(R$base)
      c(b, (R$bottom(b[1], b[2]) + R$top(b[1], b[2])) / 2)
    },
    solid_limits = {
      b <- .vc3_region_center(R$base)
      .vc3_order_xyz(R, b[1], b[2], (R$in_lo(b[1], b[2]) + R$in_hi(b[1], b[2])) / 2)
    },
    solid_cylindrical = {
      t <- mean(R$base$theta); r <- (R$base$r_inner(t) + R$base$r_outer(t)) / 2
      c(r * cos(t), r * sin(t), (R$bottom(r, t) + R$top(r, t)) / 2)
    },
    solid_spherical = {
      t <- mean(R$theta); p <- mean(R$phi)
      rho <- (R$rho_inner(t, p) + R$rho_outer(t, p)) / 2
      c(rho * sin(p) * cos(t), rho * sin(p) * sin(t), rho * cos(p))
    })
}

# ---- membership --------------------------------------------------------------

#' Region membership, measure and boundary
#'
#' * `vc_contains(region, at)` tells, for each point, whether it lies in the
#'   region (boundary included).
#' * `vc_measure(region)` gives its length, area or volume. Bounded regions
#'   with curved limits are measured with the numerical integrators of the
#'   package.
#' * `vc_boundary(region)` returns the boundary of a plane region as a
#'   piecewise [vc_curve()] with positive (counterclockwise) orientation, ready
#'   for the line-integral side of Green's theorem. For an interval it returns
#'   the two endpoints with their signs, as in the fundamental theorem of
#'   calculus.
#'
#' @param region A region created by [vc_rectangle()], [vc_region_x()], etc.
#' @param at A point, a matrix with one point per row, or a data frame.
#' @param ... Unused.
#' @return `vc_contains()` a logical vector; `vc_measure()` a number;
#'   `vc_boundary()` a `vc_curve` (or a data frame for intervals).
#' @examples
#' R <- vc_region_x(c(0, 1), 0, \(x) x^2)
#' vc_contains(R, c(0.5, 0.1))
#' vc_measure(R)        # 1/3
#' C <- vc_boundary(R)
#' C
#' C |> vc_evaluate(at = c(0, 1, 2, 3))
#' @name vc_region_tools
NULL

#' @rdname vc_region_tools
#' @export
vc_contains <- function(region, at, ...) UseMethod("vc_contains")

#' @export
vc_contains.vc_region <- function(region, at, ...) {
  pts <- .vc3_points(at, region$vars)$points
  apply(pts, 1, function(p) .vc3_inside(region, p))
}

#' @export
vc_contains.default <- function(region, at, ...) {
  .vc3_stop("'region' debe ser una regi\u00f3n (vc_rectangle(), vc_region_x(), ...).",
            "'region' must be a region (vc_rectangle(), vc_region_x(), ...).")
}

.vc3_between <- function(v, lo, hi) {
  v >= lo - .vc3_tol(lo) && v <= hi + .vc3_tol(hi)
}

# Angle of (x, y) moved into the interval theta, or NA if it does not fit.
.vc3_angle_in <- function(x, y, theta) {
  t <- atan2(y, x)
  t <- theta[1] + ((t - theta[1]) %% (2 * pi))
  for (cand in c(t, t - 2 * pi)) {
    if (.vc3_between(cand, theta[1], theta[2])) return(cand)
  }
  NA_real_
}

.vc3_inside <- function(R, p) {
  p <- unname(as.double(p))
  switch(R$kind,
    interval = .vc3_between(p[1], R$xlim[1], R$xlim[2]),
    rectangle = .vc3_between(p[1], R$xlim[1], R$xlim[2]) &&
      .vc3_between(p[2], R$ylim[1], R$ylim[2]),
    cuboid = .vc3_between(p[1], R$xlim[1], R$xlim[2]) &&
      .vc3_between(p[2], R$ylim[1], R$ylim[2]) && .vc3_between(p[3], R$zlim[1], R$zlim[2]),
    region_x = .vc3_between(p[1], R$xlim[1], R$xlim[2]) &&
      .vc3_between(p[2], R$lower(p[1]), R$upper(p[1])),
    region_y = .vc3_between(p[2], R$ylim[1], R$ylim[2]) &&
      .vc3_between(p[1], R$left(p[2]), R$right(p[2])),
    region_polar = .vc3_inside_polar(R, p[1], p[2]),
    solid_limits = {
      q <- .vc3_order_omi(R, p)
      .vc3_inside(R$base, q[1:2]) && .vc3_between(q[3], R$in_lo(q[1], q[2]), R$in_hi(q[1], q[2]))
    },
    solid = .vc3_inside(R$base, p[1:2]) &&
      .vc3_between(p[3], R$bottom(p[1], p[2]), R$top(p[1], p[2])),
    solid_cylindrical = {
      t <- .vc3_inside_polar(R$base, p[1], p[2], angle = TRUE)
      if (is.na(t)) FALSE else {
        r <- sqrt(p[1]^2 + p[2]^2)
        .vc3_between(p[3], R$bottom(r, t), R$top(r, t))
      }
    },
    solid_spherical = .vc3_inside_spherical(R, p))
}

.vc3_inside_polar <- function(R, x, y, angle = FALSE) {
  r <- sqrt(x^2 + y^2)
  if (r <= .vc3_tol(0)) {
    ts <- seq(R$theta[1], R$theta[2], length.out = 33)
    inner <- vapply(ts, R$r_inner, numeric(1))
    ok <- any(inner <= .vc3_tol(0))
    if (angle) return(if (ok) ts[which.min(inner)] else NA_real_)
    return(ok)
  }
  t <- .vc3_angle_in(x, y, R$theta)
  ok <- !is.na(t) && .vc3_between(r, R$r_inner(t), R$r_outer(t))
  if (angle) return(if (ok) t else NA_real_)
  ok
}

.vc3_inside_spherical <- function(R, p) {
  rho <- sqrt(sum(p^2))
  if (rho <= .vc3_tol(0)) {
    return(R$rho_inner(mean(R$theta), mean(R$phi)) <= .vc3_tol(0))
  }
  phi <- acos(max(-1, min(1, p[3] / rho)))
  if (!.vc3_between(phi, R$phi[1], R$phi[2])) return(FALSE)
  if (sqrt(p[1]^2 + p[2]^2) <= .vc3_tol(0)) {
    t <- mean(R$theta)
  } else {
    t <- .vc3_angle_in(p[1], p[2], R$theta)
    if (is.na(t)) return(FALSE)
  }
  .vc3_between(rho, R$rho_inner(t, phi), R$rho_outer(t, phi))
}

# ---- measure -----------------------------------------------------------------

#' @rdname vc_region_tools
#' @export
vc_measure <- function(region, ...) UseMethod("vc_measure")

#' @export
vc_measure.default <- function(region, ...) vc_contains.default(region)

#' @export
vc_measure.vc_region <- function(region, ...) {
  R <- region
  one_d <- function(g, lim) {
    res <- .vc2_integrate(function(z) g(z), lim, method = "adaptive")
    .vc3_engine_value(res)
  }
  switch(R$kind,
    interval = diff(R$xlim),
    rectangle = diff(R$xlim) * diff(R$ylim),
    cuboid = diff(R$xlim) * diff(R$ylim) * diff(R$zlim),
    region_x = one_d(function(x) R$upper(x) - R$lower(x), R$xlim),
    region_y = one_d(function(y) R$right(y) - R$left(y), R$ylim),
    region_polar = one_d(function(t) (R$r_outer(t)^2 - R$r_inner(t)^2) / 2, R$theta),
    solid = .vc3_solid_volume(R),
    solid_limits = .vc3_engine_value(.vc2_double_integrate(
      function(v) R$in_hi(v[1], v[2]) - R$in_lo(v[1], v[2]), R$outer_lim, R$mid_lo, R$mid_hi,
      order = "yx")),
    solid_cylindrical = .vc3_engine_value(.vc2_cylindrical_integrate(
      function(v) 1, R$base$theta, R$base$r_inner, R$base$r_outer,
      function(v) R$bottom(v[2], v[1]), function(v) R$top(v[2], v[1]))),
    # The radial integral of rho^2 is exact, so only theta and phi are numerical.
    solid_spherical = .vc3_engine_value(.vc2_double_integrate(
      function(v) (R$rho_outer(v[1], v[2])^3 - R$rho_inner(v[1], v[2])^3) / 3 * sin(v[2]),
      R$theta, function(t) R$phi[1], function(t) R$phi[2], order = "yx",
      n_outer = 16L, n_inner = 64L)))
}

.vc3_solid_volume <- function(R) {
  b <- R$base
  height <- function(v) R$top(v[1], v[2]) - R$bottom(v[1], v[2])
  res <- switch(b$kind,
    rectangle = .vc2_double_integrate(height, b$xlim, function(x) b$ylim[1],
                                      function(x) b$ylim[2], order = "yx"),
    region_x = .vc2_double_integrate(height, b$xlim, b$lower, b$upper, order = "yx"),
    region_y = .vc2_double_integrate(height, b$ylim, b$left, b$right, order = "xy"),
    region_polar = .vc2_polar_integrate(height, b$theta, b$r_inner, b$r_outer))
  .vc3_engine_value(res)
}

.vc3_engine_value <- function(res) {
  if (isFALSE(res$tolerance_met)) {
    .vc3_warn("La cuadratura no alcanz\u00f3 la tolerancia; el valor es aproximado.",
              "The quadrature did not reach its tolerance; the value is approximate.")
  }
  res$estimate
}

# ---- boundary ----------------------------------------------------------------

#' @rdname vc_region_tools
#' @export
vc_boundary <- function(region, ...) UseMethod("vc_boundary")

#' @export
vc_boundary.default <- function(region, ...) vc_contains.default(region)

#' @export
vc_boundary.vc_region <- function(region, ...) {
  R <- region
  if (R$kind == "interval") {
    return(data.frame(x = R$xlim, orientation = c(-1, 1)))
  }
  if (R$dim == 3L) {
    .vc3_stop("La frontera de s\u00f3lidos (superficies orientadas) llega con las integrales de superficie.",
              "The boundary of solids (oriented surfaces) arrives with surface integrals.")
  }
  lerp <- function(a, b, s) a + s * (b - a)
  pieces <- switch(R$kind,
    rectangle = {
      if (any(!is.finite(c(R$xlim, R$ylim)))) {
        .vc3_stop("Solo un rect\u00e1ngulo acotado tiene frontera como curva cerrada.",
                  "Only a bounded rectangle has a closed boundary curve.")
      }
      x <- R$xlim; y <- R$ylim
      list(function(s) c(lerp(x[1], x[2], s), y[1]),
           function(s) c(x[2], lerp(y[1], y[2], s)),
           function(s) c(lerp(x[2], x[1], s), y[2]),
           function(s) c(x[1], lerp(y[2], y[1], s)))
    },
    region_x = {
      a <- R$xlim[1]; b <- R$xlim[2]; lo <- R$lower; hi <- R$upper
      list(function(s) { x <- lerp(a, b, s); c(x, lo(x)) },
           function(s) c(b, lerp(lo(b), hi(b), s)),
           function(s) { x <- lerp(b, a, s); c(x, hi(x)) },
           function(s) c(a, lerp(hi(a), lo(a), s)))
    },
    region_y = {
      c0 <- R$ylim[1]; d <- R$ylim[2]; lf <- R$left; rt <- R$right
      list(function(s) c(lerp(lf(c0), rt(c0), s), c0),
           function(s) { y <- lerp(c0, d, s); c(rt(y), y) },
           function(s) c(lerp(rt(d), lf(d), s), d),
           function(s) { y <- lerp(d, c0, s); c(lf(y), y) })
    },
    region_polar = {
      a <- R$theta[1]; b <- R$theta[2]; ri <- R$r_inner; ro <- R$r_outer
      pol <- function(r, t) c(r * cos(t), r * sin(t))
      list(function(s) { t <- lerp(a, b, s); pol(ro(t), t) },
           function(s) pol(lerp(ro(b), ri(b), s), b),
           function(s) { t <- lerp(b, a, s); pol(ri(t), t) },
           function(s) pol(lerp(ri(a), ro(a), s), a))
    })
  k <- length(pieces)
  path <- function(t) {
    i <- min(max(floor(t), 0), k - 1)
    unname(pieces[[i + 1]](t - i))
  }
  C <- vc_curve(path, t_range = c(0, k))
  C$breaks <- 0:k
  C$pieces <- pieces
  C$label <- paste0(.vc3_txt("frontera de ", "boundary of "), format(R),
                    .vc3_txt(", orientada positivamente", ", positively oriented"))
  C
}

# ---- printing ----------------------------------------------------------------

.vc3_num <- function(v) {
  if (is.infinite(v)) return(if (v > 0) "\u221e" else "-\u221e")
  q <- v / pi
  for (den in c(1, 2, 3, 4, 6)) {
    num <- q * den
    if (abs(v) > 1e-12 && abs(num - round(num)) < 1e-9 && abs(round(num)) <= 12) {
      num <- round(num)
      top <- if (num == 1) "\u03c0" else if (num == -1) "-\u03c0" else paste0(num, "\u03c0")
      return(if (den == 1) top else paste0(top, "/", den))
    }
  }
  format(signif(v, 4))
}

.vc3_lim <- function(lim) paste0("[", .vc3_num(lim[1]), ", ", .vc3_num(lim[2]), "]")

#' @export
format.vc_region <- function(x, plain = FALSE, ...) {
  le <- " \u2264 "
  es <- .vc3_lang() == "es"
  txt <- switch(x$kind,
    interval = .vc3_lim(x$xlim),
    rectangle = paste0(.vc3_lim(x$xlim), " \u00d7 ", .vc3_lim(x$ylim)),
    cuboid = paste0(.vc3_lim(x$xlim), " \u00d7 ", .vc3_lim(x$ylim), " \u00d7 ", .vc3_lim(x$zlim)),
    region_x = paste0(.vc3_num(x$xlim[1]), le, "x", le, .vc3_num(x$xlim[2]), ", ",
                      x$text$lower, le, "y", le, x$text$upper),
    region_y = paste0(.vc3_num(x$ylim[1]), le, "y", le, .vc3_num(x$ylim[2]), ", ",
                      x$text$left, le, "x", le, x$text$right),
    region_polar = paste0(.vc3_num(x$theta[1]), le, "\u03b8", le, .vc3_num(x$theta[2]), ", ",
                          x$text$r_inner, le, "r", le, x$text$r_outer),
    solid = paste0("(x, y) ", if (es) "en " else "in ", format(x$base, plain = TRUE), ", ",
                   x$text$bottom, le, "z", le, x$text$top),
    solid_limits = if (plain) paste0(.vc3_order_text(x), " (", .vc3_order_dv(x), ")") else .vc3_order_text(x),
    solid_cylindrical = paste0(format(x$base, plain = TRUE), ", ",
                               x$text$bottom, le, "z", le, x$text$top),
    solid_spherical = paste0(.vc3_num(x$theta[1]), le, "\u03b8", le, .vc3_num(x$theta[2]), ", ",
                             .vc3_num(x$phi[1]), le, "\u03c6", le, .vc3_num(x$phi[2]), ", ",
                             x$text$rho_inner, le, "\u03c1", le, x$text$rho_outer))
  if (plain) return(txt)
  name <- switch(x$kind,
    interval = c("intervalo", "interval"),
    rectangle = c("rect\u00e1ngulo", "rectangle"),
    cuboid = c("caja", "box"),
    region_x = c("regi\u00f3n tipo I", "type I region"),
    region_y = c("regi\u00f3n tipo II", "type II region"),
    region_polar = c("regi\u00f3n polar", "polar region"),
    solid = c("s\u00f3lido", "solid"),
    solid_limits = c(paste0("s\u00f3lido (", .vc3_order_dv(x), ")"), paste0("solid (", .vc3_order_dv(x), ")")),
    solid_cylindrical = c("s\u00f3lido en cil\u00edndricas", "cylindrical solid"),
    solid_spherical = c("s\u00f3lido en esf\u00e9ricas", "spherical solid"))
  paste0(if (es) name[1] else name[2], " ", txt)
}

#' @export
print.vc_region <- function(x, ...) {
  cat(.vc3_txt("Regi\u00f3n", "Region"), " (", x$dim, "D): ", format(x), "\n", sep = "")
  invisible(x)
}
