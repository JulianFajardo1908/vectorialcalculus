#' Plots of objects, regions and results
#'
#' `plot()` draws any object of the package with plotly and returns the plotly
#' object, so it can be edited further with `plotly::layout()`,
#' `plotly::add_trace()`, the `vc_add_*()` layers or [vc_theme()], and saved
#' with `htmlwidgets::saveWidget()`.
#'
#' * Scalar fields: a curve (one variable) or a surface, contour or heat map
#'   (two variables) over `region` (default: the domain, else a window around
#'   the origin).
#' * Vector fields: arrows in the plane, cones in space.
#' * Curves, surfaces and regions: their geometry (solids by their faces).
#' * Results: the picture of the operation, using the plots of version 2.0
#'   (Newton iterations, Riemann rectangles, critical points, integration
#'   regions, theorems, ...). With `steps = TRUE` the operations that have a
#'   sequence (Newton, Riemann sums, secants, accumulation, stationary point
#'   search, solids of revolution) are animated step by step.
#'
#' @param x The object, region or result to plot.
#' @param region Plotting window: a region, or for one variable a vector
#'   `c(a, b)`.
#' @param type For two-variable scalar fields: `"surface"`, `"contour"` or
#'   `"heatmap"`.
#' @param n Number of sample points per direction.
#' @param steps Animate the steps when the operation has them.
#' @param color Main color.
#' @param opacity Opacity of surfaces.
#' @param y Unused (part of the `plot()` generic).
#' @param ... Passed to the 2.0 plot used for results (titles, colors, ...).
#' @return A plotly object.
#' @examples
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'   f <- vc_scalar_field(\(x, y) x^2 - y^2)
#'   plot(f)
#'   plot(f, type = "contour") |> vc_add_point(c(0, 0), label = "saddle")
#'   plot(vc_vector_field(\(x, y) c(-y, x)))
#'   plot(vc_curve(\(t) c(cos(t), sin(t), t / 4), c(0, 4 * pi)))
#'   plot(vc_newton(\(x) x^2 - 2, at = 3), steps = TRUE)
#'   plot(vc_riemann(\(x) x^2, vc_interval(0, 1), n = 8))
#'   plot(vc_region_x(c(0, 1), \(x) x^2, \(x) sqrt(x)))
#' }
#' @name vc_plot
NULL

.vc3_pal <- c(main = "#24476b", accent = "#c44736", good = "#188367", other = "#8250a3",
              warn = "#dd8800", grid = "#888888")

utils::globalVariables(c("x", "y", "z", "xend", "yend", "mag"))

.vc3_rgba <- function(hex, alpha) {
  v <- strtoi(substring(hex, c(2, 4, 6), c(3, 5, 7)), 16L)
  sprintf("rgba(%d,%d,%d,%.2f)", v[1], v[2], v[3], alpha)
}

.vc3_need_plotly <- function() {
  if (!requireNamespace("plotly", quietly = TRUE)) {
    .vc3_stop("Los gr\u00e1ficos necesitan el paquete 'plotly': install.packages(\"plotly\").",
              "Plots need the 'plotly' package: install.packages(\"plotly\").")
  }
}

# Evaluate a function on a grid without stopping at points outside the domain.
.vc3_safe <- function(fn) {
  force(fn)
  function(p) {
    v <- tryCatch(suppressWarnings(as.double(fn(p))), error = function(e) NA_real_)
    if (!length(v) || any(!is.finite(v))) NA_real_ else v
  }
}

.vc3_window1 <- function(x, region) {
  if (inherits(region, "vc_region")) return(.vc3_range(region$xlim, "region"))
  if (is.numeric(region)) return(.vc3_range(region, "region"))
  lim <- if (inherits(x$domain$region, "vc_region")) x$domain$region$xlim else c(-Inf, Inf)
  if (!is.null(x$parent) && inherits(x$parent, "vc_curve") && all(is.finite(x$parent$t_range))) {
    lim <- x$parent$t_range
  }
  if (!is.finite(lim[1]) && !is.finite(lim[2])) lim <- c(-5, 5)
  if (!is.finite(lim[1])) lim[1] <- lim[2] - 10
  if (!is.finite(lim[2])) lim[2] <- lim[1] + 10
  lim
}

.vc3_window2 <- function(x, region) {
  R <- region
  if (is.null(R) && inherits(x$domain$region, "vc_region")) R <- x$domain$region
  if (is.null(R)) return(list(xlim = c(-3, 3), ylim = c(-3, 3)))
  if (!inherits(R, "vc_region") || R$dim != 2L) {
    .vc3_stop("'region' debe ser una regi\u00f3n plana.", "'region' must be a plane region.")
  }
  if (R$kind %in% c("rectangle", "region_x", "region_y")) {
    if (R$kind == "region_x") {
      s <- seq(R$xlim[1], R$xlim[2], length.out = 41)
      ylim <- range(c(vapply(s, R$lower, numeric(1)), vapply(s, R$upper, numeric(1))))
      return(list(xlim = R$xlim, ylim = ylim, region = R))
    }
    if (R$kind == "region_y") {
      s <- seq(R$ylim[1], R$ylim[2], length.out = 41)
      xlim <- range(c(vapply(s, R$left, numeric(1)), vapply(s, R$right, numeric(1))))
      return(list(xlim = xlim, ylim = R$ylim, region = R))
    }
    lim <- lapply(list(R$xlim, R$ylim), function(l) {
      if (!is.finite(l[1]) && !is.finite(l[2])) c(-3, 3) else if (!is.finite(l[1])) l[2] - c(6, 0) else
        if (!is.finite(l[2])) l[1] + c(0, 6) else l
    })
    return(list(xlim = lim[[1]], ylim = lim[[2]], region = R))
  }
  P <- .vc3_region_grid(R, 25L)
  list(xlim = range(P[, 1]), ylim = range(P[, 2]), region = R)
}

.vc3_axes3 <- function(p, title = NULL, labels = c("x", "y", "z")) {
  plotly::layout(p, title = title,
                 scene = list(aspectmode = "data", xaxis = list(title = labels[1]),
                              yaxis = list(title = labels[2]), zaxis = list(title = labels[3])))
}

# ---- objects -------------------------------------------------------------------

#' @rdname vc_plot
#' @export
plot.vc_scalar_field <- function(x, y = NULL, region = NULL, type = c("surface", "contour", "heatmap"),
                                 n = NULL, color = .vc3_pal[["main"]], opacity = 0.9, ...) {
  .vc3_need_plotly()
  type <- match.arg(type)
  f <- .vc3_safe(x$fn)
  title <- .vc3_rule_text(x)
  if (x$n == 1L) {
    lim <- .vc3_window1(x, region)
    xs <- seq(lim[1], lim[2], length.out = n %||% 401L)
    ys <- vapply(xs, function(z) f(z), numeric(1))
    p <- plotly::plot_ly(x = xs, y = ys, type = "scatter", mode = "lines", name = x$symbol,
                         line = list(color = color, width = 3))
    return(plotly::layout(p, title = title, xaxis = list(title = x$vars), yaxis = list(title = x$symbol)))
  }
  if (x$n != 2L) {
    .vc3_stop("Un campo de %d variables no se puede dibujar directamente; fije variables o use plot() en una regi\u00f3n de la superficie.",
              "A field of %d variables cannot be drawn directly; fix some variables or plot it over a surface.", x$n)
  }
  w <- .vc3_window2(x, region)
  k <- n %||% (if (type == "surface") 50L else 80L)
  xs <- seq(w$xlim[1], w$xlim[2], length.out = k)
  ys <- seq(w$ylim[1], w$ylim[2], length.out = k)
  Z <- outer(seq_along(ys), seq_along(xs), Vectorize(function(i, j) {
    p <- c(xs[j], ys[i])
    if (!is.null(w$region) && !.vc3_inside(w$region, p)) return(NA_real_)
    f(p)
  }))
  p <- switch(type,
    surface = plotly::plot_ly(x = xs, y = ys, z = Z, type = "surface", opacity = opacity,
                              colorscale = "Viridis", name = x$symbol,
                              colorbar = list(title = x$symbol)),
    contour = plotly::plot_ly(x = xs, y = ys, z = Z, type = "contour", colorscale = "Viridis",
                              contours = list(showlabels = TRUE), name = x$symbol,
                              colorbar = list(title = x$symbol)),
    heatmap = plotly::plot_ly(x = xs, y = ys, z = Z, type = "heatmap", colorscale = "Viridis",
                              name = x$symbol, colorbar = list(title = x$symbol)))
  if (type == "surface") return(.vc3_axes3(p, title, c(x$vars, x$symbol)))
  plotly::layout(p, title = title, xaxis = list(title = x$vars[1]),
                 yaxis = list(title = x$vars[2], scaleanchor = "x"))
}

#' @export
plot.vc_taylor <- function(x, y = NULL, region = NULL, n = NULL, ...) {
  .vc3_need_plotly()
  if (x$n != 1L) return(NextMethod())
  lim <- if (is.null(region)) x$center[[1]] + c(-2, 2) else .vc3_window1(x, region)
  xs <- seq(lim[1], lim[2], length.out = n %||% 401L)
  f <- .vc3_safe(x$parent$fn)
  tp <- .vc3_safe(x$fn)
  p <- plotly::plot_ly(x = xs, y = vapply(xs, f, numeric(1)), type = "scatter", mode = "lines",
                       name = .vc3_rule_text(x$parent), line = list(color = .vc3_pal[["main"]], width = 3))
  p <- plotly::add_trace(p, x = xs, y = vapply(xs, tp, numeric(1)), type = "scatter", mode = "lines",
                         name = paste0(x$symbol, "(", x$vars, ")"),
                         line = list(color = .vc3_pal[["accent"]], width = 2, dash = "dash"), inherit = FALSE)
  p <- plotly::add_trace(p, x = x$center[[1]], y = f(x$center[[1]]), type = "scatter", mode = "markers",
                         name = .vc3_txt("centro", "center"), marker = list(color = "#222222", size = 9), inherit = FALSE)
  plotly::layout(p, title = paste0(x$what, " (", .vc3_sym_text(x$exact), ")"),
                 xaxis = list(title = x$vars), yaxis = list(title = "y"))
}

.vc3_arrows2 <- function(P, V, scale) {
  E <- P + V * scale
  ang <- atan2(V[, 2], V[, 1])
  len <- sqrt(rowSums((V * scale)^2))
  hl <- 0.3 * len
  head <- function(s) cbind(E[, 1] - hl * cos(ang + s), E[, 2] - hl * sin(ang + s))
  h1 <- head(0.45); h2 <- head(-0.45)
  xs <- as.vector(rbind(P[, 1], E[, 1], NA, h1[, 1], E[, 1], h2[, 1], NA))
  ys <- as.vector(rbind(P[, 2], E[, 2], NA, h1[, 2], E[, 2], h2[, 2], NA))
  list(x = xs, y = ys)
}

#' @rdname vc_plot
#' @export
plot.vc_vector_field <- function(x, y = NULL, region = NULL, n = NULL, color = .vc3_pal[["main"]], ...) {
  .vc3_need_plotly()
  m <- .vc3_square(x, "plot()")
  title <- .vc3_rule_text(x)
  Fs <- .vc3_safe(x$fn)
  if (m == 2L) {
    w <- .vc3_window2(x, region)
    k <- n %||% 15L
    P <- as.matrix(expand.grid(seq(w$xlim[1], w$xlim[2], length.out = k),
                               seq(w$ylim[1], w$ylim[2], length.out = k)))
    if (!is.null(w$region)) P <- P[vc_contains(w$region, P), , drop = FALSE]
    V <- t(vapply(seq_len(nrow(P)), function(i) {
      v <- Fs(P[i, ]); if (length(v) == 2L) v else c(NA_real_, NA_real_)
    }, numeric(2)))
    ok <- stats::complete.cases(V)
    P <- P[ok, , drop = FALSE]; V <- V[ok, , drop = FALSE]
    mag <- sqrt(rowSums(V^2))
    cell <- min(diff(w$xlim), diff(w$ylim)) / (k - 1)
    scale <- if (any(mag > 0)) 0.85 * cell / max(mag) else 1
    a <- .vc3_arrows2(P, V, scale)
    p <- plotly::plot_ly(x = a$x, y = a$y, type = "scatter", mode = "lines", name = x$symbol,
                         line = list(color = color, width = 1.5), hoverinfo = "skip")
    p <- plotly::add_trace(p, x = P[, 1], y = P[, 2], type = "scatter", mode = "markers",
                           marker = list(size = 4, color = mag, colorscale = "Viridis", showscale = TRUE,
                                         colorbar = list(title = paste0("|", x$symbol, "|"))),
                           text = sprintf("|%s| = %.3g", x$symbol, mag), hoverinfo = "text",
                           name = paste0("|", x$symbol, "|"), inherit = FALSE)
    return(plotly::layout(p, title = title, showlegend = FALSE, xaxis = list(title = x$vars[1]),
                          yaxis = list(title = x$vars[2], scaleanchor = "x")))
  }
  if (m != 3L) .vc3_stop("Solo se dibujan campos en 2D o 3D.", "Only 2D and 3D fields are drawn.")
  lims <- if (inherits(region, "vc_region") && region$dim == 3L) region[c("xlim", "ylim", "zlim")] else
    rep(list(c(-2, 2)), 3)
  k <- n %||% 6L
  P <- as.matrix(expand.grid(lapply(lims, function(l) seq(l[1], l[2], length.out = k))))
  V <- t(vapply(seq_len(nrow(P)), function(i) {
    v <- Fs(P[i, ]); if (length(v) == 3L) v else rep(NA_real_, 3)
  }, numeric(3)))
  ok <- stats::complete.cases(V)
  p <- plotly::plot_ly(type = "cone", x = P[ok, 1], y = P[ok, 2], z = P[ok, 3], u = V[ok, 1], v = V[ok, 2],
                       w = V[ok, 3], sizemode = "scaled", sizeref = 0.6, colorscale = "Viridis",
                       anchor = "tail", name = x$symbol, colorbar = list(title = paste0("|", x$symbol, "|")))
  .vc3_axes3(p, title)
}

.vc3_curve_points <- function(x, n, lim = NULL) {
  lim <- lim %||% x$t_range
  if (any(!is.finite(lim))) lim <- c(if (is.finite(lim[1])) lim[1] else -5, if (is.finite(lim[2])) lim[2] else 5)
  ts <- seq(lim[1], lim[2], length.out = n)
  f <- .vc3_safe(x$fn)
  P <- t(vapply(ts, function(t) { v <- f(t); if (length(v) == x$m) v else rep(NA_real_, x$m) }, numeric(x$m)))
  list(t = ts, P = P)
}

#' @rdname vc_plot
#' @export
plot.vc_curve <- function(x, y = NULL, region = NULL, n = 301L, color = .vc3_pal[["main"]], ...) {
  .vc3_need_plotly()
  .vc3_require_curve(x, "plot()")
  S <- .vc3_curve_points(x, n, if (is.numeric(region)) region else NULL)
  title <- x$rule %||% .vc3_rule_text(x)
  hover <- sprintf("t = %.4g", S$t)
  if (x$m == 2L) {
    p <- plotly::plot_ly(x = S$P[, 1], y = S$P[, 2], type = "scatter", mode = "lines", text = hover,
                         name = x$symbol, line = list(color = color, width = 3))
    p <- plotly::add_trace(p, x = S$P[1, 1], y = S$P[1, 2], type = "scatter", mode = "markers",
                           name = paste0("t = ", .vc3_num(S$t[1])), marker = list(color = color, size = 9), inherit = FALSE)
    return(plotly::layout(p, title = title, xaxis = list(title = "x"),
                          yaxis = list(title = "y", scaleanchor = "x")))
  }
  p <- plotly::plot_ly(x = S$P[, 1], y = S$P[, 2], z = S$P[, 3], type = "scatter3d", mode = "lines",
                       text = hover, name = x$symbol, line = list(color = color, width = 6))
  p <- plotly::add_trace(p, x = S$P[1, 1], y = S$P[1, 2], z = S$P[1, 3], type = "scatter3d", mode = "markers",
                         name = paste0("t = ", .vc3_num(S$t[1])), marker = list(color = color, size = 4), inherit = FALSE)
  .vc3_axes3(p, title)
}

.vc3_param_grid <- function(fun, ur, vr, nu = 40L, nv = 40L) {
  us <- seq(ur[1], ur[2], length.out = nu)
  vs <- seq(vr[1], vr[2], length.out = nv)
  f <- .vc3_safe(fun)
  X <- Y <- Z <- matrix(NA_real_, nv, nu)
  for (i in seq_len(nv)) for (j in seq_len(nu)) {
    v <- f(c(us[j], vs[i]))
    if (length(v) == 3L) { X[i, j] <- v[1]; Y[i, j] <- v[2]; Z[i, j] <- v[3] }
  }
  list(x = X, y = Y, z = Z)
}

.vc3_add_patch <- function(p, G, color, opacity, name, showscale = FALSE) {
  plotly::add_trace(p, x = G$x, y = G$y, z = G$z, type = "surface", opacity = opacity, name = name,
                    showscale = showscale, colorscale = list(c(0, color), c(1, color)),
                    surfacecolor = matrix(0, nrow(G$z), ncol(G$z)), hoverinfo = "x+y+z+name",
                    inherit = FALSE)
}

#' @rdname vc_plot
#' @export
plot.vc_surface <- function(x, y = NULL, n = 40L, color = NULL, opacity = 0.85, ...) {
  .vc3_need_plotly()
  G <- .vc3_param_grid(function(p) x$fn(p), x$u_range, x$v_range, n, n)
  title <- x$rule %||% .vc3_surface_text(x)
  p <- if (is.null(color)) {
    plotly::plot_ly(x = G$x, y = G$y, z = G$z, type = "surface", opacity = opacity, colorscale = "Viridis",
                    name = "s", colorbar = list(title = "z"))
  } else .vc3_add_patch(plotly::plot_ly(), G, color, opacity, "s")
  .vc3_axes3(p, title)
}

#' @rdname vc_plot
#' @export
plot.vc_region <- function(x, y = NULL, n = 30L, color = .vc3_pal[["good"]], opacity = 0.35, ...) {
  .vc3_need_plotly()
  title <- format(x, plain = TRUE)
  if (x$dim == 1L) {
    lim <- .vc3_window1(list(domain = NULL), x$xlim)
    p <- plotly::plot_ly(x = lim, y = c(0, 0), type = "scatter", mode = "lines+markers", name = title,
                         line = list(color = color, width = 6), marker = list(size = 10, color = color))
    return(plotly::layout(p, title = title, yaxis = list(visible = FALSE)))
  }
  if (x$dim == 2L) {
    b <- vc_boundary(x)
    S <- .vc3_curve_points(b, 400L)
    p <- plotly::plot_ly(x = S$P[, 1], y = S$P[, 2], type = "scatter", mode = "lines", fill = "toself",
                         fillcolor = .vc3_rgba(color, opacity), name = title,
                         line = list(color = color, width = 2))
    return(plotly::layout(p, title = title, xaxis = list(title = "x"),
                          yaxis = list(title = "y", scaleanchor = "x")))
  }
  p <- plotly::plot_ly()
  for (G in .vc3_solid_faces(x, n)) p <- .vc3_add_patch(p, G, color, opacity, title)
  .vc3_axes3(p, title)
}

# Faces of a solid as parametric grids.
.vc3_solid_faces <- function(R, n) {
  if (R$kind == "cuboid") {
    base <- vc_rectangle(R$xlim, R$ylim)
    R <- list(kind = "solid", base = base, bottom = local({ z <- R$zlim[1]; function(x, y) z }),
              top = local({ z <- R$zlim[2]; function(x, y) z }))
  }
  if (R$kind == "solid") {
    B <- R$base
    xy <- if (B$kind == "region_polar") function(u, v) {
      r <- B$r_inner(v) + u * (B$r_outer(v) - B$r_inner(v)); c(r * cos(v), r * sin(v))
    } else if (B$kind == "region_y") function(u, v) c(B$left(v) + u * (B$right(v) - B$left(v)), v) else
      if (B$kind == "region_x") function(u, v) c(u, B$lower(u) + v * (B$upper(u) - B$lower(u))) else
        function(u, v) c(u, v)
    ur <- switch(B$kind, region_polar = c(0, 1), region_y = c(0, 1), B$xlim)
    vr <- switch(B$kind, region_polar = B$theta, region_y = B$ylim, region_x = c(0, 1), B$ylim)
    face <- function(h) .vc3_param_grid(function(p) { q <- xy(p[1], p[2]); c(q, h(q[1], q[2])) }, ur, vr, n, n)
    bnd <- vc_boundary(B)
    side <- .vc3_param_grid(function(p) {
      q <- as.double(bnd$fn(p[1])); lo <- R$bottom(q[1], q[2]); hi <- R$top(q[1], q[2])
      c(q, lo + p[2] * (hi - lo))
    }, bnd$t_range, c(0, 1), 4L * n, 2L)
    return(list(face(R$bottom), face(R$top), side))
  }
  if (R$kind == "solid_cylindrical") {
    B <- R$base
    pol <- function(u, v) B$r_inner(v) + u * (B$r_outer(v) - B$r_inner(v))
    face <- function(h) .vc3_param_grid(function(p) {
      r <- pol(p[1], p[2]); c(r * cos(p[2]), r * sin(p[2]), h(r, p[2]))
    }, c(0, 1), B$theta, n, n)
    wall <- function(rf) .vc3_param_grid(function(p) {
      r <- rf(p[1]); lo <- R$bottom(r, p[1]); hi <- R$top(r, p[1])
      c(r * cos(p[1]), r * sin(p[1]), lo + p[2] * (hi - lo))
    }, B$theta, c(0, 1), 2L * n, 2L)
    return(c(list(face(R$bottom), face(R$top), wall(B$r_outer)),
             if (any(abs(vapply(seq(B$theta[1], B$theta[2], length.out = 5), B$r_inner, numeric(1))) > 0))
               list(wall(B$r_inner))))
  }
  if (R$kind == "solid_spherical") {
    shell <- function(rho) .vc3_param_grid(function(p) {
      r <- rho(p[1], p[2]); c(r * sin(p[2]) * cos(p[1]), r * sin(p[2]) * sin(p[1]), r * cos(p[2]))
    }, R$theta, R$phi, n, n)
    inner <- mean(vapply(seq(R$phi[1], R$phi[2], length.out = 5),
                         function(ph) R$rho_inner(mean(R$theta), ph), numeric(1)))
    return(c(list(shell(R$rho_outer)), if (inner > 0) list(shell(R$rho_inner))))
  }
  .vc3_stop("Regi\u00f3n no admitida.", "Unsupported region.")
}

#' @export
plot.vc_matrix_field <- function(x, ...) {
  .vc3_stop("Una matriz de funciones no tiene un dibujo directo; eval\u00fala en un punto y use plot() sobre el resultado.",
            "A matrix of functions has no direct picture; evaluate it at a point and plot the result.")
}

# ---- results -----------------------------------------------------------------

.vc3_fv <- function(obj) { force(obj); function(v) obj$fn(stats::setNames(as.double(v), obj$vars)) }

#' @rdname vc_plot
#' @export
plot.vc_result <- function(x, y = NULL, steps = FALSE, ...) {
  .vc3_need_plotly()
  if (!is.logical(steps) || length(steps) != 1L || is.na(steps)) {
    .vc3_stop("'steps' debe ser TRUE o FALSE.", "'steps' must be TRUE or FALSE.")
  }
  obj <- x$object
  raw <- if (length(x$raw)) x$raw[[1]] else NULL
  type <- if (is.list(raw)) raw$type %||% "" else ""
  f1 <- function(z) obj$fn(z)
  out <- switch(type,
    newton = .vc2_plot_newton(raw, f1, animate = steps, ...),
    newton_system = if (obj$n == 2L) .vc2_plot_newton_system(raw, .vc3_fv(obj), ...),
    critical_points = .vc2_plot_critical_points(raw, f1, ...),
    stationary_points = if (obj$n == 2L) .vc2_plot_stationary(raw, .vc3_fv(obj), animate = steps, ...),
    concavity = .vc2_plot_concavity(raw, f1, ...),
    lagrange = if (obj$n == 2L) .vc2_plot_lagrange(raw, .vc3_fv(obj), .vc3_fv(x$constraint$field), ...),
    related_rates = if (obj$n == 2L) .vc2_plot_related_rates(raw, .vc3_fv(obj), ...),
    riemann = .vc2_plot_riemann(raw, f1, animate = steps, ...),
    riemann_convergence = .vc2_plot_riemann(.vc2_riemann(f1, x$region$xlim, n = max(x$n), method = x$rule),
                                            f1, animate = steps, ...),
    riemann2d = .vc2_plot_riemann2d(raw, ...),
    riemann2d_convergence = .vc2_plot_riemann2d(.vc3_riemann2d_last(x), ...),
    fundamental = .vc3_plot_accumulate(x, raw, f1, steps, ...),
    secant = .vc2_plot_secant(raw, f1, ...),
    secant_convergence = .vc2_plot_secant_convergence(raw, f1, animate = steps, ...),
    limit = .vc2_plot_limit(raw, f1, ...),
    integral = .vc2_plot_integral(raw, f1, ...),
    double_integral = .vc2_plot_double_integral(raw, ...),
    polar_integral = .vc2_plot_polar_integral(raw, ...),
    triple_integral = .vc2_plot_triple_integral(raw, ...),
    cylindrical_integral = .vc2_plot_cylindrical_integral(raw, ...),
    spherical_integral = .vc2_plot_spherical_integral(raw, ...),
    line_integral = .vc2_plot_line_integral(raw, ...),
    gauss = .vc2_plot_gauss(raw, ...),
    revolution = .vc2_plot_revolution(raw, f1, x$inner_fn, animate = steps, ...),
    NULL)
  if (!is.null(out)) return(out)
  .vc3_plot_fallback(x)
}

.vc3_riemann2d_last <- function(x) {
  R <- x$region
  fv <- .vc3_fv(x$object)
  nmax <- max(x$n)
  if (R$kind == "rectangle") return(.vc2_riemann2d(fv, R$xlim, R$ylim, nx = nmax, ny = nmax, method = x$rule))
  s <- seq(R$xlim[1], R$xlim[2], length.out = 201)
  ylim <- range(c(vapply(s, R$lower, numeric(1)), vapply(s, R$upper, numeric(1))))
  .vc2_riemann2d(fv, R$xlim, ylim, nx = nmax, ny = nmax, method = x$rule, lower = R$lower, upper = R$upper)
}

.vc3_plot_accumulate <- function(x, raw, f1, steps, ...) {
  a <- raw$lower
  xs <- raw$table$x
  acc <- .vc2_accumulation(f1, xs, lower = a)
  .vc2_plot_accumulation(acc, f1, fundamental = raw, animate = steps, ...)
}

# Generic picture: the object (or the curve/surface/region involved) with the
# evaluation points marked.
.vc3_plot_fallback <- function(x) {
  obj <- x$object
  geo <- x$surface %||% x$curve %||% x$geometry
  if (inherits(x, "vc_osculating")) {
    p <- plot(obj)
    return(vc_add_curve(p, x$circle, color = .vc3_pal[["accent"]], name = .vc3_txt("c\u00edrculo osculador", "osculating circle")) |>
             vc_add_point(x$value[-1], label = .vc3_txt("centro", "center")))
  }
  if (inherits(x, "vc_frenet")) {
    p <- plot(obj)
    at <- x$points[1, 1]
    P <- as.double(obj$fn(at)); M <- vc_value(x)
    if (length(P) == 2L) P <- c(P, 0)
    if (obj$m == 2L) p <- plot(vc_curve(.vc3_curve3(function(t) obj$fn(t), 2L), obj$t_range))
    for (i in 1:3) p <- vc_add_vector(p, P, M[i, ], color = .vc3_pal[[c("accent", "good", "other")[i]]],
                                      name = c("T", "N", "B")[i])
    return(p)
  }
  if (!is.null(geo)) return(plot(geo))
  if (inherits(x, "vc_critical_points") && inherits(obj, "vc_scalar_field") && obj$n == 2L &&
      !is.null(x$table) && all(obj$vars %in% names(x$table))) {
    tb <- x$table
    w <- if (nrow(tb)) range(tb[[1]]) + c(-1, 1) else c(-2, 2)
    h <- if (nrow(tb)) range(tb[[2]]) + c(-1, 1) else c(-2, 2)
    p <- plot(obj, region = vc_rectangle(w, h), type = "contour")
    for (i in seq_len(nrow(tb))) p <- vc_add_point(p, c(tb[[1]][i], tb[[2]][i]), label = tb$classification[i])
    return(p)
  }
  if (is.null(obj) || !inherits(obj, "vc_object")) {
    .vc3_stop("Este resultado no tiene un gr\u00e1fico.", "This result has no plot.")
  }
  if (inherits(obj, "vc_scalar_field") && obj$n == 2L) {
    pts <- x$points
    region <- if (!is.null(pts)) {
      c0 <- colMeans(pts); half <- max(1, apply(pts, 2, function(z) diff(range(z))))
      vc_rectangle(c0[1] + c(-1.5, 1.5) * half, c0[2] + c(-1.5, 1.5) * half)
    }
    p <- plot(obj, region = region, type = "contour")
  } else if (inherits(obj, "vc_scalar_field") && obj$n == 1L && !is.null(x$points)) {
    p <- plot(obj, region = range(x$points) + c(-2, 2))
  } else p <- plot(obj)
  if (!is.null(x$points) && ncol(x$points) <= 2L) {
    for (i in seq_len(nrow(x$points))) {
      q <- x$points[i, ]
      if (length(q) == 1L) q <- c(q, obj$fn(q))
      if (inherits(obj, "vc_curve")) q <- as.double(obj$fn(x$points[i, 1]))[seq_len(min(2L, obj$m))]
      p <- vc_add_point(p, q)
    }
    if (x$operation %in% c("gradient", "directional") && inherits(obj, "vc_scalar_field") && obj$n == 2L &&
        is.numeric(x$values[[1]])) {
      for (i in seq_len(nrow(x$points))) {
        g <- x$values[[i]]
        if (length(g) == 2L) p <- vc_add_vector(p, x$points[i, ], g, color = .vc3_pal[["accent"]],
                                                name = paste0("\u2207", obj$symbol))
      }
    }
  }
  p
}

# ---- layers and theme ------------------------------------------------------------

.vc3_is3d <- function(p) {
  b <- tryCatch(plotly::plotly_build(p)$x$data, error = function(e) list())
  any(vapply(b, function(tr) (tr$type %||% "") %in% c("surface", "scatter3d", "cone", "mesh3d"), logical(1)))
}

#' Add layers to a plot
#'
#' Each function takes a plotly object (for example from [plot()]) and returns
#' it with one more layer, so they chain with `|>`:
#' `plot(f, type = "contour") |> vc_add_point(c(1, 1)) |> vc_add_vector(c(1, 1), c(2, 2))`.
#' The layer is drawn in 3D when the plot is 3D or the point has three
#' coordinates.
#'
#' @param p A plotly object.
#' @param at,from A point.
#' @param v A vector (drawn from `from`).
#' @param curve A [vc_curve()].
#' @param surface A [vc_surface()] or a two-variable scalar field (its graph).
#' @param field A vector field.
#' @param region Window for `field`.
#' @param label Text shown next to the point.
#' @param name Legend entry.
#' @param color Color.
#' @param opacity Surface opacity.
#' @param n Number of sample points.
#' @return The plotly object with the new layer.
#' @examples
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'   f <- vc_scalar_field(\(x, y) x^2 + y^2)
#'   plot(f, type = "contour") |>
#'     vc_add_point(c(1, 1), label = "a") |>
#'     vc_add_vector(c(1, 1), c(2, 2), name = "gradient")
#'   plot(vc_curve(\(t) c(cos(t), sin(t), t), c(0, 2 * pi))) |>
#'     vc_add_vector(c(1, 0, 0), c(0, 1, 1), name = "r'(0)")
#' }
#' @name vc_layers
NULL

#' @rdname vc_layers
#' @export
vc_add_point <- function(p, at, label = NULL, color = "#222222", name = NULL) {
  .vc3_need_plotly()
  q <- .vc3_vec(at, "at")
  name <- name %||% label %||% .vc3_format_value(q)
  if (length(q) == 3L || .vc3_is3d(p)) {
    if (length(q) == 2L) q <- c(q, 0)
    return(plotly::add_trace(p, x = q[1], y = q[2], z = q[3], type = "scatter3d",
                             mode = if (is.null(label)) "markers" else "markers+text", text = label,
                             textposition = "top center", name = name, marker = list(color = color, size = 5),
                             inherit = FALSE))
  }
  plotly::add_trace(p, x = q[1], y = q[2], type = "scatter", mode = if (is.null(label)) "markers" else "markers+text",
                    text = label, textposition = "top center", name = name,
                    marker = list(color = color, size = 10), inherit = FALSE)
}

#' @rdname vc_layers
#' @export
vc_add_vector <- function(p, from, v, color = .vc3_pal[["accent"]], name = "v") {
  .vc3_need_plotly()
  a <- .vc3_vec(from, "from"); d <- .vc3_vec(v, "v")
  if (length(a) != length(d)) .vc3_stop("'from' y 'v' deben tener la misma dimensi\u00f3n.", "'from' and 'v' must have the same dimension.")
  if (length(a) == 3L || .vc3_is3d(p)) {
    if (length(a) == 2L) { a <- c(a, 0); d <- c(d, 0) }
    b <- a + d
    p <- plotly::add_trace(p, x = c(a[1], b[1]), y = c(a[2], b[2]), z = c(a[3], b[3]), type = "scatter3d",
                           mode = "lines", line = list(color = color, width = 6), name = name, inherit = FALSE)
    return(plotly::add_trace(p, type = "cone", x = b[1], y = b[2], z = b[3], u = d[1], v = d[2], w = d[3],
                             anchor = "tip", sizemode = "absolute", sizeref = 0.25 * sqrt(sum(d^2)),
                             colorscale = list(c(0, color), c(1, color)), showscale = FALSE, name = name,
                             inherit = FALSE))
  }
  ar <- .vc3_arrows2(matrix(a, 1), matrix(d, 1), 1)
  plotly::add_trace(p, x = ar$x, y = ar$y, type = "scatter", mode = "lines", name = name,
                    line = list(color = color, width = 3), inherit = FALSE)
}

#' @rdname vc_layers
#' @export
vc_add_curve <- function(p, curve, color = .vc3_pal[["accent"]], name = NULL, n = 301L) {
  .vc3_need_plotly()
  .vc3_require_curve(curve, "vc_add_curve()")
  S <- .vc3_curve_points(curve, n)
  name <- name %||% curve$rule %||% curve$symbol
  if (curve$m == 3L || .vc3_is3d(p)) {
    z <- if (curve$m == 3L) S$P[, 3] else rep(0, nrow(S$P))
    return(plotly::add_trace(p, x = S$P[, 1], y = S$P[, 2], z = z, type = "scatter3d", mode = "lines",
                             line = list(color = color, width = 5), name = name, inherit = FALSE))
  }
  plotly::add_trace(p, x = S$P[, 1], y = S$P[, 2], type = "scatter", mode = "lines",
                    line = list(color = color, width = 3), name = name, inherit = FALSE)
}

#' @rdname vc_layers
#' @export
vc_add_surface <- function(p, surface, region = NULL, color = .vc3_pal[["other"]], opacity = 0.6,
                           name = NULL, n = 40L) {
  .vc3_need_plotly()
  if (inherits(surface, "vc_scalar_field") || is.function(surface)) {
    f <- .vc3_as_field(surface)
    w <- .vc3_window2(f, region)
    R <- w$region %||% vc_rectangle(w$xlim, w$ylim)
    surface <- vc_graph_surface(f, R)
  }
  if (!inherits(surface, "vc_surface")) .vc3_stop("'surface' debe ser una superficie.", "'surface' must be a surface.")
  G <- .vc3_param_grid(function(q) surface$fn(q), surface$u_range, surface$v_range, n, n)
  .vc3_add_patch(p, G, color, opacity, name %||% surface$rule %||% "s")
}

#' @rdname vc_layers
#' @export
vc_add_field <- function(p, field, region = NULL, color = .vc3_pal[["grid"]], n = NULL) {
  .vc3_need_plotly()
  q <- plot(.vc3_as_field(field), region = region, n = n, color = color)
  b <- plotly::plotly_build(q)$x$data
  for (tr in b) {
    if ((tr$type %||% "") %in% c("surface", "contour", "heatmap", "cone")) tr$showscale <- FALSE
    if (identical(tr$mode, "lines")) tr$marker <- NULL
    if (!is.null(tr$marker)) tr$marker$showscale <- FALSE
    p <- do.call(plotly::add_trace, c(list(p), tr[setdiff(names(tr), c("xaxis", "yaxis", "scene"))],
                                      list(inherit = FALSE)))
  }
  p
}

#' Common look for plots
#'
#' Applies the package look (font, background, grid) to any plotly object.
#' Being plain plotly settings, everything can be changed afterwards with
#' `plotly::layout()`.
#'
#' @param p A plotly object.
#' @param base_size Font size.
#' @param font Font family.
#' @param background Background color.
#' @param grid Show grid lines.
#' @return The plotly object.
#' @examples
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'   plot(vc_scalar_field(\(x) sin(x))) |> vc_theme(base_size = 16)
#' }
#' @export
vc_theme <- function(p, base_size = 13, font = "Arial, sans-serif", background = "white", grid = TRUE) {
  .vc3_need_plotly()
  ax <- list(showgrid = grid, gridcolor = "#e5e5e5", zerolinecolor = "#bbbbbb")
  plotly::layout(p, font = list(family = font, size = base_size), paper_bgcolor = background,
                 plot_bgcolor = background, xaxis = ax, yaxis = ax,
                 scene = list(xaxis = ax, yaxis = ax, zaxis = ax),
                 legend = list(orientation = "h", y = -0.12))
}

# ---- ggplot2 -----------------------------------------------------------------------

#' Static plots with ggplot2
#'
#' `autoplot()` methods for documents and printed material: scalar fields of
#' one variable (curve) or two (filled contours), plane curves, plane vector
#' fields and plane regions. Interactive plots are made with [plot()].
#'
#' @param object A scalar field, curve, vector field or plane region.
#' @param region,n See [plot()].
#' @param ... Unused.
#' @return A ggplot object.
#' @name vc_autoplot
NULL

.vc3_need_gg <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .vc3_stop("autoplot() necesita el paquete 'ggplot2'.", "autoplot() needs the 'ggplot2' package.")
  }
}

#' @rdname vc_autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.vc_object <- function(object, region = NULL, n = NULL, ...) {
  .vc3_need_gg()
  x <- object
  title <- x$rule %||% .vc3_rule_text(x)
  if (inherits(x, "vc_scalar_field") && x$n == 1L) {
    lim <- .vc3_window1(x, region)
    xs <- seq(lim[1], lim[2], length.out = n %||% 401L)
    d <- data.frame(x = xs, y = vapply(xs, .vc3_safe(x$fn), numeric(1)))
    return(ggplot2::ggplot(d, ggplot2::aes(x, y)) + ggplot2::geom_line(colour = .vc3_pal[["main"]]) +
             ggplot2::labs(title = title, x = x$vars, y = x$symbol))
  }
  if (inherits(x, "vc_scalar_field") && x$n == 2L) {
    w <- .vc3_window2(x, region)
    k <- n %||% 80L
    d <- expand.grid(x = seq(w$xlim[1], w$xlim[2], length.out = k), y = seq(w$ylim[1], w$ylim[2], length.out = k))
    f <- .vc3_safe(x$fn)
    d$z <- vapply(seq_len(nrow(d)), function(i) {
      p <- c(d$x[i], d$y[i])
      if (!is.null(w$region) && !.vc3_inside(w$region, p)) NA_real_ else f(p)
    }, numeric(1))
    return(ggplot2::ggplot(d, ggplot2::aes(x, y, z = z)) +
             ggplot2::geom_contour_filled(na.rm = TRUE) + ggplot2::coord_equal() +
             ggplot2::labs(title = title, x = x$vars[1], y = x$vars[2], fill = x$symbol))
  }
  if (inherits(x, "vc_curve") && x$m == 2L) {
    S <- .vc3_curve_points(x, n %||% 301L)
    d <- data.frame(x = S$P[, 1], y = S$P[, 2])
    return(ggplot2::ggplot(d, ggplot2::aes(x, y)) +
             ggplot2::geom_path(colour = .vc3_pal[["main"]], linewidth = 1) + ggplot2::coord_equal() +
             ggplot2::labs(title = title))
  }
  if (inherits(x, "vc_vector_field") && identical(x$m, 2L)) {
    w <- .vc3_window2(x, region)
    k <- n %||% 15L
    d <- expand.grid(x = seq(w$xlim[1], w$xlim[2], length.out = k), y = seq(w$ylim[1], w$ylim[2], length.out = k))
    Fs <- .vc3_safe(x$fn)
    V <- t(vapply(seq_len(nrow(d)), function(i) { v <- Fs(c(d$x[i], d$y[i])); if (length(v) == 2L) v else c(NA, NA) },
                  numeric(2)))
    s <- 0.85 * min(diff(w$xlim), diff(w$ylim)) / (k - 1) / max(sqrt(rowSums(V^2)), na.rm = TRUE)
    d$xend <- d$x + s * V[, 1]; d$yend <- d$y + s * V[, 2]; d$mag <- sqrt(rowSums(V^2))
    return(ggplot2::ggplot(stats::na.omit(d)) +
             ggplot2::geom_segment(ggplot2::aes(x, y, xend = xend, yend = yend,
                                                colour = mag),
                                   arrow = ggplot2::arrow(length = ggplot2::unit(0.12, "cm"))) +
             ggplot2::coord_equal() + ggplot2::labs(title = title, colour = paste0("|", x$symbol, "|")))
  }
  .vc3_stop("autoplot() admite campos escalares de 1 o 2 variables, curvas planas y campos planos; use plot() para 3D.",
            "autoplot() supports scalar fields of 1 or 2 variables, plane curves and plane fields; use plot() for 3D.")
}

#' @rdname vc_autoplot
#' @exportS3Method ggplot2::autoplot
autoplot.vc_region <- function(object, n = 400L, ...) {
  .vc3_need_gg()
  if (object$dim != 2L) .vc3_stop("autoplot() dibuja regiones planas; use plot() para s\u00f3lidos.",
                                  "autoplot() draws plane regions; use plot() for solids.")
  S <- .vc3_curve_points(vc_boundary(object), n)
  d <- data.frame(x = S$P[, 1], y = S$P[, 2])
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_polygon(fill = .vc3_pal[["good"]], alpha = 0.35, colour = .vc3_pal[["good"]]) +
    ggplot2::coord_equal() + ggplot2::labs(title = format(object, plain = TRUE))
}
