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
#' * Results: the picture of the operation (Newton iterations, Riemann
#'   rectangles, critical points, integration regions, theorems, ...). Triple
#'   integrals, work along a curve and Gauss' theorem have their own pictures;
#'   the others reuse the version 2.0 drawings. Every plot gets the same finish:
#'   title on the left with any caveat as a grey subtitle, legend at the side
#'   with each entry once, equal axes that fill the panel and 3D boxes whose
#'   proportions are compressed when one axis is much longer than the others.
#'   With `steps = TRUE` the operations that have a
#'   sequence (Newton, Riemann sums, secants, accumulation, stationary point
#'   search, solids of revolution) are animated step by step. For Riemann
#'   sums the animation refines the partition (n = 1, 2, 4, ..., 64 in one
#'   variable, up to 16 x 16 in two) and shows the sum next to the integral;
#'   a Riemann result computed with several `n` animates those values.
#' * Streamlines ([vc_streamline()], in 2D or 3D) are drawn over their field;
#'   add more with `vc_add_curve()`.
#'
#' @param x The object, region or result to plot.
#' @param region Plotting window: a region, or for one variable a vector
#'   `c(a, b)`.
#' @param type For two-variable scalar fields: `"surface"`, `"contour"` or
#'   `"heatmap"`.
#' @param n Number of sample points per direction.
#' @param steps `TRUE` to animate step by step, or the number of steps of
#'   the animation (for example `steps = 20`). Animated: results of Newton,
#'   Riemann sums, secants, accumulation, revolution, limits, critical points
#'   and concavity (a sliding tangent), derivatives in one variable, arc
#'   length (polygonal lines), work along a curve, Frenet frames and
#'   osculating circles, divergence (a ring of particles) and curl (a paddle
#'   wheel) at a point; Taylor polynomials (growing order); curves (a moving
#'   point); vector fields (particles carried by the flow); Cartesian solids
#'   and triple integrals over them (sections swept in the order of
#'   integration, as in Fubini's theorem).
#' @param speed Speed of the animation: 1 is about 0.8 seconds per step, 2 is
#'   twice as fast.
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
  if (!is.finite(lim[1]) && !is.finite(lim[2])) lim <- c(-3, 3)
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
  .vc3_finish(.vc3_draw_scalar_field(x, region = region, type = type, n = n, color = color, opacity = opacity))
}

.vc3_draw_scalar_field <- function(x, y = NULL, region = NULL, type = c("surface", "contour", "heatmap"),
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
plot.vc_taylor <- function(x, y = NULL, region = NULL, n = NULL, steps = FALSE, speed = 1, ...) {
  k <- .vc3_steps_arg(steps)
  if (!is.null(k) && x$n == 1L) return(.vc3_finish(.vc3_anim_taylor(x, k, .vc3_speed_ms(speed), region)))
  .vc3_finish(.vc3_draw_taylor(x, region = region, n = n, ...))
}

.vc3_draw_taylor <- function(x, y = NULL, region = NULL, n = NULL, ...) {
  .vc3_need_plotly()
  if (x$n != 1L) return(.vc3_draw_scalar_field(x, region = region, n = n))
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
plot.vc_vector_field <- function(x, y = NULL, region = NULL, n = NULL, color = .vc3_pal[["main"]],
                                 steps = FALSE, speed = 1, ...) {
  k <- .vc3_steps_arg(steps)
  p <- .vc3_draw_vector_field(x, region = region, n = n, color = if (is.null(k)) color else "#9aa5b8")
  if (!is.null(k)) {
    m <- .vc3_square(x, "plot()")
    w <- if (m == 2L) { ww <- .vc3_window2(x, region); list(ww$xlim, ww$ylim) } else
      if (inherits(region, "vc_region") && region$dim == 3L) list(region$xlim, region$ylim, region$zlim) else
        rep(list(c(-2, 2)), 3)
    p <- .vc3_anim_particles(p, x, w, k, .vc3_speed_ms(speed))
  }
  .vc3_finish(p)
}

.vc3_draw_vector_field <- function(x, y = NULL, region = NULL, n = NULL, color = .vc3_pal[["main"]], ...) {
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
    par <- x$parent
    if (identical(x$operation, "gradient") && inherits(par, "vc_scalar_field") && par$n == 2L) {
      xs <- seq(w$xlim[1], w$xlim[2], length.out = 60); ys <- seq(w$ylim[1], w$ylim[2], length.out = 60)
      fp <- .vc3_safe(par$fn)
      Z <- outer(ys, xs, Vectorize(function(b, a) fp(c(a, b))))
      p <- plotly::add_trace(p, x = xs, y = ys, z = Z, type = "contour", showscale = FALSE, inherit = FALSE,
                             contours = list(coloring = "lines", showlabels = TRUE), ncontours = 14,
                             colorscale = list(c(0, .vc3_pal[["other"]]), c(1, .vc3_pal[["other"]])),
                             line = list(width = 1.2), name = paste0(.vc3_txt("curvas de nivel de ", "level curves of "), par$symbol),
                             hoverinfo = "skip")
      title <- paste0(title, .vc3_caveat("El gradiente cruza perpendicularmente las curvas de nivel y apunta hacia donde f crece.",
                                         "The gradient crosses the level curves at right angles and points where f grows."))
    }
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
plot.vc_curve <- function(x, y = NULL, region = NULL, n = 301L, color = .vc3_pal[["main"]],
                          steps = FALSE, speed = 1, ...) {
  k <- .vc3_steps_arg(steps)
  p <- .vc3_draw_curve(x, region = region, n = n, color = color)
  if (!is.null(k)) p <- .vc3_anim_curve(p, x, k, .vc3_speed_ms(speed))
  .vc3_finish(p)
}

.vc3_draw_curve <- function(x, y = NULL, region = NULL, n = 301L, color = .vc3_pal[["main"]], ...) {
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
    p <- .vc3_field_behind(p, x, S$P)
    return(plotly::layout(p, title = title, xaxis = list(title = "x"),
                          yaxis = list(title = "y", scaleanchor = "x")))
  }
  p <- plotly::plot_ly(x = S$P[, 1], y = S$P[, 2], z = S$P[, 3], type = "scatter3d", mode = "lines",
                       text = hover, name = x$symbol, line = list(color = color, width = 6))
  p <- plotly::add_trace(p, x = S$P[1, 1], y = S$P[1, 2], z = S$P[1, 3], type = "scatter3d", mode = "markers",
                         name = paste0("t = ", .vc3_num(S$t[1])), marker = list(color = color, size = 4), inherit = FALSE)
  p <- .vc3_field_behind(p, x, S$P)
  .vc3_axes3(p, title)
}

# A streamline carries its field: draw the field faintly around it.
.vc3_field_behind <- function(p, x, P) {
  F <- x$field
  if (!inherits(F, "vc_vector_field")) return(p)
  m <- ncol(P)
  box <- lapply(seq_len(m), function(j) {
    r <- range(P[, j], na.rm = TRUE); w <- max(diff(r), 1e-6); r + c(-0.2, 0.2) * w
  })
  k <- if (m == 2L) 13L else 5L
  G <- as.matrix(expand.grid(lapply(box, function(r) seq(r[1], r[2], length.out = k))))
  Fs <- .vc3_safe(F$fn)
  V <- t(vapply(seq_len(nrow(G)), function(i) { v <- Fs(G[i, ]); if (length(v) == m) v else rep(NA_real_, m) },
                numeric(m)))
  ok <- stats::complete.cases(V)
  G <- G[ok, , drop = FALSE]; V <- V[ok, , drop = FALSE]
  if (!nrow(G)) return(p)
  nm <- paste0(.vc3_txt("campo ", "field "), F$symbol)
  if (m == 2L) {
    mag <- sqrt(rowSums(V^2))
    cell <- min(vapply(box, diff, numeric(1))) / (k - 1)
    a <- .vc3_arrows2(G, V, if (any(mag > 0)) 0.8 * cell / max(mag) else 1)
    return(plotly::add_trace(p, x = a$x, y = a$y, type = "scatter", mode = "lines", name = nm, hoverinfo = "skip",
                             line = list(color = "#9aa5b8", width = 1), inherit = FALSE))
  }
  plotly::add_trace(p, type = "cone", x = G[, 1], y = G[, 2], z = G[, 3], u = V[, 1], v = V[, 2], w = V[, 3],
                    sizemode = "scaled", sizeref = 0.5, anchor = "tail", showscale = FALSE, opacity = 0.35,
                    colorscale = list(c(0, "#9aa5b8"), c(1, "#9aa5b8")), name = nm, showlegend = TRUE,
                    hoverinfo = "skip", inherit = FALSE)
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

.vc3_add_patch <- function(p, G, color, opacity, name, showscale = FALSE, legend = TRUE) {
  plotly::add_trace(p, x = G$x, y = G$y, z = G$z, type = "surface", opacity = opacity, name = name,
                    showlegend = legend, legendgroup = name,
                    showscale = showscale, colorscale = list(c(0, color), c(1, color)),
                    surfacecolor = matrix(0, nrow(G$z), ncol(G$z)), hoverinfo = "x+y+z+name",
                    inherit = FALSE)
}

#' @rdname vc_plot
#' @export
plot.vc_surface <- function(x, y = NULL, n = 40L, color = NULL, opacity = 0.85, ...) {
  .vc3_finish(.vc3_draw_surface(x, n = n, color = color, opacity = opacity))
}

.vc3_draw_surface <- function(x, y = NULL, n = 40L, color = NULL, opacity = 0.85, ...) {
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
plot.vc_region <- function(x, y = NULL, n = 30L, color = .vc3_pal[["good"]], opacity = 0.35,
                           steps = FALSE, speed = 1, ...) {
  k <- .vc3_steps_arg(steps)
  if (!is.null(k)) {
    if (x$dim != 3L) {
      .vc3_stop("La animaci\u00f3n por cortes es para s\u00f3lidos.", "The slicing animation is for solids.")
    }
    return(.vc3_finish(.vc3_anim_slices(x, k, .vc3_speed_ms(speed))))
  }
  .vc3_finish(.vc3_draw_region(x, n = n, color = color, opacity = opacity))
}

.vc3_draw_region <- function(x, y = NULL, n = 30L, color = .vc3_pal[["good"]], opacity = 0.35, ...) {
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
  faces <- .vc3_solid_faces(x, n)
  for (i in seq_along(faces)) p <- .vc3_add_patch(p, faces[[i]], color, opacity, title, legend = FALSE)
  edge <- function(G, a) {
    rows <- list(G[[a]][1, ], G[[a]][nrow(G[[a]]), ], G[[a]][, 1], G[[a]][, ncol(G[[a]])])
    unlist(lapply(rows, function(v) c(v, NA)))
  }
  ex <- unlist(lapply(faces, edge, "x")); ey <- unlist(lapply(faces, edge, "y")); ez <- unlist(lapply(faces, edge, "z"))
  p <- plotly::add_trace(p, x = ex, y = ey, z = ez, type = "scatter3d", mode = "lines", showlegend = FALSE,
                         line = list(color = color, width = 3), hoverinfo = "skip", inherit = FALSE)
  .vc3_axes3(p, title)
}

# Faces of a solid as parametric grids.
.vc3_solid_faces <- function(R, n) {
  if (R$kind == "cuboid") {
    base <- vc_rectangle(R$xlim, R$ylim)
    R <- list(kind = "solid", base = base, bottom = local({ z <- R$zlim[1]; function(x, y) z }),
              top = local({ z <- R$zlim[2]; function(x, y) z }))
  }
  if (R$kind == "solid_limits") {
    S <- list(kind = "solid", base = R$base, bottom = R$in_lo, top = R$in_hi)
    idx <- match(rev(R$order), c("x", "y", "z"))
    return(lapply(.vc3_solid_faces(S, n), function(G) {
      out <- G
      out[c("x", "y", "z")[idx]] <- G[c("x", "y", "z")]
      out
    }))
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
plot.vc_result <- function(x, y = NULL, steps = FALSE, speed = 1, ...) {
  .vc3_need_plotly()
  k <- .vc3_steps_arg(steps)
  ms <- .vc3_speed_ms(speed)
  anim <- !is.null(k)
  obj <- x$object
  if (anim) {
    special <- .vc3_plot_steps(x, k, ms)
    if (!is.null(special)) return(.vc3_finish(special))
  }
  raw <- if (length(x$raw)) x$raw[[1]] else NULL
  type <- if (is.list(raw)) raw$type %||% "" else ""
  f1 <- function(z) obj$fn(z)
  native <- .vc3_plot_native(x, raw, type, k, ms)
  if (!is.null(native)) return(.vc3_finish(if (anim) .vc3_retime(native, k, ms) else native))
  out <- switch(type,
    newton = .vc2_plot_newton(raw, f1, animate = anim, ...),
    newton_system = if (obj$n == 2L) .vc2_plot_newton_system(raw, .vc3_fv(obj), animate = anim, ...),
    critical_points = .vc2_plot_critical_points(raw, f1, ...),
    stationary_points = if (obj$n == 2L) .vc2_plot_stationary(raw, .vc3_fv(obj), animate = anim, ...),
    concavity = .vc2_plot_concavity(raw, f1, ...),
    lagrange = if (obj$n == 2L) .vc2_plot_lagrange(raw, .vc3_fv(obj), .vc3_fv(x$constraint$field), ...),
    related_rates = if (obj$n == 2L) .vc2_plot_related_rates(raw, .vc3_fv(obj), ...),
    riemann = .vc2_plot_riemann(raw, f1, animate = anim, ...),
    riemann_convergence = .vc2_plot_riemann(.vc2_riemann(f1, x$region$xlim, n = max(x$n), method = x$rule),
                                            f1, animate = anim, ...),
    riemann2d = .vc2_plot_riemann2d(raw, ...),
    riemann2d_convergence = .vc2_plot_riemann2d(.vc3_riemann2d_last(x), ...),
    fundamental = .vc3_plot_accumulate(x, raw, f1, anim, ...),
    secant = .vc2_plot_secant(raw, f1, ...),
    secant_convergence = .vc2_plot_secant_convergence(raw, f1, animate = anim, ...),
    limit = .vc2_plot_limit(raw, f1, ...),
    integral = .vc2_plot_integral(raw, f1, ...),
    double_integral = .vc2_plot_double_integral(raw, ...),
    polar_integral = .vc2_plot_polar_integral(raw, ...),
    triple_integral = .vc2_plot_triple_integral(raw, ...),
    cylindrical_integral = .vc2_plot_cylindrical_integral(raw, ...),
    spherical_integral = .vc2_plot_spherical_integral(raw, ...),
    line_integral = .vc2_plot_line_integral(raw, ...),
    gauss = .vc2_plot_gauss(raw, ...),
    revolution = plotly::layout(.vc2_plot_revolution(raw, f1, x$inner_fn, animate = anim,
                                                     sections = if (anim) seq(raw$interval[1], raw$interval[2],
                                                                              length.out = .vc3_nsteps(k, 20L)),
                                                     ...),
                                title = paste0("V = ", .vc3_num(x$value[[1]]), " (", raw$method %||% "", ")")),
    NULL)
  if (!is.null(out)) return(.vc3_finish(if (anim) .vc3_retime(out, k, ms) else out))
  .vc3_finish(.vc3_plot_fallback(x))
}

# Animations of results that have no static counterpart in the switch below.
.vc3_plot_steps <- function(x, k, ms) {
  obj <- x$object
  if (inherits(x, c("vc_frenet", "vc_osculating")) && inherits(obj, "vc_curve")) return(.vc3_anim_frenet(obj, k, ms))
  if (identical(x$operation, "arc_length") && inherits(obj, "vc_curve")) return(.vc3_anim_arc(x, k, ms))
  pts <- x$points
  if (identical(x$operation, "divergence") && inherits(obj, "vc_vector_field") && !is.null(pts) && nrow(pts) >= 1L) {
    return(.vc3_anim_divergence(x, k, ms))
  }
  if (identical(x$operation, "curl") && inherits(obj, "vc_vector_field") && !is.null(pts) && nrow(pts) >= 1L) {
    return(.vc3_anim_curl(x, k, ms))
  }
  if (identical(x$operation, "derivative") && inherits(obj, "vc_scalar_field") && obj$n == 1L && !is.null(pts)) {
    lim <- range(pts) + c(-2, 2)
    return(.vc3_anim_tangent(.vc3_base1(obj, lim), obj, lim, k, ms))
  }
  NULL
}

# Native pictures for results whose 2.0 plot is hard to read.
.vc3_plot_native <- function(x, raw, type, steps = NULL, ms = 800) {
  if (type %in% c("triple_integral", "cylindrical_integral", "spherical_integral") ||
      (identical(x$operation, "integral") && inherits(x$domain, "vc_region") && x$domain$dim == 3L)) {
    if (!inherits(x$domain, "vc_region")) return(NULL)
    if (!is.null(steps) && !is.null(.vc3_as_limits(x$domain)) && inherits(x$object, "vc_scalar_field")) {
      obj <- x$object
      return(.vc3_anim_slices(x$domain, steps, ms, f = function(v) obj$fn(stats::setNames(v, obj$vars)),
                              value = as.double(x$value), symbol = obj$symbol))
    }
    p <- .vc3_draw_region(x$domain, opacity = 0.45)
    return(plotly::layout(p, title = paste0(x$label, " \u2248 ", .vc3_num(x$value))))
  }
  if (type == "line_integral" && identical(raw$kind, "work") && inherits(x$curve, "vc_curve")) {
    return(if (is.null(steps)) .vc3_plot_work(x) else .vc3_anim_work(x, steps, ms))
  }
  if (type == "gauss" && inherits(x$geometry, "vc_cuboid")) return(.vc3_plot_gauss(x, raw))
  obj <- x$object
  one <- inherits(obj, "vc_scalar_field") && obj$n == 1L
  if (type %in% c("riemann", "riemann_convergence") && one) return(.vc3_plot_riemann1(x, steps, ms))
  if (type %in% c("riemann2d", "riemann2d_convergence") && !is.null(x$grid)) return(.vc3_plot_riemann2(x, steps, ms))
  if (one && type == "newton") return(.vc3_plot_newton1(x, raw, steps))
  if (one && type == "limit") {
    p <- .vc3_plot_limit(x, raw)
    return(if (is.null(steps)) p else .vc3_anim_limit(p, x, raw, steps, ms))
  }
  if (one && type %in% c("concavity", "critical_points")) {
    p <- if (type == "concavity") .vc3_plot_concavity(x, raw) else .vc3_plot_critical1(x, raw)
    return(if (is.null(steps)) p else .vc3_anim_tangent(p, obj, raw$interval, steps, ms))
  }
  NULL
}

# Turn a built plotly object into an animation: 'frames' is a list of lists of
# traces that replace the traces at positions 'traces' (0-based).
.vc3_animate <- function(b, frames, labels, traces, prefix, redraw = FALSE, ms = 900) {
  # A full redraw keeps contour and heat-map layers visible during playback
  # (plotly's fast path only redraws scatter traces).
  if (!redraw) redraw <- any(vapply(b$x$data, function(tr) !(tr$type %||% "scatter") %in% c("scatter", "scattergl"),
                                    logical(1)))
  arr <- function(tr) {
    for (k in intersect(c("x", "y", "z", "text", "i", "j", "k", "facecolor"), names(tr))) tr[[k]] <- I(tr[[k]])
    tr
  }
  b$x$frames <- lapply(seq_along(frames), function(i)
    list(name = labels[i], data = lapply(frames[[i]], arr), traces = as.list(traces)))
  step <- function(lab) list(method = "animate", label = lab,
                             args = list(list(lab), list(mode = "immediate", frame = list(duration = ms, redraw = redraw),
                                                         transition = list(duration = 0))))
  b$x$layout$sliders <- list(list(active = 0, x = 0.16, len = 0.84, y = 0, yanchor = "top", pad = list(t = 40),
                                  currentvalue = list(prefix = prefix, font = list(color = "#444444", size = 12)),
                                  steps = lapply(labels, step)))
  b$x$layout$updatemenus <- list(list(type = "buttons", showactive = FALSE, x = 0, y = 0, xanchor = "left",
                                      yanchor = "top", pad = list(t = 45, r = 10),
                                      buttons = list(list(label = "Play", method = "animate",
                                                          args = list(NULL, list(fromcurrent = TRUE,
                                                                                 frame = list(duration = ms, redraw = redraw),
                                                                                 transition = list(duration = 0)))))))
  b$x$layout$margin$b <- 110
  b
}

.vc3_g <- function(v) if (abs(v) < 1e-12) "0" else trimws(formatC(v, digits = 6, format = "g"))

.vc3_riemann_ns <- function(x, steps) {
  if (length(x$n) > 1L) return(sort(unique(x$n)))
  if (is.null(steps)) return(x$n)
  if (!is.na(steps)) return(seq_len(min(steps, if (x$object$n == 2L) 30L else 200L)))
  ns <- c(1L, 2L, 4L, 8L, 16L, 32L, 64L)
  sort(unique(c(ns[ns <= max(64L, x$n)], x$n)))
}

# One-variable Riemann sums: rectangles over the curve; with steps = TRUE (or
# several n) the number of rectangles grows and the sum approaches the integral.
.vc3_plot_riemann1 <- function(x, steps = NULL, ms = 800) {
  obj <- x$object
  f1 <- .vc3_f1(obj)
  I <- x$region$xlim
  ns <- .vc3_riemann_ns(x, steps)
  ref <- x$reference
  sums <- lapply(ns, function(n) .vc2_riemann(f1, I, n = n, method = x$rule))
  rects <- function(tb, keep) {
    tb <- tb[keep, , drop = FALSE]
    if (!nrow(tb)) return(list(x = NA_real_, y = NA_real_))
    list(x = as.vector(rbind(tb$left, tb$left, tb$right, tb$right, tb$left, NA)),
         y = as.vector(rbind(0, tb$value, tb$value, 0, 0, NA)))
  }
  S <- .vc3_curve1(obj, I)
  yr <- range(c(0, S$y, unlist(lapply(sums, function(s) s$table$value))), na.rm = TRUE)
  ytop <- yr[2] + 0.12 * diff(yr)
  info <- function(i) {
    paste0("n = ", ns[i], "   S = ", .vc3_g(sums[[i]]$estimate),
           if (!is.null(ref)) paste0("   \u222b = ", .vc3_g(ref)))
  }
  traces_for <- function(i) {
    tb <- sums[[i]]$table
    pos <- rects(tb, tb$value >= 0); neg <- rects(tb, tb$value < 0)
    list(list(x = pos$x, y = pos$y, type = "scatter", mode = "lines", fill = "toself",
              fillcolor = .vc3_rgba(.vc3_pal[["good"]], 0.35), line = list(color = .vc3_pal[["good"]], width = 1),
              name = .vc3_txt("aporte positivo", "positive part"), hoverinfo = "skip"),
         list(x = neg$x, y = neg$y, type = "scatter", mode = "lines", fill = "toself",
              fillcolor = .vc3_rgba(.vc3_pal[["accent"]], 0.35), line = list(color = .vc3_pal[["accent"]], width = 1),
              name = .vc3_txt("aporte negativo", "negative part"), hoverinfo = "skip"),
         list(x = tb$sample, y = tb$value, type = "scatter", mode = "markers",
              marker = list(color = "#222222", size = if (ns[i] > 32) 3 else 6),
              name = .vc3_txt("punto de muestra", "sample point"),
              text = sprintf("f(%.4g) = %.4g", tb$sample, tb$value), hoverinfo = "text"),
         list(x = I[1], y = ytop, type = "scatter", mode = "text", text = info(i), textposition = "middle right",
              textfont = list(size = 13, color = "#222222"), showlegend = FALSE, hoverinfo = "skip"))
  }
  last <- length(ns)
  start <- if (length(ns) > 1L) 1L else last
  p <- plotly::plot_ly(x = S$x, y = S$y, type = "scatter", mode = "lines", name = .vc3_rule_text(obj),
                       line = list(color = .vc3_pal[["main"]], width = 3))
  for (tr in traces_for(start)) p <- do.call(plotly::add_trace, c(list(p), tr, list(inherit = FALSE)))
  p <- plotly::layout(p, xaxis = list(title = obj$vars), yaxis = list(title = obj$symbol, range = c(yr[1], ytop + 0.06 * diff(yr))),
                      title = paste0(.vc3_txt("Suma de Riemann (", "Riemann sum ("), x$rule, ")",
                                     if (length(ns) == 1L) paste0(", n = ", ns), 
                                     .vc3_caveat("Suma con signo: lo que queda bajo el eje resta.",
                                                 "Signed sum: what lies below the axis subtracts.")))
  b <- plotly::plotly_build(p)
  if (length(ns) > 1L) b <- .vc3_animate(b, lapply(seq_along(ns), traces_for), as.character(ns), 1:4, "n = ", ms = ms)
  b
}

.vc3_prisms <- function(tb, keep) {
  tb <- tb[keep, , drop = FALSE]
  k <- nrow(tb)
  if (!k) return(list(x = numeric(0), y = numeric(0), z = numeric(0), i = integer(0), j = integer(0), k = integer(0)))
  X <- Y <- Z <- numeric(0); I <- J <- K <- integer(0)
  fi <- c(0, 0, 4, 4, 0, 0, 1, 1, 2, 2, 3, 3); fj <- c(1, 2, 5, 6, 1, 5, 2, 6, 3, 7, 0, 4)
  fk <- c(2, 3, 6, 7, 5, 4, 6, 5, 7, 6, 4, 7)
  for (r in seq_len(k)) {
    z <- tb[r, ]
    off <- 8L * (r - 1L)
    X <- c(X, rep(c(z$x0, z$x1, z$x1, z$x0), 2)); Y <- c(Y, rep(c(z$y0, z$y0, z$y1, z$y1), 2))
    Z <- c(Z, rep(0, 4), rep(z$value, 4))
    I <- c(I, fi + off); J <- c(J, fj + off); K <- c(K, fk + off)
  }
  list(x = X, y = Y, z = Z, i = I, j = J, k = K)
}

.vc3_plot_riemann2 <- function(x, steps = NULL, ms = 800) {
  obj <- x$object
  fv <- .vc3_fv(obj)
  g <- x$grid
  ns <- .vc3_riemann_ns(x, steps)
  if (length(x$n) == 1L && identical(steps, NA_integer_)) ns <- ns[ns <= max(16L, x$n)]
  sums <- lapply(ns, function(n) .vc2_riemann2d(fv, g$xlim, g$ylim, nx = n, ny = n, method = x$rule,
                                                lower = g$lower, upper = g$upper))
  zr <- range(c(0, unlist(lapply(sums, function(s) s$table$value))), na.rm = TRUE)
  ref <- x$reference
  traces_for <- function(i) {
    tb <- sums[[i]]$table
    tb <- tb[is.finite(tb$value) & (is.null(tb$inside_fraction) | tb$inside_fraction > 0), , drop = FALSE]
    P <- .vc3_prisms(tb, rep(TRUE, nrow(tb)))
    fc <- rep(ifelse(tb$value >= 0, .vc3_pal[["good"]], .vc3_pal[["accent"]]), each = 12L)
    out <- list(mesh = list(x = P$x, y = P$y, z = P$z, i = P$i, j = P$j, k = P$k, type = "mesh3d",
                            facecolor = fc, opacity = 0.6, flatshading = TRUE, hoverinfo = "skip",
                            name = .vc3_txt("prismas (verde +, rojo \u2212)", "prisms (green +, red \u2212)")))
    out$txt <- list(x = mean(g$xlim), y = mean(g$ylim), z = zr[2] * 1.25 + 1e-9, type = "scatter3d", mode = "text",
                    text = paste0("n = ", ns[i], " \u00d7 ", ns[i], "   S = ", .vc3_g(sums[[i]]$estimate),
                                  if (!is.null(ref)) paste0("   \u222c = ", .vc3_g(ref))),
                    textfont = list(size = 15, color = "#222222"), showlegend = FALSE, hoverinfo = "skip")
    unname(out)
  }
  start <- if (length(ns) > 1L) 1L else length(ns)
  p <- plotly::plot_ly()
  for (tr in traces_for(start)) p <- do.call(plotly::add_trace, c(list(p), tr, list(inherit = FALSE)))
  p <- plotly::layout(p, title = paste0(.vc3_txt("Suma de Riemann doble (", "Double Riemann sum ("), x$rule, ")",
                                        if (length(ns) == 1L) paste0(", n = ", ns, " \u00d7 ", ns),
                                        .vc3_caveat("Prismas con signo sobre la malla; no son cotas de Darboux.",
                                                    "Signed prisms on the grid; not Darboux bounds.")),
                      scene = list(xaxis = list(title = obj$vars[1]), yaxis = list(title = obj$vars[2]),
                                   zaxis = list(title = obj$symbol, range = c(zr[1], zr[2] * 1.35 + 1e-9)),
                                   aspectmode = "cube"))
  b <- plotly::plotly_build(p)
  for (i in seq_along(b$x$data)) b$x$data[[i]]$showlegend <- b$x$data[[i]]$type != "scatter3d"
  if (length(ns) > 1L) b <- .vc3_animate(b, lapply(seq_along(ns), traces_for), as.character(ns), 0:1,
                                         "n = ", redraw = TRUE, ms = ms)
  b
}

.vc3_caveat <- function(es, en) paste0("<br>", .vc3_txt(es, en))

.vc3_curve1 <- function(obj, lim, n = 401L, drop = NULL) {
  xs <- seq(lim[1], lim[2], length.out = n)
  if (!is.null(drop)) xs <- xs[abs(xs - drop) > 1e-12]
  f <- .vc3_safe(obj$fn)
  list(x = xs, y = vapply(xs, function(z) f(z), numeric(1)))
}

.vc3_base1 <- function(obj, lim, drop = NULL, name = NULL) {
  S <- .vc3_curve1(obj, lim, drop = drop)
  p <- plotly::plot_ly(x = S$x, y = S$y, type = "scatter", mode = "lines", name = name %||% .vc3_rule_text(obj),
                       line = list(color = .vc3_pal[["main"]], width = 3), hoverinfo = "x+y")
  plotly::layout(p, xaxis = list(title = obj$vars, zeroline = TRUE), yaxis = list(title = obj$symbol, zeroline = TRUE))
}

# Newton in one variable: each step is the tangent line followed down to the
# x axis, then up to the curve again.
.vc3_plot_newton1 <- function(x, raw, steps = NULL) {
  obj <- x$object
  it <- raw$iterations
  xs <- it$x; fx <- it$fx
  k <- length(xs)
  span <- range(c(xs, raw$estimate))
  pad <- max(0.25 * diff(span), 0.5)
  p <- .vc3_base1(obj, span + c(-pad, pad))
  seg <- function(i) {
    # tangent from (x_i, f_i) to (x_{i+1}, 0), then vertical up to the curve
    list(tx = c(xs[i], xs[i + 1], NA), ty = c(fx[i], 0, NA),
         vx = c(xs[i + 1], xs[i + 1], NA), vy = c(0, fx[i + 1], NA))
  }
  lab <- paste0("x", seq_len(k) - 1L)
  far <- c(TRUE, abs(diff(xs)) > 0.04 * diff(span + c(-pad, pad)))
  lab[!far | seq_len(k) > 4L] <- ""
  hov <- sprintf("x%d = %.8g<br>f(x%d) = %.3g", seq_len(k) - 1L, xs, seq_len(k) - 1L, fx)
  tan_name <- .vc3_txt("tangente hasta el eje", "tangent down to the axis")
  it_name <- .vc3_txt("iteraciones", "iterates")
  if (!is.null(steps) && k > 1L) {
    d <- do.call(rbind, lapply(seq_len(k - 1L), function(j) {
      S <- lapply(seq_len(j), seg)
      data.frame(tx = unlist(lapply(S, `[[`, "tx")), ty = unlist(lapply(S, `[[`, "ty")),
                 vx = unlist(lapply(S, `[[`, "vx")), vy = unlist(lapply(S, `[[`, "vy")), frame = j)
    }))
    pts <- do.call(rbind, lapply(seq_len(k - 1L), function(j)
      data.frame(x = xs[seq_len(j + 1L)], y = fx[seq_len(j + 1L)], text = hov[seq_len(j + 1L)],
                 lab = lab[seq_len(j + 1L)], frame = j)))
    p <- plotly::add_trace(p, data = d, x = ~tx, y = ~ty, frame = ~frame, type = "scatter", mode = "lines",
                           name = tan_name, line = list(color = .vc3_pal[["accent"]], width = 2), inherit = FALSE)
    p <- plotly::add_trace(p, data = d, x = ~vx, y = ~vy, frame = ~frame, type = "scatter", mode = "lines",
                           name = .vc3_txt("de vuelta a la curva", "back to the curve"), hoverinfo = "skip",
                           line = list(color = .vc3_pal[["grid"]], width = 1.5, dash = "dot"), inherit = FALSE)
    p <- plotly::add_trace(p, data = pts, x = ~x, y = ~y, text = ~lab, hovertext = ~text, frame = ~frame,
                           type = "scatter", mode = "markers+text", textposition = "top center", hoverinfo = "text",
                           name = it_name, marker = list(color = .vc3_pal[["accent"]], size = 9), inherit = FALSE)
    p <- plotly::animation_opts(p, frame = 900, transition = 0, redraw = FALSE)
    p <- plotly::animation_slider(p, currentvalue = list(prefix = .vc3_txt("Paso ", "Step ")))
  } else {
    S <- lapply(seq_len(max(k - 1L, 0L)), seg)
    if (length(S)) {
      p <- plotly::add_trace(p, x = unlist(lapply(S, `[[`, "tx")), y = unlist(lapply(S, `[[`, "ty")),
                             type = "scatter", mode = "lines", name = tan_name,
                             line = list(color = .vc3_pal[["accent"]], width = 2), inherit = FALSE)
      p <- plotly::add_trace(p, x = unlist(lapply(S, `[[`, "vx")), y = unlist(lapply(S, `[[`, "vy")),
                             type = "scatter", mode = "lines", hoverinfo = "skip",
                             name = .vc3_txt("de vuelta a la curva", "back to the curve"),
                             line = list(color = .vc3_pal[["grid"]], width = 1.5, dash = "dot"), inherit = FALSE)
    }
    p <- plotly::add_trace(p, x = xs, y = fx, text = lab, hovertext = hov,
                           type = "scatter", mode = "markers+text", textposition = "top center", hoverinfo = "text",
                           name = it_name, marker = list(color = .vc3_pal[["accent"]], size = 9), inherit = FALSE)
  }
  if (isTRUE(raw$converged)) {
    p <- plotly::add_trace(p, x = raw$estimate, y = 0, type = "scatter", mode = "markers",
                           name = .vc3_txt("ra\u00edz aproximada", "approximate root"),
                           marker = list(color = .vc3_pal[["good"]], size = 12, symbol = "diamond"), inherit = FALSE)
  }
  ttl <- if (isTRUE(raw$converged)) {
    paste0("Newton: x \u2248 ", format(signif(raw$estimate, 8)), .vc3_txt(" en ", " after "), k - 1L,
           .vc3_txt(" pasos", " steps"))
  } else paste0("Newton: ", .vc3_txt("sin convergencia", "no convergence"), " (", raw$status, ")")
  plotly::layout(p, title = paste0(ttl, .vc3_caveat("Criterio num\u00e9rico de parada; no prueba que sea una ra\u00edz.",
                                                      "Numerical stopping rule; not a proof of a root.")))
}

.vc3_plot_limit <- function(x, raw) {
  obj <- x$object
  a <- raw$x0
  d <- raw$samples
  w <- 3 * max(d$distance)
  p <- .vc3_base1(obj, a + c(-w, w), drop = a)
  L <- raw$left$estimate; R <- raw$right$estimate
  for (side in c("left", "right")) {
    s <- d[d$side == side, , drop = FALSE]
    if (!nrow(s)) next
    p <- plotly::add_trace(p, x = s$x, y = s$value, type = "scatter", mode = "markers",
                           name = if (side == "left") .vc3_txt("por la izquierda", "from the left") else
                             .vc3_txt("por la derecha", "from the right"),
                           text = sprintf("x = %.6g<br>f(x) = %.8g", s$x, s$value), hoverinfo = "text",
                           marker = list(color = .vc3_pal[[if (side == "left") "good" else "other"]],
                                         size = pmax(4, 10 - 0.4 * seq_len(nrow(s)))),
                           inherit = FALSE)
  }
  ok <- identical(raw$status, "compatible_finite") && is.finite(raw$estimate)
  if (ok) {
    p <- plotly::add_trace(p, x = a + c(-w, w), y = rep(raw$estimate, 2), type = "scatter", mode = "lines",
                           name = paste0("y = ", format(signif(raw$estimate, 6))), hoverinfo = "skip",
                           line = list(color = .vc3_pal[["grid"]], dash = "dash", width = 1), inherit = FALSE)
    p <- plotly::add_trace(p, x = a, y = raw$estimate, type = "scatter", mode = "markers",
                           name = .vc3_txt("valor l\u00edmite (no es f(a))", "limit value (not f(a))"),
                           marker = list(color = "white", size = 12, line = list(color = .vc3_pal[["accent"]], width = 2.5)),
                           inherit = FALSE)
  }
  ttl <- if (ok) {
    paste0("lim f(x) \u2248 ", format(signif(raw$estimate, 8)), .vc3_txt(" cuando x \u2192 ", " as x \u2192 "), .vc3_num(a))
  } else if (isTRUE(is.finite(L)) && isTRUE(is.finite(R))) {
    paste0(.vc3_txt("Laterales distintos: ", "One-sided values differ: "), format(signif(L, 6)), " / ", format(signif(R, 6)))
  } else paste0(.vc3_txt("L\u00edmite: ", "Limit: "), raw$status)
  plotly::layout(p, title = paste0(ttl, .vc3_caveat("Valores en puntos cada vez m\u00e1s cercanos; no es una demostraci\u00f3n.",
                                                      "Values at points closer and closer to the point; not a proof.")))
}

.vc3_plot_concavity <- function(x, raw) {
  obj <- x$object
  sc <- raw$scan
  cls <- sc$classification
  run <- cumsum(c(TRUE, cls[-1] != cls[-length(cls)]))
  p <- plotly::plot_ly()
  info <- list(concave_up = c("good", .vc3_txt("c\u00f3ncava hacia arriba", "concave up")),
               concave_down = c("accent", .vc3_txt("c\u00f3ncava hacia abajo", "concave down")))
  shown <- character(0)
  for (r in unique(run)) {
    i <- which(run == r)
    i <- sort(unique(c(max(min(i) - 1L, 1L), i, min(max(i) + 1L, nrow(sc)))))   # join to the neighbours
    c0 <- cls[which(run == r)[1]]
    if (!(c0 %in% names(info)) && length(i) <= 3L) next
    col <- if (c0 %in% names(info)) .vc3_pal[[info[[c0]][1]]] else .vc3_pal[["grid"]]
    nm <- if (c0 %in% names(info)) info[[c0]][2] else .vc3_txt("sin decidir", "undecided")
    p <- plotly::add_trace(p, x = sc$x[i], y = sc$value[i], type = "scatter", mode = "lines", name = nm,
                           legendgroup = nm, showlegend = !(nm %in% shown),
                           line = list(color = col, width = 4), inherit = FALSE)
    shown <- c(shown, nm)
  }
  inf <- raw$inflections
  if (NROW(inf)) {
    p <- plotly::add_trace(p, x = inf$x, y = inf$value, type = "scatter", mode = "markers",
                           name = .vc3_txt("punto de inflexi\u00f3n", "inflection point"),
                           text = sprintf("x = %.6g", inf$x), hoverinfo = "text",
                           marker = list(color = "#222222", size = 11, line = list(color = "white", width = 1.5)),
                           inherit = FALSE)
  }
  plotly::layout(p, xaxis = list(title = obj$vars), yaxis = list(title = obj$symbol),
                 title = paste0(.vc3_txt("Concavidad de ", "Concavity of "), obj$symbol, .vc3_txt(" en ", " on "),
                                "[", .vc3_num(raw$interval[1]), ", ", .vc3_num(raw$interval[2]), "]",
                                .vc3_caveat("Signo de f'' en una malla de puntos; evidencia num\u00e9rica.",
                                            "Sign of f'' on a grid of points; numerical evidence.")))
}

.vc3_plot_critical1 <- function(x, raw) {
  obj <- x$object
  I <- raw$interval
  p <- .vc3_base1(obj, I)
  tb <- raw$points
  names_es <- c(maximum = "m\u00e1ximo", minimum = "m\u00ednimo", inconclusive = "sin decidir",
                saddle = "silla")
  for (i in seq_len(NROW(tb))) {
    cl <- as.character(x$table$classification[i] %||% "")
    lab <- if (.vc3_lang() == "es" && cl %in% names(names_es)) names_es[[cl]] else cl
    col <- switch(cl, maximum = .vc3_pal[["accent"]], minimum = .vc3_pal[["good"]], "#222222")
    p <- vc_add_point(p, c(tb$x[i], tb$value[i]), label = paste0(lab, " (", .vc3_num(tb$x[i]), ")"), color = col)
    if (identical(cl, "minimum")) {
      na <- length(p$x$layout$annotations)
      p$x$layout$annotations[[na]]$yshift <- -18
    }
  }
  plotly::layout(p, showlegend = FALSE,
                 title = paste0(.vc3_txt("Puntos cr\u00edticos de ", "Critical points of "), obj$symbol,
                                .vc3_txt(" en ", " on "), "[", .vc3_num(I[1]), ", ", .vc3_num(I[2]), "]",
                                .vc3_caveat("B\u00fasqueda en una malla finita; puede no encontrarlos todos.",
                                            "Search on a finite grid; it may miss some.")))
}


.vc3_plot_work <- function(x) {
  C <- x$curve
  F <- x$object
  p <- .vc3_draw_curve(C)
  S <- .vc3_curve_points(C, 25L)
  P <- S$P[-nrow(S$P), , drop = FALSE]
  Fs <- .vc3_safe(F$fn)
  V <- t(vapply(seq_len(nrow(P)), function(i) {
    v <- Fs(P[i, ]); if (length(v) == ncol(P)) v else rep(NA_real_, ncol(P))
  }, numeric(ncol(P))))
  ok <- stats::complete.cases(V) & stats::complete.cases(P)
  P <- P[ok, , drop = FALSE]; V <- V[ok, , drop = FALSE]
  diam <- max(apply(S$P, 2, function(z) diff(range(z, na.rm = TRUE))))
  mag <- sqrt(rowSums(V^2))
  scale <- if (any(mag > 0)) 0.18 * diam / max(mag) else 1
  name <- paste0(F$symbol, .vc3_txt(" sobre C", " on C"))
  if (ncol(P) == 2L) {
    a <- .vc3_arrows2(P, V, scale)
    p <- plotly::add_trace(p, x = a$x, y = a$y, type = "scatter", mode = "lines", name = name,
                           line = list(color = .vc3_pal[["accent"]], width = 2), hoverinfo = "skip",
                           inherit = FALSE)
  } else {
    E <- P + V * scale
    p <- plotly::add_trace(p, x = as.vector(rbind(P[, 1], E[, 1], NA)), y = as.vector(rbind(P[, 2], E[, 2], NA)),
                           z = as.vector(rbind(P[, 3], E[, 3], NA)), type = "scatter3d", mode = "lines",
                           name = name, line = list(color = .vc3_pal[["accent"]], width = 4), inherit = FALSE)
  }
  plotly::layout(p, title = paste0(x$label, " = ", .vc3_num(x$value)))
}

.vc3_plot_gauss <- function(x, raw) {
  R <- x$geometry
  p <- .vc3_draw_region(R, opacity = 0.18)
  r <- list(R$xlim, R$ylim, R$zlim)
  center <- vapply(r, mean, numeric(1))
  A <- matrix(rep(center, each = 6), 6, 3)
  for (axis in 1:3) A[2 * axis + c(-1, 0), axis] <- r[[axis]]
  len <- 0.35 * min(vapply(r, diff, numeric(1)))
  E <- A + len * raw$normals
  flux <- unlist(raw$face_flux)
  p <- plotly::add_trace(p, x = as.vector(rbind(A[, 1], E[, 1], NA)), y = as.vector(rbind(A[, 2], E[, 2], NA)),
                         z = as.vector(rbind(A[, 3], E[, 3], NA)), type = "scatter3d", mode = "lines",
                         name = .vc3_txt("normales exteriores", "outward normals"),
                         line = list(color = .vc3_pal[["accent"]], width = 5), hoverinfo = "skip", inherit = FALSE)
  p <- plotly::add_trace(p, x = E[, 1], y = E[, 2], z = E[, 3], type = "scatter3d", mode = "markers",
                         marker = list(color = .vc3_pal[["accent"]], size = 4, symbol = "diamond"),
                         text = paste0(names(raw$face_flux), ": ", .vc3_txt("flujo = ", "flux = "), format(signif(flux, 6))),
                         hoverinfo = "text", showlegend = FALSE, inherit = FALSE)
  lab <- x$side_labels %||% c("flux", "div")
  plotly::layout(p, title = paste0(lab[1], " = ", format(signif(raw$outward_flux, 6)), "<br>",
                                   lab[2], " = ", format(signif(raw$volume_divergence, 6))))
}

# Common finish for every plot: readable title and subtitle, legend at the
# side, no repeated legend entries, equal axes that fill the panel and a 3D
# box that is not stretched. Only layout and legend settings change.
.vc3_finish <- function(p) {
  force(p)
  b <- tryCatch(suppressWarnings(plotly::plotly_build(p)), error = function(e) NULL)
  if (is.null(b)) return(p)
  L <- b$x$layout
  tt <- L$title
  txt <- if (is.list(tt)) tt$text else tt
  has_sub <- FALSE
  if (is.character(txt) && length(txt) == 1L && nzchar(txt)) {
    parts <- strsplit(txt, "<br>", fixed = TRUE)[[1]]
    main <- gsub("<[^>]+>", "", parts[1])
    sub <- gsub("<[^>]+>", "", paste(parts[-1], collapse = " "))
    if (nchar(main) > 70L) {
      w <- strwrap(main, width = 70L)
      main <- w[1]
      sub <- trimws(paste(c(w[-1], sub), collapse = " "))
    }
    b$x$layout$title <- list(text = main, x = 0.02, xanchor = "left", xref = "paper",
                             y = 0.98, yanchor = "top", yref = "container", font = list(size = 16))
    if (nzchar(sub)) {
      has_sub <- TRUE
      ann <- list(text = .vc3_wrap(sub, 100L), x = 0, xref = "paper", xanchor = "left", y = 1,
                  yref = "paper", yanchor = "bottom", yshift = 10, showarrow = FALSE, align = "left",
                  font = list(size = 12, color = "#666666"))
      b$x$layout$annotations <- c(b$x$layout$annotations %||% list(), list(ann))
    }
  }
  mar <- L$margin %||% list()
  mar$t <- if (has_sub) 85 else 60
  if (!is.null(mar$b) && mar$b > 80) mar$b <- 70
  b$x$layout$margin <- mar
  lg <- L$legend %||% list()
  if (identical(lg$orientation, "h") && is.numeric(lg$y) && (lg$y > 1 || lg$y < 0)) lg <- list()
  b$x$layout$legend <- utils::modifyList(lg, list(font = list(size = 11), bgcolor = "rgba(255,255,255,0.7)"))
  b$x$layout$font <- utils::modifyList(list(family = "Arial, sans-serif", color = "#2b2b2b"), L$font %||% list())
  seen <- character(0)
  for (i in seq_along(b$x$data)) {
    tr <- b$x$data[[i]]
    nm <- tr$name
    if (is.null(nm) || !nzchar(nm)) {
      b$x$data[[i]]$showlegend <- FALSE
      next
    }
    if (!isFALSE(tr$showlegend) && nm %in% seen && is.null(tr$legendgroup)) b$x$data[[i]]$showlegend <- FALSE
    seen <- c(seen, nm)
  }
  for (ax in grep("^yaxis[0-9]*$", names(L), value = TRUE)) {
    if (identical(L[[ax]]$scaleanchor, "x")) {
      b$x$layout[[ax]]$constrain <- "domain"
      b$x$layout$xaxis$constrain <- "domain"
    }
  }
  if (length(b$x$layout$sliders)) {
    for (k in seq_along(b$x$layout$sliders)) {
      b$x$layout$sliders[[k]]$currentvalue$font <- list(color = "#444444", size = 12)
    }
  }
  for (sc in grep("^scene[0-9]*$", names(L), value = TRUE)) {
    b$x$layout[[sc]] <- .vc3_scene_aspect(b$x$layout[[sc]], b$x$data, sc)
  }
  b
}

.vc3_wrap <- function(s, width) {
  if (nchar(s) <= width) return(s)
  paste(strwrap(s, width = width), collapse = "<br>")
}

# aspectmode "data" keeps true proportions; when one axis is far longer than
# the others the box becomes a needle, so the ratio is compressed instead.
.vc3_scene_aspect <- function(scene, data, id) {
  if (!identical(scene$aspectmode %||% "data", "data")) return(scene)
  rng <- list(x = numeric(0), y = numeric(0), z = numeric(0))
  for (tr in data) {
    if (!identical(tr$scene %||% "scene", id)) next
    for (a in names(rng)) {
      v <- suppressWarnings(as.numeric(unlist(tr[[a]])))
      rng[[a]] <- c(rng[[a]], v[is.finite(v)])
    }
  }
  if (any(lengths(rng) == 0L)) return(scene)
  d <- vapply(rng, function(v) diff(range(v)), numeric(1))
  if (any(d <= 0) || max(d) / min(d) <= 2.5) {
    scene$aspectmode <- "data"
    return(scene)
  }
  r <- pmax((d / max(d))^0.35, 0.3)
  scene$aspectmode <- "manual"
  scene$aspectratio <- list(x = r[["x"]], y = r[["y"]], z = r[["z"]])
  scene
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
    p <- .vc3_draw_curve(obj)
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
      tips <- pts
      if (x$operation %in% c("gradient", "directional")) {
        tips <- rbind(pts, do.call(rbind, lapply(seq_len(nrow(pts)), function(i) {
          g <- x$values[[i]]
          if (is.numeric(g) && length(g) == 2L) pts[i, ] + g else pts[i, ]
        })))
      }
      c0 <- colMeans(apply(tips, 2, range))
      half <- max(1, apply(tips, 2, function(z) diff(range(z))) / 2)
      vc_rectangle(c0[1] + c(-1.3, 1.3) * half, c0[2] + c(-1.3, 1.3) * half)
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
  p <- plotly::add_trace(p, x = q[1], y = q[2], type = "scatter", mode = "markers", name = name,
                         text = label %||% name, hoverinfo = "x+y+text",
                         marker = list(color = color, size = 10, line = list(color = "white", width = 1.5)),
                         inherit = FALSE)
  if (is.null(label)) return(p)
  b <- plotly::plotly_build(p)
  ann <- list(x = q[1], y = q[2], xref = "x", yref = "y", text = label, showarrow = FALSE, yshift = 16,
              bgcolor = "rgba(255,255,255,0.85)", borderpad = 2, font = list(size = 12, color = color))
  b$x$layout$annotations <- c(b$x$layout$annotations %||% list(), list(ann))
  b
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
