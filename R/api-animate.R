# Step-by-step animations for teaching.
#
# Every animated plot takes `steps` (TRUE for a default number of steps, or
# the number of steps) and `speed` (1 = about 0.8 s per step, 2 = twice as
# fast). Animations are built as plotly frames on a built plotly object, so
# the result stays an editable plotly object.

# NULL = no animation, NA = default number of steps, k = k steps.
.vc3_steps_arg <- function(steps) {
  if (isFALSE(steps)) return(NULL)
  if (isTRUE(steps)) return(NA_integer_)
  if (is.numeric(steps) && length(steps) == 1L && is.finite(steps) && steps >= 2 && steps == round(steps)) {
    return(as.integer(steps))
  }
  .vc3_stop("'steps' debe ser TRUE, FALSE o un n\u00famero entero de pasos (2 o m\u00e1s).",
            "'steps' must be TRUE, FALSE or a whole number of steps (2 or more).")
}

.vc3_speed_ms <- function(speed) {
  if (!is.numeric(speed) || length(speed) != 1L || !is.finite(speed) || speed <= 0) {
    .vc3_stop("'speed' debe ser un n\u00famero positivo (1 = normal, 2 = el doble de r\u00e1pido).",
              "'speed' must be a positive number (1 = normal, 2 = twice as fast).")
  }
  round(800 / speed)
}

.vc3_nsteps <- function(k, default, max = 200L) as.integer(min(if (is.na(k)) default else k, max))

# Plotly.js needs arrays: keep length-one vectors as arrays in JSON.
.vc3_arr <- function(tr) {
  for (k in intersect(c("x", "y", "z", "u", "v", "w", "text", "hovertext", "i", "j", "k", "facecolor"), names(tr))) {
    tr[[k]] <- I(tr[[k]])
  }
  tr
}

# Append animated traces to a static plot and turn it into an animation.
# 'traces_for(i)' returns the list of plotly.js traces for step i.
# An element named 'info' in that list is shown as a text box in the corner of
# the plot, updated at each step.
.vc3_anim <- function(p, traces_for, labels, prefix, ms = 800, redraw = FALSE) {
  b <- if (is.null(p$x$data) || !is.null(p$x$attrs)) plotly::plotly_build(p) else p
  n0 <- length(b$x$data)
  all <- lapply(seq_along(labels), traces_for)
  info <- vapply(all, function(f) as.character(f[["info"]] %||% NA_character_), character(1))
  all <- lapply(all, function(f) unname(f[names(f) != "info" | is.null(names(f))]))
  if (is.null(names(all[[1]]))) all <- lapply(all, unname)
  b$x$data <- c(b$x$data, lapply(all[[1]], .vc3_arr))
  b <- .vc3_animate(b, all, labels, n0 + seq_along(all[[1]]) - 1L, prefix, redraw = redraw, ms = ms)
  if (any(!is.na(info))) {
    ann <- b$x$layout$annotations %||% list()
    idx <- length(ann)
    b$x$layout$annotations <- c(ann, list(list(text = info[1], x = 0.01, y = 0.99, xref = "paper", yref = "paper",
                                               xanchor = "left", yanchor = "top", showarrow = FALSE, align = "left",
                                               bgcolor = "rgba(255,255,255,0.85)", borderpad = 4,
                                               font = list(size = 13, color = "#222222"))))
    key <- sprintf("annotations[%d].text", idx)
    for (i in seq_along(b$x$frames)) b$x$frames[[i]]$layout <- stats::setNames(list(info[i]), key)
  }
  b
}

# Thin the frames of an existing animation to k steps and set the speed.
.vc3_retime <- function(b, k, ms) {
  if (is.null(b$x$frames)) b <- plotly::plotly_build(b)
  fr <- b$x$frames
  if (!length(fr)) return(b)
  if (!is.null(k) && !is.na(k) && length(fr) > k) {
    fr <- fr[unique(round(seq(1, length(fr), length.out = k)))]
  }
  is3d <- any(vapply(b$x$data, function(tr) (tr$type %||% "") %in% c("surface", "scatter3d", "cone", "mesh3d"),
                     logical(1)))
  prefix <- tryCatch(b$x$layout$sliders[[1]]$currentvalue$prefix, error = function(e) NULL) %||% ""
  b$x$frames <- NULL
  labels <- vapply(seq_along(fr), function(i) as.character(fr[[i]]$name %||% i), character(1))
  traces <- fr[[1]]$traces %||% as.list(seq_along(fr[[1]]$data) - 1L)
  lays <- lapply(fr, function(f) f$layout)
  b <- .vc3_animate(b, lapply(fr, function(f) f$data), labels, unlist(traces), prefix, redraw = is3d, ms = ms)
  for (i in seq_along(lays)) if (!is.null(lays[[i]])) b$x$frames[[i]]$layout <- lays[[i]]
  b
}

# ---- one variable -------------------------------------------------------------

# Taylor polynomials of growing order over the function.
.vc3_anim_taylor <- function(x, k, ms, region = NULL) {
  f <- x$parent
  a <- x$center[[1]]
  top <- if (is.na(k)) x$order else min(k - 1L, if (!is.null(f$exact)) 10L else 3L)
  orders <- 0:max(1L, top)
  lim <- if (is.null(region)) a + c(-2, 2) else .vc3_window1(x, region)
  S <- .vc3_curve1(f, lim)
  polys <- lapply(orders, function(m) if (m == 0L) NULL else vc_taylor(f, at = a, order = m))
  fa <- .vc3_safe(f$fn)(a)
  yr <- range(S$y, na.rm = TRUE); pad <- 0.15 * diff(yr) + 1e-9
  p <- plotly::plot_ly(x = S$x, y = S$y, type = "scatter", mode = "lines", name = .vc3_rule_text(f),
                       line = list(color = .vc3_pal[["main"]], width = 3))
  p <- plotly::add_trace(p, x = a, y = fa, type = "scatter", mode = "markers", name = .vc3_txt("centro", "center"),
                         marker = list(color = "#222222", size = 9), inherit = FALSE)
  p <- plotly::layout(p, xaxis = list(title = f$vars), yaxis = list(title = "y", range = c(yr[1] - pad, yr[2] + pad)),
                      title = paste0(.vc3_txt("Polinomios de Taylor de orden creciente en ", "Taylor polynomials of growing order at "),
                                     f$vars, " = ", .vc3_num(a)))
  traces_for <- function(i) {
    m <- orders[i]
    ys <- if (m == 0L) rep(fa, length(S$x)) else vapply(S$x, .vc3_safe(polys[[i]]$fn), numeric(1))
    ys[ys < yr[1] - 3 * pad | ys > yr[2] + 3 * pad] <- NA
    lab <- if (m == 0L) format(signif(fa, 6)) else .vc3_sym_text(polys[[i]]$exact)
    list(list(x = S$x, y = ys, type = "scatter", mode = "lines", name = .vc3_txt("polinomio de Taylor", "Taylor polynomial"),
              line = list(color = .vc3_pal[["accent"]], width = 2.5, dash = "dash")),
         info = paste0("T", m, "(", f$vars, ") = ", lab))
  }
  .vc3_anim(p, traces_for, as.character(orders), .vc3_txt("orden ", "order "), ms)
}

# Probes that get closer to the point from both sides.
.vc3_anim_limit <- function(p, x, raw, k, ms) {
  d <- raw$samples
  L <- d[d$side == "left", , drop = FALSE]; R <- d[d$side == "right", , drop = FALSE]
  L <- L[order(-L$distance), , drop = FALSE]; R <- R[order(-R$distance), , drop = FALSE]
  m <- max(nrow(L), nrow(R))
  nstep <- .vc3_nsteps(k, min(m, 12L), m)
  cut <- unique(round(seq(1, m, length.out = nstep)))
  w <- 3 * max(d$distance)
  yv <- d$value[is.finite(d$value)]
  ytxt <- max(yv) + 0.2 * (diff(range(yv)) + 1e-9)
  traces_for <- function(i) {
    j <- cut[i]
    l <- L[seq_len(min(j, nrow(L))), , drop = FALSE]; r <- R[seq_len(min(j, nrow(R))), , drop = FALSE]
    last <- c(if (nrow(l)) sprintf("f(%.3g) = %.10g", utils::tail(l$x, 1), utils::tail(l$value, 1)),
              if (nrow(r)) sprintf("f(%.3g) = %.10g", utils::tail(r$x, 1), utils::tail(r$value, 1)))
    list(list(x = l$x, y = l$value, type = "scatter", mode = "markers", name = .vc3_txt("por la izquierda", "from the left"),
              marker = list(color = .vc3_pal[["good"]], size = 9)),
         list(x = r$x, y = r$value, type = "scatter", mode = "markers", name = .vc3_txt("por la derecha", "from the right"),
              marker = list(color = .vc3_pal[["other"]], size = 9)),
         info = paste(last, collapse = "<br>"))
  }
  b <- plotly::plotly_build(p)
  keep <- vapply(b$x$data, function(tr) !(tr$name %||% "") %in% c(.vc3_txt("por la izquierda", "from the left"),
                                                                  .vc3_txt("por la derecha", "from the right")), logical(1))
  b$x$data <- b$x$data[keep]
  .vc3_anim(b, traces_for, as.character(seq_along(cut)), .vc3_txt("paso ", "step "), ms)
}

# A tangent line that slides along the curve; green when it rises, red when it falls.
.vc3_anim_tangent <- function(p, obj, lim, k, ms) {
  nstep <- .vc3_nsteps(k, 40L)
  xs <- seq(lim[1], lim[2], length.out = nstep)
  f <- .vc3_safe(obj$fn)
  df <- vc_derivative(obj)
  d1 <- .vc3_safe(df$fn)
  half <- 0.12 * diff(lim)
  S <- .vc3_curve1(obj, lim)
  yr <- range(S$y, na.rm = TRUE)
  traces_for <- function(i) {
    a <- xs[i]; fa <- f(a); m <- d1(a)
    col <- if (!is.finite(m) || abs(m) < 1e-9) .vc3_pal[["warn"]] else if (m > 0) .vc3_pal[["good"]] else .vc3_pal[["accent"]]
    u <- half / sqrt(1 + m^2)
    list(list(x = c(a - u, a + u), y = c(fa - m * u, fa + m * u), type = "scatter", mode = "lines",
              name = .vc3_txt("recta tangente", "tangent line"), line = list(color = col, width = 4)),
         list(x = a, y = fa, type = "scatter", mode = "markers", showlegend = FALSE, hoverinfo = "skip",
              marker = list(color = col, size = 10)),
         info = sprintf("%s = %.4g<br>%s'(%s) = %.4g", obj$vars, a, obj$symbol, obj$vars, m))
  }
  b <- plotly::plotly_build(p)
  .vc3_anim(b, traces_for, sprintf("%.3g", xs), paste0(obj$vars, " = "), ms)
}

# ---- curves ---------------------------------------------------------------------

.vc3_scale_curve <- function(P) max(apply(P, 2, function(z) diff(range(z, na.rm = TRUE))), 1e-9)

# Inscribed polygonal lines with more and more segments.
.vc3_anim_arc <- function(x, k, ms) {
  C <- x$object
  p <- .vc3_draw_curve(C)
  ns <- if (is.na(k)) c(1L, 2L, 4L, 8L, 16L, 32L, 64L) else seq_len(min(k, 200L))
  L <- as.double(x$value)
  fP <- function(n) .vc3_curve_points(C, n + 1L)$P
  traces_for <- function(i) {
    P <- fP(ns[i])
    len <- sum(sqrt(rowSums(diff(P)^2)))
    tr <- list(x = P[, 1], y = P[, 2], type = if (ncol(P) == 3L) "scatter3d" else "scatter", mode = "lines+markers",
               name = .vc3_txt("poligonal", "polygonal line"), line = list(color = .vc3_pal[["accent"]], width = 3),
               marker = list(color = .vc3_pal[["accent"]], size = if (ns[i] > 32) 2 else 5))
    if (ncol(P) == 3L) tr$z <- P[, 3]
    list(tr, info = sprintf("n = %d<br>%s = %.6g<br>L = %.6g", ns[i], .vc3_txt("poligonal", "polygonal"), len, L))
  }
  p <- plotly::layout(p, title = paste0(.vc3_txt("Longitud de arco: L = ", "Arc length: L = "), format(signif(L, 7)),
                                        .vc3_caveat("Poligonales inscritas con m\u00e1s y m\u00e1s segmentos.",
                                                    "Inscribed polygonal lines with more and more segments.")))
  .vc3_anim(p, traces_for, as.character(ns), "n = ", ms, redraw = C$m == 3L)
}

# A point travels along the curve with the field acting on it; the work done so
# far is the integral of F . r' from the start to the current time.
.vc3_anim_work <- function(x, k, ms) {
  C <- x$curve; F <- x$object
  m <- C$m
  N <- 801L
  G <- .vc3_curve_points(C, N)
  ts <- G$t; P <- G$P
  dt <- diff(ts)[1]
  D <- apply(P, 2, function(z) c(z[2] - z[1], (z[-(1:2)] - z[seq_len(length(z) - 2L)]) / 2, z[length(z)] - z[length(z) - 1L]) / dt)
  Fs <- .vc3_safe(F$fn)
  V <- t(vapply(seq_len(N), function(i) { v <- Fs(P[i, ]); if (length(v) == m) v else rep(NA_real_, m) }, numeric(m)))
  integrand <- rowSums(V * D)
  W <- c(0, cumsum((integrand[-1] + integrand[-N]) / 2 * dt))
  nstep <- .vc3_nsteps(k, 40L)
  idx <- unique(round(seq(1, N, length.out = nstep)))
  diam <- .vc3_scale_curve(P)
  sc <- 0.2 * diam / max(sqrt(rowSums(V^2)), 1e-12)
  p <- .vc3_draw_curve(C, color = "#b8c2d6")
  three <- m == 3L
  traces_for <- function(i) {
    j <- idx[i]
    done <- list(x = P[seq_len(j), 1], y = P[seq_len(j), 2], type = if (three) "scatter3d" else "scatter",
                 mode = "lines", name = .vc3_txt("recorrido", "path so far"),
                 line = list(color = .vc3_pal[["main"]], width = if (three) 7 else 4))
    E <- P[j, ] + sc * V[j, ]
    arrow <- list(x = c(P[j, 1], E[1]), y = c(P[j, 2], E[2]), type = if (three) "scatter3d" else "scatter",
                  mode = "lines", name = F$symbol, line = list(color = .vc3_pal[["accent"]], width = 5))
    pt <- list(x = P[j, 1], y = P[j, 2], type = if (three) "scatter3d" else "scatter", mode = "markers",
               showlegend = FALSE, marker = list(color = .vc3_pal[["accent"]], size = if (three) 6 else 11))
    if (three) { done$z <- P[seq_len(j), 3]; arrow$z <- c(P[j, 3], E[3]); pt$z <- P[j, 3] }
    list(done, arrow, pt, info = sprintf("t = %.3g<br>W(t) = %.5g", ts[j], W[j]))
  }
  p <- plotly::layout(p, title = paste0(x$label, " = ", .vc3_num(x$value),
                                        .vc3_caveat("W(t) acumulado con la regla del trapecio sobre la curva muestreada.",
                                                    "W(t) accumulated with the trapezoid rule on the sampled curve.")))
  .vc3_anim(p, traces_for, sprintf("%.3g", ts[idx]), "t = ", ms, redraw = three)
}

# The Frenet frame (T, N, B) and the osculating circle moving along the curve.
.vc3_anim_frenet <- function(C, k, ms) {
  nstep <- .vc3_nsteps(k, 30L, 120L)
  tr <- C$t_range
  if (any(!is.finite(tr))) tr <- c(-5, 5)
  ts <- seq(tr[1], tr[2], length.out = nstep + 2L)[-c(1L, nstep + 2L)]
  C3 <- if (C$m == 2L) vc_curve(.vc3_curve3(function(t) C$fn(t), 2L), C$t_range) else C
  Fr <- vc_value(vc_frenet(C3, at = ts))
  if (!is.list(Fr)) Fr <- list(Fr)
  kap <- as.double(vc_value(vc_curvature(C3, at = ts)))
  P <- t(vapply(ts, function(t) as.double(C3$fn(t)), numeric(3)))
  G <- .vc3_curve_points(C3, 301L)$P
  diam <- .vc3_scale_curve(G)
  L <- 0.25 * diam
  p <- .vc3_draw_curve(C3)
  cols <- c(.vc3_pal[["accent"]], .vc3_pal[["good"]], .vc3_pal[["other"]])
  ang <- seq(0, 2 * pi, length.out = 73)
  traces_for <- function(i) {
    M <- Fr[[i]]; Q <- P[i, ]
    vec <- lapply(1:3, function(r) {
      E <- Q + L * M[r, ]
      list(x = c(Q[1], E[1]), y = c(Q[2], E[2]), z = c(Q[3], E[3]), type = "scatter3d", mode = "lines",
           name = c("T", "N", "B")[r], line = list(color = cols[r], width = 7))
    })
    circ <- list(x = NA_real_, y = NA_real_, z = NA_real_)
    if (is.finite(kap[i]) && kap[i] > 1e-9 && 1 / kap[i] < 3 * diam && all(is.finite(M))) {
      rho <- 1 / kap[i]; c0 <- Q + rho * M[2, ]
      Z <- t(vapply(ang, function(a) c0 + rho * (cos(a) * (-M[2, ]) + sin(a) * M[1, ]), numeric(3)))
      circ <- list(x = Z[, 1], y = Z[, 2], z = Z[, 3])
    }
    circ <- c(circ, list(type = "scatter3d", mode = "lines", name = .vc3_txt("c\u00edrculo osculador", "osculating circle"),
                         line = list(color = .vc3_pal[["warn"]], width = 4)))
    c(vec, list(circ), list(info = sprintf("t = %.3g<br>\u03ba = %.4g<br>%s = %.4g", ts[i], kap[i],
                                           .vc3_txt("radio", "radius"), 1 / kap[i])))
  }
  p <- plotly::layout(p, title = .vc3_txt("Triedro de Frenet y c\u00edrculo osculador a lo largo de la curva",
                                          "Frenet frame and osculating circle along the curve"))
  .vc3_anim(p, traces_for, sprintf("%.3g", ts), "t = ", ms, redraw = TRUE)
}

# A point that travels along a curve (for a streamline, a particle of the flow).
.vc3_anim_curve <- function(p, C, k, ms) {
  nstep <- .vc3_nsteps(k, 60L)
  G <- .vc3_curve_points(C, nstep)
  three <- C$m == 3L
  traces_for <- function(i) {
    tr <- list(x = G$P[i, 1], y = G$P[i, 2], type = if (three) "scatter3d" else "scatter", mode = "markers",
               name = .vc3_txt("part\u00edcula", "particle"),
               marker = list(color = .vc3_pal[["accent"]], size = if (three) 7 else 12,
                             line = list(color = "white", width = 1.5)))
    if (three) tr$z <- G$P[i, 3]
    list(tr)
  }
  .vc3_anim(p, traces_for, sprintf("%.3g", G$t), "t = ", ms, redraw = three)
}

# ---- vector fields ------------------------------------------------------------------

.vc3_rk4_cloud <- function(Fs, X, dt, nsub) {
  m <- ncol(X)
  f <- function(Y) t(vapply(seq_len(nrow(Y)), function(i) {
    if (any(!is.finite(Y[i, ]))) return(rep(NA_real_, m))
    v <- Fs(Y[i, ]); if (length(v) == m) v else rep(NA_real_, m)
  }, numeric(m)))
  h <- dt / nsub
  for (s in seq_len(nsub)) {
    k1 <- f(X); k2 <- f(X + h / 2 * k1); k3 <- f(X + h / 2 * k2); k4 <- f(X + h * k3)
    X <- X + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  X
}

# Particles carried by the field (fixed-step RK4), with short trails.
.vc3_anim_particles <- function(p, x, w, k, ms) {
  m <- if (length(w) == 2L) 2L else 3L
  Fs <- .vc3_safe(x$fn)
  g <- if (m == 2L) 7L else 4L
  X <- as.matrix(expand.grid(lapply(w, function(l) seq(l[1], l[2], length.out = g + 2L)[-c(1L, g + 2L)])))
  speeds <- apply(X, 1, function(q) { v <- Fs(q); if (length(v) == m) sqrt(sum(v^2)) else NA_real_ })
  vref <- stats::median(speeds[is.finite(speeds) & speeds > 0])
  if (!is.finite(vref)) vref <- 1
  diam <- min(vapply(w, diff, numeric(1)))
  nstep <- .vc3_nsteps(k, 40L)
  dt <- 0.6 * diam / vref / nstep
  path <- vector("list", nstep); path[[1]] <- X
  for (i in seq_len(nstep - 1L)) path[[i + 1L]] <- .vc3_rk4_cloud(Fs, path[[i]], dt, 2L)
  three <- m == 3L
  traces_for <- function(i) {
    lo <- max(1L, i - 6L)
    seg <- lapply(seq_len(nrow(X)), function(r) rbind(t(vapply(lo:i, function(s) path[[s]][r, ], numeric(m))), NA))
    S <- do.call(rbind, seg)
    trail <- list(x = S[, 1], y = S[, 2], type = if (three) "scatter3d" else "scatter", mode = "lines",
                  name = .vc3_txt("estela", "trail"), hoverinfo = "skip",
                  line = list(color = .vc3_rgba(.vc3_pal[["accent"]], 0.5), width = 2))
    pts <- list(x = path[[i]][, 1], y = path[[i]][, 2], type = if (three) "scatter3d" else "scatter", mode = "markers",
                name = .vc3_txt("part\u00edculas", "particles"),
                marker = list(color = .vc3_pal[["accent"]], size = if (three) 4 else 8))
    if (three) { trail$z <- S[, 3]; pts$z <- path[[i]][, 3] }
    list(trail, pts)
  }
  b <- plotly::plotly_build(p)
  if (!three) {
    b$x$layout$xaxis$range <- w[[1]]; b$x$layout$yaxis$range <- w[[2]]
  } else {
    b$x$layout$scene$xaxis$range <- w[[1]]; b$x$layout$scene$yaxis$range <- w[[2]]; b$x$layout$scene$zaxis$range <- w[[3]]
  }
  .vc3_anim(b, traces_for, sprintf("%.3g", dt * (seq_len(nstep) - 1L)), "t = ", ms, redraw = three)
}

# Divergence at a point: a small ring (or ball) of particles carried by the
# field grows when div F > 0 (source) and shrinks when div F < 0 (sink).
.vc3_anim_divergence <- function(x, k, ms) {
  F <- x$object
  p0 <- as.double(x$points[1, ])
  m <- length(p0)
  d <- as.double(x$values[[1]])
  Fs <- .vc3_safe(F$fn)
  v0 <- Fs(p0); vref <- max(sqrt(sum(v0^2)), abs(d), 1e-3)
  r0 <- 0.4
  w <- lapply(p0, function(c) c + c(-1.5, 1.5))
  p <- .vc3_draw_vector_field(F, region = if (m == 2L) vc_rectangle(w[[1]], w[[2]]) else vc_cuboid(w[[1]], w[[2]], w[[3]]),
                              color = "#9aa5b8")
  ang <- seq(0, 2 * pi, length.out = 49)[-49]
  X <- if (m == 2L) cbind(p0[1] + r0 * cos(ang), p0[2] + r0 * sin(ang)) else {
    U <- as.matrix(expand.grid(th = seq(0, 2 * pi, length.out = 13)[-13], ph = seq(0.3, pi - 0.3, length.out = 6)))
    cbind(p0[1] + r0 * sin(U[, 2]) * cos(U[, 1]), p0[2] + r0 * sin(U[, 2]) * sin(U[, 1]), p0[3] + r0 * cos(U[, 2]))
  }
  nstep <- .vc3_nsteps(k, 30L)
  dt <- 0.5 / vref / nstep * 2
  path <- vector("list", nstep); path[[1]] <- X
  for (i in seq_len(nstep - 1L)) path[[i + 1L]] <- .vc3_rk4_cloud(Fs, path[[i]], dt, 2L)
  area <- function(Y) 0.5 * abs(sum(Y[, 1] * c(Y[-1, 2], Y[1, 2]) - c(Y[-1, 1], Y[1, 1]) * Y[, 2]))
  A0 <- if (m == 2L) area(X) else NA
  traces_for <- function(i) {
    Y <- path[[i]]; tt <- dt * (i - 1L)
    if (m == 2L) {
      list(list(x = c(Y[, 1], Y[1, 1]), y = c(Y[, 2], Y[1, 2]), type = "scatter", mode = "lines+markers", fill = "toself",
                fillcolor = .vc3_rgba(if (d >= 0) .vc3_pal[["good"]] else .vc3_pal[["accent"]], 0.25),
                line = list(color = if (d >= 0) .vc3_pal[["good"]] else .vc3_pal[["accent"]], width = 2),
                marker = list(size = 4), name = .vc3_txt("anillo de part\u00edculas", "ring of particles")),
           info = sprintf("t = %.3g<br>%s = %.4g<br>e^(div\u00b7t) = %.4g", tt,
                          .vc3_txt("\u00e1rea / \u00e1rea inicial", "area / initial area"), area(Y) / A0, exp(d * tt)))
    } else {
      list(list(x = Y[, 1], y = Y[, 2], z = Y[, 3], type = "scatter3d", mode = "markers",
                marker = list(size = 3, color = if (d >= 0) .vc3_pal[["good"]] else .vc3_pal[["accent"]]),
                name = .vc3_txt("bola de part\u00edculas", "ball of particles")),
           info = sprintf("t = %.3g<br>div %s = %.4g", tt, F$symbol, d))
    }
  }
  kind <- if (d > 1e-9) .vc3_txt("fuente", "source") else if (d < -1e-9) .vc3_txt("sumidero", "sink") else
    .vc3_txt("ni fuente ni sumidero", "neither source nor sink")
  p <- plotly::layout(p, title = paste0("div ", F$symbol, " = ", .vc3_num(d), " (", kind, ")",
                                        .vc3_caveat("Para regiones peque\u00f1as, el \u00e1rea crece como e^(div\u00b7t): la divergencia mide expansi\u00f3n.",
                                                    "For small regions the area grows like e^(div\u00b7t): divergence measures expansion.")))
  .vc3_anim(p, traces_for, sprintf("%.3g", dt * (seq_len(nstep) - 1L)), "t = ", ms, redraw = m == 3L)
}

# Curl at a point: a small paddle wheel turns with angular velocity curl/2.
.vc3_anim_curl <- function(x, k, ms) {
  F <- x$object
  p0 <- as.double(x$points[1, ])
  m <- length(p0)
  cv <- as.double(x$values[[1]])
  w <- lapply(p0, function(c) c + c(-1.5, 1.5))
  p <- .vc3_draw_vector_field(F, region = if (m == 2L) vc_rectangle(w[[1]], w[[2]]) else vc_cuboid(w[[1]], w[[2]], w[[3]]),
                              color = "#9aa5b8")
  omega <- if (m == 2L) cv / 2 else sqrt(sum(cv^2)) / 2
  axis <- if (m == 3L) { if (sqrt(sum(cv^2)) > 1e-12) cv / sqrt(sum(cv^2)) else c(0, 0, 1) } else NULL
  e1 <- e2 <- NULL
  if (m == 3L) {
    a <- if (abs(axis[1]) < 0.9) c(1, 0, 0) else c(0, 1, 0)
    e1 <- a - sum(a * axis) * axis; e1 <- e1 / sqrt(sum(e1^2))
    e2 <- c(axis[2] * e1[3] - axis[3] * e1[2], axis[3] * e1[1] - axis[1] * e1[3], axis[1] * e1[2] - axis[2] * e1[1])
  }
  nstep <- .vc3_nsteps(k, 36L)
  Ttot <- if (abs(omega) > 1e-9) 2 * pi / abs(omega) else 1
  ts <- seq(0, Ttot, length.out = nstep)
  R <- 0.6
  traces_for <- function(i) {
    th <- omega * ts[i] + c(0, pi / 2, pi, 3 * pi / 2)
    if (m == 2L) {
      E <- cbind(p0[1] + R * cos(th), p0[2] + R * sin(th))
      xs <- as.vector(rbind(p0[1], E[, 1], NA)); ys <- as.vector(rbind(p0[2], E[, 2], NA))
      list(list(x = xs, y = ys, type = "scatter", mode = "lines", name = .vc3_txt("rueda de paletas", "paddle wheel"),
                line = list(color = .vc3_pal[["accent"]], width = 5)),
           list(x = E[1, 1], y = E[1, 2], type = "scatter", mode = "markers", showlegend = FALSE,
                marker = list(color = .vc3_pal[["accent"]], size = 12)),
           info = sprintf("t = %.3g<br>%s = %.3g rad", ts[i], .vc3_txt("\u00e1ngulo girado", "angle turned"), omega * ts[i]))
    } else {
      E <- t(vapply(th, function(a) p0 + R * (cos(a) * e1 + sin(a) * e2), numeric(3)))
      list(list(x = as.vector(rbind(p0[1], E[, 1], NA)), y = as.vector(rbind(p0[2], E[, 2], NA)),
                z = as.vector(rbind(p0[3], E[, 3], NA)), type = "scatter3d", mode = "lines",
                name = .vc3_txt("rueda de paletas", "paddle wheel"), line = list(color = .vc3_pal[["accent"]], width = 8)),
           list(x = c(p0[1], p0[1] + axis[1]), y = c(p0[2], p0[2] + axis[2]), z = c(p0[3], p0[3] + axis[3]),
                type = "scatter3d", mode = "lines", name = .vc3_txt("eje = rot F", "axis = curl F"),
                line = list(color = .vc3_pal[["other"]], width = 6)),
           info = sprintf("t = %.3g<br>%s = %.3g rad", ts[i], .vc3_txt("\u00e1ngulo girado", "angle turned"), omega * ts[i]))
    }
  }
  ttl <- if (m == 2L) paste0(.vc3_txt("rot ", "curl "), F$symbol, " = ", .vc3_num(cv), .vc3_txt(": gira ", ": turns "),
                             if (cv > 0) .vc3_txt("antihorario", "counterclockwise") else if (cv < 0)
                               .vc3_txt("horario", "clockwise") else .vc3_txt("nada", "not at all")) else
    paste0(.vc3_txt("rot ", "curl "), F$symbol, " = (", paste(format(signif(cv, 4)), collapse = ", "), ")")
  p <- plotly::layout(p, title = paste0(ttl, .vc3_caveat("Una rueda peque\u00f1a gira con velocidad angular rot/2 alrededor del eje del rotacional.",
                                                         "A small paddle wheel turns with angular velocity curl/2 about the curl axis.")))
  .vc3_anim(p, traces_for, sprintf("%.3g", ts), "t = ", ms, redraw = m == 3L)
}
