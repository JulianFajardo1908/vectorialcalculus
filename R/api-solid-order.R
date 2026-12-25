#' Solid described by its limits in any order of integration
#'
#' `vc_solid_limits()` describes a solid by the iterated limits of a triple
#' integral, in any of the six orders. The order is written exactly as the
#' differentials appear in the integral, from the innermost to the outermost:
#' `"dz dy dx"` (or `"zyx"`) means that `z` is integrated first, between
#' limits that may depend on `x` and `y`; then `y`, between limits that may
#' depend on `x`; and finally `x`, between two numbers.
#'
#' Each limit is a pair `c(lower, upper)` (or a `list()`) of numbers or
#' functions. A function receives the outer variables. If its arguments are
#' named after them (for example `\(x, y) 1 - x - y`), they are matched by
#' name; otherwise they are passed from the outermost inwards.
#'
#' The same solid can be written in several orders; the integral and the
#' volume do not change, and `plot()` draws the same picture.
#'
#' @param order Order of integration, innermost first: `"dz dy dx"`,
#'   `"dx dz dy"`, ... or the short form `"zyx"`, `"xzy"`, ...
#' @param x,y,z Limits of each variable, `c(lower, upper)`.
#' @return A region of class `vc_solid_limits`, usable in [vc_integral()],
#'   [vc_measure()], [vc_contains()] and `plot()`.
#' @seealso [vc_solid()], [vc_regions]
#' @examples
#' # Tetrahedron x, y, z >= 0, x + y + z <= 1 in two orders
#' T1 <- vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, \(x) 1 - x),
#'                       z = c(0, \(x, y) 1 - x - y))
#' T2 <- vc_solid_limits("dx dz dy", y = c(0, 1), z = c(0, \(y) 1 - y),
#'                       x = c(0, \(y, z) 1 - y - z))
#' T1
#' vc_measure(T1)       # 1/6
#' vc_measure(T2)       # 1/6
#' vc_integral(\(x, y, z) x, T2)
#' @export
vc_solid_limits <- function(order = "dz dy dx", x, y, z) {
  ord <- .vc3_parse_order(order)
  lims <- list(x = if (missing(x)) NULL else x, y = if (missing(y)) NULL else y,
               z = if (missing(z)) NULL else z)
  miss <- names(lims)[vapply(lims, is.null, logical(1))]
  if (length(miss)) {
    .vc3_stop("Faltan los l\u00edmites de: %s.", "Missing the limits of: %s.", paste(miss, collapse = ", "))
  }
  outer <- ord[3]; mid <- ord[2]; inner <- ord[1]
  pair <- function(v) {
    b <- lims[[v]]
    if (!(is.list(b) || is.numeric(b)) || length(b) != 2L) {
      .vc3_stop("Los l\u00edmites de '%s' deben ser un par c(inferior, superior).",
                "The limits of '%s' must be a pair c(lower, upper).", v)
    }
    if (is.numeric(b)) as.list(b) else b
  }
  po <- pair(outer)
  if (!all(vapply(po, function(b) .vc3_is_number(b) && is.finite(b), logical(1)))) {
    .vc3_stop("La variable exterior '%s' debe tener l\u00edmites num\u00e9ricos finitos (se integra de \u00faltima).",
              "The outer variable '%s' must have finite numeric limits (it is integrated last).", outer)
  }
  olim <- .vc3_range(c(po[[1]], po[[2]]), outer)
  pm <- pair(mid); pi_ <- pair(inner)
  R <- .vc3_new_region("solid_limits", 3L, "cartesian", order = ord, outer_lim = olim,
                       mid_lo = .vc3_order_bound(pm[[1]], mid, outer),
                       mid_hi = .vc3_order_bound(pm[[2]], mid, outer),
                       in_lo = .vc3_order_bound(pi_[[1]], inner, c(outer, mid)),
                       in_hi = .vc3_order_bound(pi_[[2]], inner, c(outer, mid)),
                       text = list(outer = c(.vc3_num(olim[1]), .vc3_num(olim[2])),
                                   mid = c(.vc3_bound_text(pm[[1]]), .vc3_bound_text(pm[[2]])),
                                   inner = c(.vc3_bound_text(pi_[[1]]), .vc3_bound_text(pi_[[2]]))))
  R$base <- vc_region_x(olim, function(o) R$mid_lo(o), function(o) R$mid_hi(o))
  pts <- .vc3_region_grid(R$base, 5L)
  lo <- apply(pts, 1, function(p) .vc3_scalar_bound(R$in_lo(p[1], p[2]), inner))
  hi <- apply(pts, 1, function(p) .vc3_scalar_bound(R$in_hi(p[1], p[2]), inner))
  .vc3_check_values(lo, hi, FALSE, paste0(inner, " lower"), paste0(inner, " upper"),
                    sprintf("(%s = %s, %s = %s)", outer, format(signif(pts[, 1], 4)),
                            mid, format(signif(pts[, 2], 4))))
  R
}

.vc3_parse_order <- function(order) {
  s <- gsub("[^xyz]", "", tolower(paste(order, collapse = "")))
  ch <- strsplit(s, "")[[1]]
  if (length(ch) != 3L || !setequal(ch, c("x", "y", "z"))) {
    .vc3_stop("'order' debe nombrar x, y, z una vez cada una, de adentro hacia afuera, p. ej. \"dz dy dx\".",
              "'order' must name x, y, z once each, from the inside out, e.g. \"dz dy dx\".")
  }
  ch
}

# Turn a limit into a function of the outer variables `outer` (positional).
.vc3_order_bound <- function(b, var, outer) {
  force(b)
  if (!is.function(b)) {
    if (.vc3_is_number(b) && is.finite(b)) {
      v <- as.double(b)
      return(function(...) v)
    }
    .vc3_stop("Los l\u00edmites de '%s' deben ser n\u00fameros finitos o funciones.",
              "The limits of '%s' must be finite numbers or functions.", var)
  }
  fm <- .vc3_formals(b)$names
  fm <- fm[fm != "..."]
  if (length(fm) && all(fm %in% c("x", "y", "z"))) {
    bad <- setdiff(fm, outer)
    if (length(bad)) {
      .vc3_stop("Un l\u00edmite de '%s' depende de '%s', que se integra antes (m\u00e1s adentro) o es la misma variable.",
                "A limit of '%s' depends on '%s', which is integrated earlier (further inside) or is the same variable.",
                var, bad[1])
    }
    return(function(...) {
      v <- stats::setNames(list(...), outer)
      do.call(b, v[fm])
    })
  }
  if (length(fm) > length(outer)) {
    .vc3_stop("Un l\u00edmite de '%s' tiene m\u00e1s argumentos que variables exteriores (%s).",
              "A limit of '%s' has more arguments than outer variables (%s).", var, paste(outer, collapse = ", "))
  }
  k <- length(fm)
  function(...) do.call(b, list(...)[seq_len(k)])
}

# Point in (outer, middle, inner) coordinates -> (x, y, z).
.vc3_order_xyz <- function(R, o, m, i) {
  p <- numeric(3)
  p[match(rev(R$order), c("x", "y", "z"))] <- c(o, m, i)
  p
}

.vc3_order_omi <- function(R, p) p[match(rev(R$order), c("x", "y", "z"))]

.vc3_order_text <- function(R) {
  le <- " \u2264 "
  o <- R$order
  paste0(R$text$outer[1], le, o[3], le, R$text$outer[2], ", ",
         R$text$mid[1], le, o[2], le, R$text$mid[2], ", ",
         R$text$inner[1], le, o[1], le, R$text$inner[2])
}

.vc3_order_dv <- function(R) paste0("d", R$order, collapse = " ")

.vc3_order_iterated <- function(R, symbol = "f") {
  o <- R$order
  lim <- function(t, v) paste0("_{", t[1], "}^{", t[2], "}")
  paste0("\u222b", lim(R$text$outer), " \u222b", lim(R$text$mid), " \u222b", lim(R$text$inner), " ",
         symbol, " ", .vc3_order_dv(R))
}

# ---- slicing animation ----------------------------------------------------------

# Iterated description (outer, middle, inner) of a Cartesian solid, or NULL.
.vc3_as_limits <- function(R) {
  if (R$kind == "solid_limits") return(R)
  cst <- function(v) { force(v); function(...) v }
  mk <- function(order, olim, mlo, mhi, ilo, ihi) {
    list(kind = "solid_limits", order = order, outer_lim = olim, mid_lo = mlo, mid_hi = mhi,
         in_lo = ilo, in_hi = ihi)
  }
  if (R$kind == "cuboid") {
    if (any(!is.finite(c(R$xlim, R$ylim, R$zlim)))) return(NULL)
    return(mk(c("z", "y", "x"), R$xlim, cst(R$ylim[1]), cst(R$ylim[2]), cst(R$zlim[1]), cst(R$zlim[2])))
  }
  if (R$kind != "solid") return(NULL)
  B <- R$base; lo <- R$bottom; hi <- R$top
  switch(B$kind,
    rectangle = mk(c("z", "y", "x"), B$xlim, cst(B$ylim[1]), cst(B$ylim[2]), lo, hi),
    region_x = mk(c("z", "y", "x"), B$xlim, B$lower, B$upper, lo, hi),
    region_y = mk(c("z", "x", "y"), B$ylim, B$left, B$right,
                  function(o, m) lo(m, o), function(o, m) hi(m, o)),
    NULL)
}

.vc3_simpson <- function(y, h) {
  n <- length(y)
  h / 3 * (y[1] + y[n] + 4 * sum(y[seq(2, n - 1, 2)]) + 2 * sum(y[seq(3, n - 2, 2)]))
}

# The outer variable sweeps its interval: each frame shows the section at that
# value, the columns of the innermost integral and the volume (or integral)
# accumulated so far, as in Fubini's theorem.
.vc3_anim_slices <- function(R, k, ms, f = NULL, value = NULL, symbol = "f") {
  L <- .vc3_as_limits(R)
  if (is.null(L)) {
    .vc3_stop("La animaci\u00f3n por cortes necesita un s\u00f3lido cartesiano (vc_solid_limits(), vc_solid() o vc_cuboid()).",
              "The slicing animation needs a Cartesian solid (vc_solid_limits(), vc_solid() or vc_cuboid()).")
  }
  o <- L$order
  xyz <- function(a, b, c) { M <- list(a, b, c); M[match(c("x", "y", "z"), rev(o))] }
  fs <- if (is.null(f)) NULL else .vc3_safe(f)
  # Section integral G(s) = int int f d(inner) d(middle) by Simpson's rule.
  nm <- 40L
  section <- function(s) {
    a <- L$mid_lo(s); b <- L$mid_hi(s)
    if (b - a <= 0) return(0)
    ms_ <- seq(a, b, length.out = nm + 1L)
    inner <- vapply(ms_, function(m) {
      lo <- L$in_lo(s, m); hi <- L$in_hi(s, m)
      if (is.null(fs)) return(hi - lo)
      if (hi - lo <= 0) return(0)
      is <- seq(lo, hi, length.out = nm + 1L)
      .vc3_simpson(vapply(is, function(t) {
        v <- fs(unlist(xyz(s, m, t))); if (length(v) == 1L && is.finite(v)) v else 0
      }, numeric(1)), (hi - lo) / nm)
    }, numeric(1))
    .vc3_simpson(inner, (b - a) / nm)
  }
  nfr <- .vc3_nsteps(k, 20L)
  olim <- L$outer_lim
  sg <- seq(olim[1], olim[2], length.out = 2L * (if (is.null(fs)) 60L else 30L) + 1L)
  G <- vapply(sg, section, numeric(1))
  acc <- c(0, cumsum((G[-1] + G[-length(G)]) / 2 * diff(sg)))
  ss <- seq(olim[1], olim[2], length.out = nfr)
  Gs <- vapply(ss, section, numeric(1))
  Acc <- stats::approx(sg, acc, ss)$y
  vol <- is.null(fs)
  p <- .vc3_draw_region(R, opacity = 0.12, color = "#8a94a6")
  dv <- paste0("d", o, collapse = " ")
  title <- if (vol) .vc3_txt(paste0("Volumen por cortes (", dv, ")"), paste0("Volume by slices (", dv, ")")) else
    paste0("\u222d ", symbol, " ", dv, .vc3_txt(" por cortes", " by slices"))
  tot <- value %||% acc[length(acc)]
  p <- plotly::layout(p, title = paste0(title, .vc3_caveat(
    sprintf("Cada corte %s = constante se integra en %s y %s; luego se suman los cortes.", o[3], o[2], o[1]),
    sprintf("Each section %s = constant is integrated in %s and %s; then the sections are added up.", o[3], o[2], o[1]))))
  sec_lab <- if (vol) .vc3_txt("\u00e1rea del corte", "section area") else .vc3_txt("integral del corte", "section integral")
  acc_lab <- if (vol) .vc3_txt("volumen acumulado", "volume so far") else .vc3_txt("acumulado", "so far")
  traces_for <- function(i) {
    s <- ss[i]
    a <- L$mid_lo(s); b <- L$mid_hi(s)
    u <- seq(0, 1, length.out = 25L)
    mm <- a + u * (b - a)
    lo <- vapply(mm, function(m) L$in_lo(s, m), numeric(1))
    hi <- vapply(mm, function(m) L$in_hi(s, m), numeric(1))
    Mm <- matrix(mm, 25L, 25L, byrow = TRUE)
    Ii <- outer(u, seq_len(25L), function(t, j) lo[j] + t * (hi[j] - lo[j]))
    Ss <- matrix(s, 25L, 25L)
    P <- xyz(Ss, Mm, Ii)
    surf <- list(x = P[[1]], y = P[[2]], z = P[[3]], type = "surface", showscale = FALSE, opacity = 0.9,
                 colorscale = list(c(0, .vc3_pal[["accent"]]), c(1, .vc3_pal[["accent"]])),
                 surfacecolor = matrix(0, 25L, 25L), name = .vc3_txt("corte", "section"), hoverinfo = "skip")
    ring <- xyz(rep(s, 51L), c(mm, rev(mm), mm[1]), c(lo, rev(hi), lo[1]))
    edge <- list(x = ring[[1]], y = ring[[2]], z = ring[[3]], type = "scatter3d", mode = "lines",
                 line = list(color = .vc3_pal[["accent"]], width = 6), showlegend = FALSE, hoverinfo = "skip")
    j <- round(seq(3, 23, length.out = 6))
    cm <- unlist(lapply(j, function(q) c(mm[q], mm[q], NA)))
    ci <- unlist(lapply(j, function(q) c(lo[q], hi[q], NA)))
    col <- xyz(ifelse(is.na(cm), NA, s), cm, ci)
    cols <- list(x = col[[1]], y = col[[2]], z = col[[3]], type = "scatter3d", mode = "lines",
                 name = sprintf(.vc3_txt("columnas en %s", "columns in %s"), o[1]),
                 line = list(color = .vc3_pal[["main"]], width = 5), hoverinfo = "skip")
    list(surf, edge, cols,
         info = sprintf("%s = %.3g<br>%s = %.4g<br>%s = %.4g<br>%s = %.6g", o[3], s, sec_lab, Gs[i],
                        acc_lab, Acc[i], .vc3_txt("total", "total"), tot))
  }
  .vc3_anim(p, traces_for, make.unique(vapply(ss, function(v) if (abs(v) < 1e-12) "0" else trimws(formatC(v, digits = 3, format = "g")), character(1))), paste0(o[3], " = "), ms, redraw = TRUE)
}
