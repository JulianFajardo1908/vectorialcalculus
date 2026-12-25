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
