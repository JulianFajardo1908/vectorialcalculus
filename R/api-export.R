#' Export objects and results to LaTeX and JSON
#'
#' * `vc_latex(x)`: LaTeX code for an expression, an object whose rule is a
#'   single expression (scalar and vector fields, curves, Taylor
#'   polynomials) or the value of a result. Paste it in a document between
#'   `$...$`.
#' * `vc_as_json(x)`: a JSON string with what an app (Shiny, webR) needs to
#'   show an object or a result: kind, variables, rule, LaTeX, value, steps
#'   and table. It has no dependencies.
#'
#' @param x An object, a [vc_result], an R expression (call) or a number.
#' @param digits Significant digits for numbers.
#' @param ... Unused.
#' @return A character string (class `vc_latex` or `vc_json`).
#' @examples
#' vc_latex(quote(sin(x)^2 + sqrt(x / 2)))
#' f <- vc_scalar_field(\(x, y) exp(x) * y^2)
#' vc_latex(f)
#' f |> vc_gradient() |> vc_latex()
#' vc_taylor(\(x) cos(x), at = 0, order = 4) |> vc_latex()
#' vc_hessian(f, at = c(0, 1)) |> vc_latex()
#' vc_as_json(vc_gradient(f, at = c(0, 1)))
#' @name vc_export
NULL

.vc3_greek <- c("alpha", "beta", "gamma", "delta", "epsilon", "theta", "lambda", "mu", "rho", "sigma",
                "tau", "phi", "varphi", "psi", "omega", "pi", "kappa", "nu", "xi", "eta", "zeta", "chi")

.vc3_tex_num <- function(v, digits = 6L) {
  if (!is.finite(v)) return(if (is.na(v)) "\\mathrm{NA}" else if (v > 0) "\\infty" else "-\\infty")
  s <- format(signif(v, digits), scientific = FALSE, trim = TRUE)
  if (nchar(s) > 12L) {
    s <- format(signif(v, digits), scientific = TRUE)
    parts <- strsplit(s, "e")[[1]]
    s <- paste0(parts[1], " \\times 10^{", as.integer(parts[2]), "}")
  }
  s
}

.vc3_tex_prec <- function(e) {
  if (!is.call(e)) return(if (is.numeric(e) && length(e) == 1L && e < 0) 2L else 9L)
  op <- as.character(e[[1]])
  if (op %in% c("+", "-")) return(if (length(e) == 2L) 3L else 1L)
  if (op %in% c("*", "/")) return(2L)
  if (op == "^") return(4L)
  9L
}

.vc3_tex <- function(e, digits = 6L) {
  wrap <- function(z, p) {
    t <- .vc3_tex(z, digits)
    if (.vc3_tex_prec(z) < p) paste0("\\left(", t, "\\right)") else t
  }
  if (is.numeric(e)) return(.vc3_tex_num(e, digits))
  if (is.name(e)) {
    s <- as.character(e)
    return(if (s %in% .vc3_greek) paste0("\\", s) else if (s == "pi") "\\pi" else
      if (nchar(s) > 1L) paste0("\\mathrm{", s, "}") else s)
  }
  if (is.logical(e)) return(as.character(e))
  if (!is.call(e)) return(paste(deparse(e), collapse = ""))
  op <- as.character(e[[1]])
  a <- if (length(e) > 1L) e[[2]] else NULL
  b <- if (length(e) > 2L) e[[3]] else NULL
  switch(op,
    "(" = paste0("\\left(", .vc3_tex(a, digits), "\\right)"),
    "+" = if (is.null(b)) .vc3_tex(a, digits) else paste0(.vc3_tex(a, digits), " + ", wrap(b, 2L)),
    "-" = if (is.null(b)) paste0("-", wrap(a, 3L)) else paste0(.vc3_tex(a, digits), " - ", wrap(b, 2L)),
    "*" = {
      unparen <- function(z) if (is.call(z) && identical(z[[1]], as.name("(")) && .vc3_tex_prec(z[[2]]) >= 2L &&
                                 !(is.call(z[[2]]) && identical(z[[2]][[1]], as.name("/")))) z[[2]] else z
      a <- unparen(a); b <- unparen(b)
      la <- wrap(a, 2L); lb <- wrap(b, 2L)
      lead <- b
      while (is.call(lead) && as.character(lead[[1]]) %in% c("*", "^", "/") && length(lead) == 3L) lead <- lead[[2]]
      sep <- if (is.numeric(lead)) " \\cdot " else " "
      if (is.call(a) && identical(a[[1]], as.name("/")) && is.numeric(a[[2]])) sep <- " "
      paste0(la, sep, lb)
    },
    "/" = paste0("\\frac{", .vc3_tex(a, digits), "}{", .vc3_tex(b, digits), "}"),
    "^" = {
      while (is.call(b) && identical(b[[1]], as.name("("))) b <- b[[2]]
      base <- if (is.call(a) && !identical(a[[1]], as.name("("))) paste0("\\left(", .vc3_tex(a, digits), "\\right)") else
        wrap(a, 5L)
      if (is.call(a) && as.character(a[[1]]) %in% c("sin", "cos", "tan", "sinh", "cosh", "tanh") &&
          is.numeric(b) && b > 0 && b == round(b)) {
        return(paste0("\\", as.character(a[[1]]), "^{", .vc3_tex(b, digits), "}\\left(",
                      .vc3_tex(a[[2]], digits), "\\right)"))
      }
      paste0(base, "^{", .vc3_tex(b, digits), "}")
    },
    sqrt = paste0("\\sqrt{", .vc3_tex(a, digits), "}"),
    exp = paste0("e^{", .vc3_tex(a, digits), "}"),
    abs = paste0("\\left|", .vc3_tex(a, digits), "\\right|"),
    log = if (is.null(b)) paste0("\\ln\\left(", .vc3_tex(a, digits), "\\right)") else
      paste0("\\log_{", .vc3_tex(b, digits), "}\\left(", .vc3_tex(a, digits), "\\right)"),
    sin = , cos = , tan = , sinh = , cosh = , tanh = , arcsin = , arccos = , arctan = ,
    asin = , acos = , atan = {
      nm <- c(asin = "arcsin", acos = "arccos", atan = "arctan")[op]
      nm <- if (is.na(nm)) op else nm
      paste0("\\", nm, "\\left(", .vc3_tex(a, digits), "\\right)")
    },
    paste0("\\operatorname{", op, "}\\left(",
           paste(vapply(as.list(e)[-1], .vc3_tex, character(1), digits = digits), collapse = ", "), "\\right)"))
}

.vc3_tex_value <- function(v, digits) {
  if (is.matrix(v)) {
    rows <- apply(v, 1, function(r) paste(vapply(r, .vc3_tex_num, character(1), digits = digits), collapse = " & "))
    return(paste0("\\begin{pmatrix} ", paste(rows, collapse = " \\\\ "), " \\end{pmatrix}"))
  }
  if (is.numeric(v) && length(v) == 1L) return(.vc3_tex_num(v, digits))
  if (is.numeric(v)) return(paste0("\\left(", paste(vapply(v, .vc3_tex_num, character(1), digits = digits),
                                                    collapse = ", "), "\\right)"))
  if (is.logical(v) && length(v) == 1L) return(paste0("\\text{", v, "}"))
  .vc3_stop("No hay una forma LaTeX para este valor.", "There is no LaTeX form for this value.")
}

.vc3_tex_sym <- function(sym, digits) {
  parts <- vapply(sym$exprs, .vc3_tex, character(1), digits = digits)
  if (!is.null(sym$dim)) {
    M <- matrix(parts, sym$dim[1], sym$dim[2])
    rows <- apply(M, 1, paste, collapse = " & ")
    return(paste0("\\begin{pmatrix} ", paste(rows, collapse = " \\\\ "), " \\end{pmatrix}"))
  }
  if (length(parts) == 1L) parts else paste0("\\left(", paste(parts, collapse = ", "), "\\right)")
}

.vc3_tex_symbol <- function(s) {
  from <- c("\u2207", "\u00d7", "\u03c6", "\u03ba", "\u03c4", "\u0394", "\u00b7")
  to <- c("\\nabla ", "\\times ", "\\varphi", "\\kappa", "\\tau", "\\Delta ", "\\cdot ")
  for (k in seq_along(from)) s <- gsub(from[k], to[k], s, fixed = TRUE)
  gsub("^T([0-9]+)_(.*)$", "T_{\\1}\\2", s)
}

#' @rdname vc_export
#' @export
vc_latex <- function(x, digits = 6L, ...) UseMethod("vc_latex")

.vc3_as_latex <- function(s) structure(s, class = "vc_latex")

#' @export
print.vc_latex <- function(x, ...) {
  cat(unclass(x), "\n", sep = "")
  invisible(x)
}

#' @export
vc_latex.default <- function(x, digits = 6L, ...) {
  if (is.call(x) || is.name(x)) return(.vc3_as_latex(.vc3_tex(x, digits)))
  if (is.expression(x) && length(x) == 1L) return(.vc3_as_latex(.vc3_tex(x[[1]], digits)))
  if (is.numeric(x) || is.logical(x)) return(.vc3_as_latex(.vc3_tex_value(x, digits)))
  .vc3_stop("vc_latex() necesita una expresi\u00f3n, un n\u00famero, un objeto o un resultado.",
            "vc_latex() needs an expression, a number, an object or a result.")
}

#' @export
vc_latex.function <- function(x, digits = 6L, ...) vc_latex(.vc3_as_field(x), digits = digits)

#' @export
vc_latex.vc_object <- function(x, digits = 6L, ...) {
  if (is.null(x$exact)) {
    .vc3_stop("%s no es una sola expresi\u00f3n, as\u00ed que no tiene forma LaTeX exacta.",
              "%s is not a single expression, so it has no exact LaTeX form.", x$symbol %||% "x")
  }
  vars <- if (x$input == "vector") "p" else paste(x$vars, collapse = ", ")
  .vc3_as_latex(paste0(.vc3_tex_symbol(x$symbol %||% "f"), "(", vars, ") = ", .vc3_tex_sym(x$exact, digits)))
}

#' @export
vc_latex.vc_result <- function(x, digits = 6L, ...) {
  v <- vc_value(x)
  if (is.data.frame(v)) {
    .vc3_stop("Este resultado es una tabla; use as.data.frame().", "This result is a table; use as.data.frame().")
  }
  .vc3_as_latex(.vc3_tex_value(v, digits))
}

# ---- JSON ---------------------------------------------------------------------

.vc3_json_str <- function(s) {
  s <- enc2utf8(as.character(s))
  s <- gsub("\\", "\\\\", s, fixed = TRUE)
  s <- gsub("\"", "\\\"", s, fixed = TRUE)
  s <- gsub("\n", "\\n", s, fixed = TRUE)
  s <- gsub("\t", "\\t", s, fixed = TRUE)
  s <- gsub("\r", "\\r", s, fixed = TRUE)
  paste0("\"", s, "\"")
}

.vc3_json <- function(v, digits = 15L) {
  if (is.null(v)) return("null")
  if (is.data.frame(v)) {
    rows <- lapply(seq_len(nrow(v)), function(i) as.list(v[i, , drop = FALSE]))
    return(paste0("[", paste(vapply(rows, .vc3_json, character(1), digits = digits), collapse = ","), "]"))
  }
  if (is.matrix(v)) {
    return(paste0("[", paste(apply(v, 1, function(r) .vc3_json(unname(r), digits)), collapse = ","), "]"))
  }
  if (is.list(v)) {
    nm <- names(v)
    items <- vapply(v, .vc3_json, character(1), digits = digits)
    if (is.null(nm) || any(!nzchar(nm))) return(paste0("[", paste(items, collapse = ","), "]"))
    return(paste0("{", paste(.vc3_json_str(nm), items, sep = ":", collapse = ","), "}"))
  }
  scalar <- function(z) {
    if (is.na(z)) return("null")
    if (is.logical(z)) return(if (z) "true" else "false")
    if (is.numeric(z)) return(if (is.finite(z)) format(signif(z, digits), digits = digits, scientific = FALSE,
                                                       trim = TRUE) |> (\(s) if (nchar(s) > 25) format(signif(z, digits), scientific = TRUE) else s)() else "null")
    .vc3_json_str(z)
  }
  if (is.factor(v)) v <- as.character(v)
  if (length(v) == 1L && is.null(names(v))) return(scalar(v))
  out <- vapply(v, scalar, character(1))
  if (!is.null(names(v)) && all(nzchar(names(v)))) {
    return(paste0("{", paste(.vc3_json_str(names(v)), out, sep = ":", collapse = ","), "}"))
  }
  paste0("[", paste(out, collapse = ","), "]")
}

.vc3_object_info <- function(x, digits) {
  kind <- intersect(class(x), c("vc_taylor", "vc_scalar_field", "vc_vector_field", "vc_matrix_field",
                                "vc_curve", "vc_surface"))[1]
  list(kind = sub("^vc_", "", kind %||% class(x)[1]), symbol = x$symbol, vars = as.list(x$vars),
       n = x$n, m = x$m, rule = .vc3_rule_text(x),
       latex = if (!is.null(x$exact)) unclass(vc_latex(x, digits = 6L)) else NULL,
       steps = as.list(x$history %||% character()))
}

#' @rdname vc_export
#' @export
vc_as_json <- function(x, digits = 15L, ...) {
  info <- if (inherits(x, "vc_result")) {
    v <- vc_value(x)
    list(kind = "result", operation = x$operation, label = x$label,
         value = if (is.data.frame(v)) NULL else if (is.matrix(v)) v else as.list(v),
         status = x$status, reliable = all(x$reliable), methods = as.list(unique(x$methods)),
         error = x$error, region = x$region_text,
         points = if (!x$single && !is.null(x$points)) x$points else NULL,
         latex = tryCatch(unclass(vc_latex(x)), error = function(e) NULL),
         steps = as.list(x$steps), table = x$table %||% if (is.data.frame(v)) v else NULL,
         object = if (inherits(x$object, "vc_object")) .vc3_object_info(x$object, digits) else NULL)
  } else if (inherits(x, "vc_object")) {
    .vc3_object_info(x, digits)
  } else if (inherits(x, "vc_region")) {
    list(kind = "region", region = x$kind, dim = x$dim, text = format(x, plain = TRUE))
  } else {
    .vc3_stop("vc_as_json() necesita un objeto, una regi\u00f3n o un resultado del paquete.",
              "vc_as_json() needs an object, a region or a result of the package.")
  }
  info <- Filter(Negate(is.null), info)
  structure(.vc3_json(info, digits), class = "vc_json")
}

#' @export
print.vc_json <- function(x, ...) {
  cat(unclass(x), "\n", sep = "")
  invisible(x)
}
