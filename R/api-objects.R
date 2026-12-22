#' Scalar fields, vector fields, curves and surfaces
#'
#' The 3.0 interface is built around a few objects. Every operation of the
#' package receives one of them and returns another object or a result, so
#' calculations can be chained with the native pipe `|>`, one step at a time.
#'
#' * `vc_scalar_field()` stores \eqn{f:\mathbb{R}^n \to \mathbb{R}}, with
#'   \eqn{n \ge 1}; \eqn{n = 1} covers functions of one variable.
#' * `vc_vector_field()` stores \eqn{F:\mathbb{R}^n \to \mathbb{R}^m}.
#' * `vc_curve()` stores a parametrized curve \eqn{r:[a, b] \to \mathbb{R}^m}.
#' * `vc_surface()` stores a parametrized surface
#'   \eqn{s:[u_0, u_1] \times [v_0, v_1] \to \mathbb{R}^3}, used by surface
#'   integrals, flux and Stokes' theorem.
#'
#' @section Function signatures:
#' Functions may take separate coordinates, as in `\(x, y) x * y`, or one
#' vector, as in `\(p) p[1] * p[2]`. The package counts the required formal
#' arguments: two or more means coordinates; one argument means a function of
#' one variable unless `vars` gives several names, in which case the function
#' receives a named vector. Use `input = "coordinates"` or `input = "vector"`
#' to state it explicitly when it is ambiguous.
#'
#' @section Domains:
#' By default a field is defined on all of \eqn{\mathbb{R}^n}. `domain` restricts
#' it with a region (for example `vc_rectangle(c(0, Inf), c(-1, 1))`) or with
#' a predicate written like the field, for example `\(x, y) x > 0`. Evaluating
#' outside the domain is an error that names the point, never a silent `NaN`.
#'
#' @param f,F Function defining the field.
#' @param vars Optional variable names, such as `c("x", "y")`. By default the
#'   names of the arguments of the function are used.
#' @param domain `NULL` (all of \eqn{\mathbb{R}^n}), a region created by
#'   [vc_rectangle()] and friends, or a predicate function.
#' @param grad Optional exact gradient, written like `f` and returning a vector.
#'   Operations use it instead of finite differences.
#' @param jacobian Optional exact Jacobian matrix of `F`, written like `F`.
#' @param input `"auto"`, `"coordinates"` or `"vector"`; see the section on
#'   function signatures.
#' @return An object of class `vc_scalar_field`, `vc_vector_field`, `vc_curve`
#'   or `vc_surface`, all of which also inherit from `vc_object`.
#' @examples
#' f <- vc_scalar_field(\(x, y) x^2 + y^2)
#' f
#' f |> vc_evaluate(at = c(1, 2))
#'
#' g <- vc_scalar_field(\(x) x^3)            # one variable
#' g |> vc_evaluate(at = 0:3)
#'
#' F <- vc_vector_field(\(x, y) c(-y, x))
#' F |> vc_evaluate(at = c(x = 1, y = 0))
#'
#' r <- vc_curve(\(t) c(cos(t), sin(t), t), t_range = c(0, 2 * pi))
#' r |> vc_evaluate(at = pi)
#'
#' h <- vc_scalar_field(\(x, y) log(x * y), domain = \(x, y) x * y > 0)
#' try(h |> vc_evaluate(at = c(-1, 1)))
#' @name vc_objects
NULL

#' @rdname vc_objects
#' @export
vc_scalar_field <- function(f, vars = NULL, domain = NULL, grad = NULL,
                            input = c("auto", "coordinates", "vector")) {
  if (inherits(f, "vc_scalar_field")) return(f)
  if (inherits(f, "vc_object")) {
    .vc3_stop("'f' ya es un objeto de otra clase (%s).",
              "'f' is already an object of another class (%s).", class(f)[1])
  }
  sig <- .vc3_signature(f, input, vars, "f")
  fn <- .vc3_vectorize_input(f, sig)
  dom <- .vc3_domain(domain, sig)
  if (!is.null(grad)) {
    if (!is.function(grad)) {
      .vc3_stop("'grad' debe ser una funci\u00f3n.", "'grad' must be a function.")
    }
    grad <- .vc3_vectorize_input(grad, sig)
  }
  obj <- structure(list(f = f, fn = fn, n = sig$n, m = 1L, vars = sig$vars,
                        input = sig$input, domain = dom, exact = .vc3_symbolic(f, sig),
                        derivatives = list(grad = grad), symbol = "f"),
                   class = c("vc_scalar_field", "vc_object"))
  m <- .vc3_probe(obj)
  obj$exact <- .vc3_sym_check(obj$exact, 1L)
  if (!is.na(m) && m != 1L) {
    .vc3_stop("'f' devuelve %d valores; para eso use vc_vector_field().",
              "'f' returns %d values; use vc_vector_field() for that.", m)
  }
  obj
}

#' @rdname vc_objects
#' @export
vc_vector_field <- function(F, vars = NULL, domain = NULL, jacobian = NULL,
                            input = c("auto", "coordinates", "vector")) {
  if (inherits(F, "vc_vector_field")) return(F)
  if (inherits(F, "vc_object")) {
    .vc3_stop("'F' ya es un objeto de otra clase (%s).",
              "'F' is already an object of another class (%s).", class(F)[1])
  }
  sig <- .vc3_signature(F, input, vars, "F")
  fn <- .vc3_vectorize_input(F, sig)
  dom <- .vc3_domain(domain, sig)
  if (!is.null(jacobian)) {
    if (!is.function(jacobian)) {
      .vc3_stop("'jacobian' debe ser una funci\u00f3n.", "'jacobian' must be a function.")
    }
    jacobian <- .vc3_vectorize_input(jacobian, sig)
  }
  obj <- structure(list(f = F, fn = fn, n = sig$n, m = NA_integer_, vars = sig$vars,
                        input = sig$input, domain = dom, exact = .vc3_symbolic(F, sig),
                        derivatives = list(jacobian = jacobian), symbol = "F"),
                   class = c("vc_vector_field", "vc_object"))
  obj$m <- .vc3_probe(obj)
  obj$exact <- .vc3_sym_check(obj$exact, obj$m)
  if (identical(obj$m, 1L)) {
    .vc3_stop("'F' devuelve un solo valor; para eso use vc_scalar_field().",
              "'F' returns a single value; use vc_scalar_field() for that.")
  }
  obj
}

#' @rdname vc_objects
#' @param r Function of one parameter `t` returning the point of the curve.
#' @param t_range Parameter interval `c(a, b)`. `NULL` means all real `t`.
#'   Its orientation (from `a` to `b`) matters for line integrals.
#' @param d1,d2,d3 Optional exact first, second and third derivatives of `r`.
#' @export
vc_curve <- function(r, t_range = NULL, d1 = NULL, d2 = NULL, d3 = NULL) {
  if (inherits(r, "vc_curve")) return(r)
  if (!is.function(r)) {
    .vc3_stop("'r' debe ser una funci\u00f3n de t, por ejemplo \\(t) c(cos(t), sin(t)).",
              "'r' must be a function of t, for example \\(t) c(cos(t), sin(t)).")
  }
  fm <- .vc3_formals(r)
  arity <- length(if (length(fm$required)) fm$required else fm$names)
  if (arity > 1L) {
    .vc3_stop("Una curva depende de un solo par\u00e1metro: escriba r como \\(t) c(x(t), y(t)).",
              "A curve depends on one parameter: write r as \\(t) c(x(t), y(t)).")
  }
  t_range <- if (is.null(t_range)) c(-Inf, Inf) else .vc3_range(t_range, "t_range", finite = FALSE)
  for (nm in c("d1", "d2", "d3")) {
    d <- get(nm)
    if (!is.null(d) && !is.function(d)) {
      .vc3_stop("'%s' debe ser una funci\u00f3n de t.", "'%s' must be a function of t.", nm)
    }
  }
  tvar <- if (length(fm$names)) fm$names[1] else "t"
  obj <- structure(list(f = r, fn = function(p) r(p[[1]]), n = 1L, m = NA_integer_,
                        vars = tvar, t_range = t_range, input = "coordinates",
                        exact = .vc3_symbolic(r, list(input = "coordinates", n = 1L)),
                        derivatives = list(d1 = d1, d2 = d2, d3 = d3),
                        breaks = NULL, symbol = "r"),
                   class = c("vc_curve", "vc_object"))
  obj$m <- .vc3_probe(obj)
  obj$exact <- .vc3_sym_check(obj$exact, obj$m)
  if (identical(obj$m, 1L)) {
    .vc3_stop(paste("Una curva necesita al menos dos componentes.",
                    "Para la gr\u00e1fica de y = g(x) use vc_scalar_field(g)."),
              paste("A curve needs at least two components.",
                    "For the graph of y = g(x) use vc_scalar_field(g)."))
  }
  obj
}

#' @rdname vc_objects
#' @param s Function of two parameters, `\(u, v)` or `\(p)`, returning a point
#'   of \eqn{\mathbb{R}^3}.
#' @param u_range,v_range Finite parameter intervals `c(a, b)`.
#' @export
vc_surface <- function(s, u_range, v_range, input = c("auto", "coordinates", "vector")) {
  if (inherits(s, "vc_surface")) return(s)
  input <- match.arg(input)
  if (!is.function(s)) {
    .vc3_stop("'s' debe ser una funci\u00f3n de (u, v).", "'s' must be a function of (u, v).")
  }
  one_arg <- length(.vc3_formals(s)$required) == 1L
  sig <- .vc3_signature(s, input, if (input == "vector" || one_arg) c("u", "v") else NULL, "s")
  if (sig$n != 2L) {
    .vc3_stop("Una superficie depende de dos par\u00e1metros: escriba s como \\(u, v) c(x, y, z).",
              "A surface depends on two parameters: write s as \\(u, v) c(x, y, z).")
  }
  u_range <- .vc3_range(u_range, "u_range")
  v_range <- .vc3_range(v_range, "v_range")
  dom <- vc_rectangle(u_range, v_range)
  dom$vars <- sig$vars
  obj <- structure(list(f = s, fn = .vc3_vectorize_input(s, sig), n = 2L, m = NA_integer_,
                        vars = sig$vars, input = sig$input, u_range = u_range,
                        v_range = v_range,
                        domain = list(type = "region", region = dom,
                                      test = function(p) .vc3_inside(dom, p)),
                        symbol = "s"),
                   class = c("vc_surface", "vc_object"))
  obj$m <- .vc3_probe(obj)
  obj$exact <- .vc3_sym_check(.vc3_symbolic(s, sig), obj$m)
  if (!is.na(obj$m) && obj$m != 3L) {
    .vc3_stop("Una superficie debe devolver puntos de R^3 (3 valores); devuelve %d.",
              "A surface must return points of R^3 (3 values); it returns %d.", obj$m)
  }
  obj
}

# ---- domains ---------------------------------------------------------------

.vc3_domain <- function(domain, sig) {
  if (is.null(domain)) return(NULL)
  if (inherits(domain, "vc_region")) {
    if (domain$dim != sig$n) {
      .vc3_stop("El dominio es una regi\u00f3n de dimensi\u00f3n %d, pero la funci\u00f3n tiene %d variables.",
                "The domain is a region of dimension %d, but the function has %d variables.",
                domain$dim, sig$n)
    }
    return(list(type = "region", region = domain, test = function(p) .vc3_inside(domain, p)))
  }
  if (is.function(domain)) {
    pred <- .vc3_vectorize_input(domain, sig)
    test <- function(p) {
      v <- pred(p)
      if (!is.logical(v) || length(v) != 1L || is.na(v)) {
        .vc3_stop("El predicado del dominio debe devolver TRUE o FALSE en %s.",
                  "The domain predicate must return TRUE or FALSE at %s.",
                  .vc3_format_point(p))
      }
      v
    }
    return(list(type = "predicate", predicate = domain, test = test))
  }
  .vc3_stop("'domain' debe ser NULL, una regi\u00f3n (vc_rectangle(), ...) o una funci\u00f3n l\u00f3gica.",
            "'domain' must be NULL, a region (vc_rectangle(), ...) or a logical function.")
}

.vc3_in_domain <- function(obj, p) {
  if (inherits(obj, "vc_curve")) {
    tol <- .vc3_tol(p[[1]])
    return(p[[1]] >= obj$t_range[1] - tol && p[[1]] <= obj$t_range[2] + tol)
  }
  if (is.null(obj$domain)) return(TRUE)
  obj$domain$test(p)
}

# Try a few points to learn how many values the function returns.
.vc3_probe <- function(obj) {
  n <- obj$n
  if (inherits(obj, "vc_curve")) {
    tr <- obj$t_range
    mid <- if (all(is.finite(tr))) mean(tr) else if (is.finite(tr[1])) tr[1] + 1 else
      if (is.finite(tr[2])) tr[2] - 1 else 0.5
    cands <- as.list(c(mid, 0.5, 1, 0, -0.5))
  } else {
    cands <- list(rep(0.5, n), rep(1, n), 0.3 + 0.1 * seq_len(n), rep(-0.5, n),
                  rep(2, n), rep(0, n))
    if (!is.null(obj$domain) && obj$domain$type == "region") {
      cands <- c(list(.vc3_region_center(obj$domain$region)), cands)
    }
  }
  for (p in cands) {
    names(p) <- obj$vars
    ok <- tryCatch(isTRUE(.vc3_in_domain(obj, p)), error = function(e) FALSE)
    if (!ok) next
    v <- tryCatch(suppressWarnings(obj$fn(p)), error = function(e) NULL)
    if (is.numeric(v) && !is.complex(v) && length(v) && all(is.finite(v)) &&
        is.null(dim(v))) {
      return(length(v))
    }
  }
  NA_integer_
}

.vc3_component_names <- function(obj, m) {
  if (!is.null(obj$components) && length(obj$components) == m) return(obj$components)
  if (inherits(obj, "vc_vector_field")) {
    if (m <= 3L) c("P", "Q", "R")[seq_len(m)] else paste0("F", seq_len(m))
  } else {
    if (m <= 3L) c("x", "y", "z")[seq_len(m)] else paste0("x", seq_len(m))
  }
}

# Wrap any accepted input as a field object (used by operations on bare functions).
.vc3_as_field <- function(f) {
  if (inherits(f, "vc_object")) return(f)
  if (!is.function(f)) {
    .vc3_stop("Se esperaba un campo, una curva o una funci\u00f3n de R.",
              "Expected a field, a curve or an R function.")
  }
  sig <- .vc3_signature(f, "auto", NULL, "f")
  fn <- .vc3_vectorize_input(f, sig)
  tmp <- structure(list(fn = fn, n = sig$n, vars = sig$vars, domain = NULL),
                   class = c("vc_scalar_field", "vc_object"))
  m <- .vc3_probe(tmp)
  if (!is.na(m) && m > 1L) vc_vector_field(f) else vc_scalar_field(f)
}

# ---- printing --------------------------------------------------------------

.vc3_domain_text <- function(obj) {
  d <- obj$domain
  if (is.null(d)) return(.vc3_space(obj$n))
  if (d$type == "region") return(format(d$region))
  paste0(.vc3_txt("puntos donde ", "points where "),
         .vc3_body_text(d$predicate) %||% "<predicado>")
}

.vc3_rule_text <- function(obj) {
  args <- if (obj$input == "vector") "p" else paste(obj$vars, collapse = ", ")
  lhs <- paste0(obj$symbol, "(", args, ")")
  if (!is.null(obj$rule)) return(obj$rule)
  if (!is.null(obj$history)) {
    if (!is.null(obj$exact)) return(paste0(lhs, " = ", .vc3_sym_text(obj$exact)))
    return(paste0(lhs, .vc3_txt(" \u2248 aproximaci\u00f3n num\u00e9rica (motor 2.0)",
                                " \u2248 numerical approximation (2.0 engine)")))
  }
  paste0(lhs, " = ", .vc3_body_text(obj$f) %||% .vc3_txt("<funci\u00f3n>", "<function>"))
}

#' @export
print.vc_scalar_field <- function(x, ...) {
  cat(.vc3_txt("Campo escalar ", "Scalar field "), x$symbol, ": ", .vc3_space(x$n), " \u2192 \u211d\n", sep = "")
  cat("  ", .vc3_rule_text(x), "\n", sep = "")
  if (x$input == "vector") cat("  ", .vc3_txt("variables: ", "variables: "),
                               paste(x$vars, collapse = ", "), "\n", sep = "")
  cat("  ", .vc3_txt("dominio: ", "domain: "), .vc3_domain_text(x), "\n", sep = "")
  if (!is.null(x$derivatives$grad)) cat("  ", .vc3_txt("gradiente exacto dado", "exact gradient supplied"), "\n", sep = "")
  invisible(x)
}

#' @export
print.vc_vector_field <- function(x, ...) {
  cat(.vc3_txt("Campo vectorial ", "Vector field "), x$symbol, ": ", .vc3_space(x$n), " \u2192 ",
      .vc3_space(x$m), "\n", sep = "")
  cat("  ", .vc3_rule_text(x), "\n", sep = "")
  if (x$input == "vector") cat("  variables: ", paste(x$vars, collapse = ", "), "\n", sep = "")
  cat("  ", .vc3_txt("dominio: ", "domain: "), .vc3_domain_text(x), "\n", sep = "")
  if (!is.null(x$derivatives$jacobian)) cat("  ", .vc3_txt("jacobiana exacta dada", "exact Jacobian supplied"), "\n", sep = "")
  invisible(x)
}

#' @export
print.vc_curve <- function(x, ...) {
  tr <- x$t_range
  span <- if (all(is.infinite(tr))) "\u211d" else
    paste0("[", .vc3_num(tr[1]), ", ", .vc3_num(tr[2]), "]")
  cat(.vc3_txt("Curva ", "Curve "), x$symbol, ": ", span, " \u2192 ", .vc3_space(x$m), "\n", sep = "")
  if (!is.null(x$label)) {
    cat("  ", x$label, "\n", sep = "")
  } else if (!is.null(x$history)) {
    cat("  ", .vc3_rule_text(x), "\n", sep = "")
  } else {
    cat("  r(", x$vars, ") = ", .vc3_body_text(x$f) %||% .vc3_txt("<funci\u00f3n>", "<function>"), "\n", sep = "")
  }
  if (!is.null(x$breaks)) {
    cat("  ", .vc3_txt("por tramos: ", "piecewise: "), length(x$breaks) - 1L,
        .vc3_txt(" tramos", " pieces"), "\n", sep = "")
  }
  given <- names(Filter(Negate(is.null), x$derivatives))
  if (length(given)) cat("  ", .vc3_txt("derivadas exactas: ", "exact derivatives: "),
                         paste(given, collapse = ", "), "\n", sep = "")
  invisible(x)
}

#' @export
print.vc_surface <- function(x, ...) {
  cat(.vc3_txt("Superficie ", "Surface "), "s: ", format(x$domain$region, plain = TRUE),
      " \u2192 ", .vc3_space(3L), "\n", sep = "")
  args <- if (x$input == "vector") "p" else paste(x$vars, collapse = ", ")
  if (!is.null(x$rule)) cat("  ", x$rule, "\n", sep = "")
  else cat("  s(", args, ") = ", .vc3_body_text(x$f) %||% .vc3_txt("<funci\u00f3n>", "<function>"), "\n", sep = "")
  invisible(x)
}
