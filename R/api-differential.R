#' Differential operations
#'
#' Each operation takes an object (or a plain R function) as its first
#' argument, so calculations chain with `|>`:
#'
#' * Without `at`, it returns another object: the derived field, ready for the
#'   next step of the chain. `f |> vc_gradient()` is a vector field and
#'   `f |> vc_gradient() |> vc_divergence()` a scalar field.
#' * With `at`, it returns a [vc_result] with the value at one or several
#'   points (a vector, a matrix with one point per row, or a data frame).
#'
#' When the field is written as one expression in its coordinates, such as
#' `\(x, y) x^2 * y`, derivatives are computed exactly with [stats::D()] and
#' each step is shown as a formula. Otherwise, or when `D()` does not know a
#' function, the finite-difference engine of version 2.0 is used, with its
#' stability checks; near the border of a domain it switches to one-sided
#' differences.
#'
#' | Operation | Applies to | Without `at` returns |
#' |---|---|---|
#' | `vc_partial(x, var)` | scalar field | scalar field |
#' | `vc_derivative(x, order)` | one-variable field, curve | field or curve |
#' | `vc_gradient(x)` | scalar field | vector field |
#' | `vc_directional(x, u)` | scalar field | scalar field |
#' | `vc_hessian(x)` | scalar field | matrix field |
#' | `vc_laplacian(x)` | scalar field | scalar field |
#' | `vc_jacobian(x)` | vector field, curve | matrix field |
#' | `vc_divergence(x)` | vector field with n = m | scalar field |
#' | `vc_curl(x)` | vector field in 2D or 3D | scalar (2D) or vector (3D) field |
#'
#' @param x A field or curve, or a plain function (wrapped with
#'   [vc_scalar_field()] or [vc_vector_field()]).
#' @param at Optional point or points where to evaluate.
#' @param var Variable, by name (`"x"`) or position.
#' @param u Direction vector; it is normalized to a unit vector.
#' @param order Order of the derivative, from 1 to 3.
#' @param control Numerical settings from [vc_control()].
#' @param ... Unused.
#' @return An object (`vc_scalar_field`, `vc_vector_field`, `vc_curve` or
#'   `vc_matrix_field`) or a [vc_result].
#' @examples
#' f <- vc_scalar_field(\(x, y) x^2 * y)
#' f |> vc_gradient()
#' f |> vc_gradient(at = c(1, 2))
#' f |> vc_gradient() |> vc_divergence() |> vc_evaluate(at = c(1, 1))
#' f |> vc_hessian(at = c(1, 2))
#' f |> vc_directional(u = c(1, 1), at = c(1, 2))
#'
#' F <- vc_vector_field(\(x, y, z) c(y * z, x * z, x * y))
#' F |> vc_curl(at = c(1, 2, 3))         # conservative: zero curl
#' F |> vc_divergence()
#'
#' vc_scalar_field(\(x) sin(x)) |> vc_derivative(order = 2)
#' vc_curve(\(t) c(cos(t), sin(t), t)) |> vc_derivative(at = 0)
#'
#' # Not an expression: the 2.0 engine approximates it
#' g <- vc_scalar_field(\(x, y) if (x > 0) x * y else 0)
#' g |> vc_gradient(at = c(1, 2))
#' @name vc_differential
NULL

# ---- shared machinery ---------------------------------------------------------

.vc3_engine_args <- function(ctl) {
  list(h = ctl$h, atol = ctl$tol %||% 1e-8, rtol = ctl$rel_tol %||% 1e-4, warn = FALSE)
}

# Central differences unless the stencil leaves the domain.
.vc3_fd_method <- function(obj, p, ctl) {
  if (is.null(obj$domain) && !inherits(obj, "vc_curve")) return("central")
  h <- if (is.null(ctl$h)) 1e-4 * pmax(1, abs(p)) else rep(ctl$h, length(p))
  fits <- function(sgn) {
    all(vapply(seq_along(p), function(i) {
      q <- p; q[i] <- q[i] + sgn * h[i]
      isTRUE(tryCatch(.vc3_in_domain(obj, q), error = function(e) FALSE))
    }, logical(1)))
  }
  if (fits(1) && fits(-1)) "central" else if (fits(1)) "forward" else if (fits(-1)) "backward" else "central"
}

.vc3_call_engine <- function(engine, obj, p, ctl, ..., method = TRUE) {
  a <- .vc3_engine_args(ctl)
  m <- .vc3_fd_method(obj, p, ctl)
  args <- c(list(obj$fn, p), list(...), a)
  if (method) args$method <- m
  res <- do.call(engine, args)
  list(res = res, method = if (method) m else "central")
}

.vc3_define_step <- function(obj) {
  paste0(.vc3_txt("Se define ", "Define "), .vc3_rule_text(obj))
}

.vc3_op_step <- function(label, args, sym) {
  lhs <- paste0(label, "(", args, ")")
  if (!is.null(sym)) {
    if (!is.null(sym$dim)) {
      cells <- vapply(sym$exprs, function(e) paste(deparse(e, width.cutoff = 500L), collapse = " "), character(1))
      m <- matrix(cells, sym$dim[1], sym$dim[2])
      rows <- apply(m, 1, function(r) paste0("[", paste(r, collapse = ", "), "]"))
      return(paste0(lhs, " = ", paste(rows, collapse = " ")))
    }
    return(paste0(lhs, " = ", .vc3_sym_text(sym)))
  }
  paste0(lhs, .vc3_txt(": se aproxima con diferencias finitas (motor 2.0)",
                       ": approximated with finite differences (2.0 engine)"))
}

# Build the derived object (no 'at') or evaluate at points (with 'at').
.vc3_apply <- function(x, at, ctl, op, label, pointwise, out_class, sym = NULL,
                       m = NA_integer_, dims = NULL, names = NULL, step = NULL) {
  args <- if (inherits(x, "vc_curve") || x$input != "vector") paste(x$vars, collapse = ", ") else "p"
  rule <- step
  step <- step %||% .vc3_op_step(label, args, sym)
  history <- c(x$history %||% .vc3_define_step(x), step)
  if (is.null(at)) {
    fn <- function(p) {
      names(p) <- x$vars
      pointwise(p)$value
    }
    base <- list(f = NULL, fn = fn, n = x$n, m = m, vars = x$vars,
                 input = if (inherits(x, "vc_curve")) "coordinates" else x$input,
                 domain = x$domain, exact = sym, derivatives = list(), symbol = label,
                 history = history, parent = x, operation = op, dims = dims,
                 components = names, rule = rule)
    if (inherits(x, "vc_curve")) {
      if (out_class == "vc_curve") {
        base$t_range <- x$t_range
      } else {
        I <- vc_interval(x$t_range[1], x$t_range[2])
        base$domain <- list(type = "region", region = I, test = function(p) .vc3_inside(I, p))
      }
    }
    return(structure(base, class = c(out_class, "vc_object")))
  }
  pts <- .vc3_points(at, x$vars)
  P <- pts$points
  k <- nrow(P)
  values <- vector("list", k); raw <- vector("list", k)
  reliable <- logical(k); methods <- character(k)
  for (i in seq_len(k)) {
    p <- P[i, ]
    names(p) <- x$vars
    if (!isTRUE(.vc3_in_domain(x, p))) {
      .vc3_stop("El punto %s est\u00e1 fuera del dominio de %s.",
                "The point %s is outside the domain of %s.", .vc3_format_point(p), x$symbol)
    }
    f0 <- tryCatch(suppressWarnings(as.double(x$fn(p))), error = function(e) NA_real_)
    if (!length(f0) || any(!is.finite(f0))) {
      .vc3_stop("%s no est\u00e1 definida (no da un valor finito) en %s; la derivada no existe all\u00ed.",
                "%s is not defined (not finite) at %s; the derivative does not exist there.",
                x$symbol, .vc3_format_point(p))
    }
    r <- pointwise(p)
    v <- r$value
    if (any(!is.finite(v))) {
      .vc3_stop("%s no es finita en %s. Revise el dominio y la suavidad de %s.",
                "%s is not finite at %s. Check the domain and smoothness of %s.",
                label, .vc3_format_point(p), x$symbol)
    }
    if (!is.null(dims)) v <- matrix(v, dims$d[1], dims$d[2], dimnames = dims$names)
    if (!is.matrix(v) && length(v) > 1L && !is.null(names)) names(v) <- names
    values[[i]] <- v; raw[i] <- list(r$raw); reliable[i] <- isTRUE(r$reliable)
    methods[i] <- r$method
  }
  eval_step <- if (pts$single) {
    if (is.matrix(values[[1]])) {
      paste0(.vc3_txt("Evaluar en ", "Evaluate at "), .vc3_format_point(P[1, ]))
    } else {
      paste0(.vc3_txt("Evaluar en ", "Evaluate at "), .vc3_format_point(P[1, ]), ": ",
             label, " = ", .vc3_format_value(values[[1]]))
    }
  } else {
    paste0(.vc3_txt("Evaluar en ", "Evaluate at "), k, .vc3_txt(" puntos", " points"))
  }
  if (any(!reliable)) {
    .vc3_maybe_warn(ctl, label)
  }
  .vc3_result(op, label, x, P, values, reliable, methods, raw, c(history, eval_step),
              pts$single, names)
}

.vc3_maybe_warn <- function(ctl, label) {
  if (isTRUE(ctl$warn)) {
    .vc3_warn("%s: alguna comprobaci\u00f3n num\u00e9rica no pas\u00f3; vea summary().",
              "%s: some numerical check did not pass; see summary().", label)
  }
}

.vc3_sym_comp <- function(sym, i) {
  if (is.null(sym) || i > length(sym$exprs)) return(NULL)
  list(exprs = sym$exprs[i], vars = sym$vars, env = sym$env)
}

.vc3_sym_pointwise <- function(sym, dims = NULL) {
  f <- .vc3_sym_fn(sym)
  function(p) list(value = f(p), reliable = TRUE, method = "symbolic", raw = NULL)
}

.vc3_require <- function(x, classes, op) {
  if (!inherits(x, classes)) {
    .vc3_stop("%s no se aplica a un objeto de clase '%s'.",
              "%s does not apply to an object of class '%s'.", op, class(x)[1])
  }
}

.vc3_var_index <- function(x, var) {
  if (is.character(var) && length(var) == 1L && var %in% x$vars) return(match(var, x$vars))
  if (is.numeric(var) && length(var) == 1L && var %in% seq_len(x$n)) return(as.integer(var))
  .vc3_stop("'var' debe ser una de las variables (%s) o su posici\u00f3n.",
            "'var' must be one of the variables (%s) or its position.", paste(x$vars, collapse = ", "))
}

.vc3_sub <- function(var) paste0("_", var)

# Symbol of an object inside a new label: derived objects get parentheses.
.vc3_sym_name <- function(x) if (is.null(x$history)) x$symbol else paste0("(", x$symbol, ")")

# ---- generics ------------------------------------------------------------------

#' @rdname vc_differential
#' @export
vc_partial <- function(x, var, at = NULL, control = NULL, ...) UseMethod("vc_partial")
#' @rdname vc_differential
#' @export
vc_derivative <- function(x, at = NULL, order = 1L, control = NULL, ...) UseMethod("vc_derivative")
#' @rdname vc_differential
#' @export
vc_gradient <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_gradient")
#' @rdname vc_differential
#' @export
vc_directional <- function(x, u, at = NULL, control = NULL, ...) UseMethod("vc_directional")
#' @rdname vc_differential
#' @export
vc_hessian <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_hessian")
#' @rdname vc_differential
#' @export
vc_laplacian <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_laplacian")
#' @rdname vc_differential
#' @export
vc_jacobian <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_jacobian")
#' @rdname vc_differential
#' @export
vc_divergence <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_divergence")
#' @rdname vc_differential
#' @export
vc_curl <- function(x, at = NULL, control = NULL, ...) UseMethod("vc_curl")

#' @export
vc_partial.function <- function(x, ...) vc_partial(.vc3_as_field(x), ...)
#' @export
vc_derivative.function <- function(x, ...) vc_derivative(.vc3_as_field(x), ...)
#' @export
vc_gradient.function <- function(x, ...) vc_gradient(.vc3_as_field(x), ...)
#' @export
vc_directional.function <- function(x, ...) vc_directional(.vc3_as_field(x), ...)
#' @export
vc_hessian.function <- function(x, ...) vc_hessian(.vc3_as_field(x), ...)
#' @export
vc_laplacian.function <- function(x, ...) vc_laplacian(.vc3_as_field(x), ...)
#' @export
vc_jacobian.function <- function(x, ...) vc_jacobian(.vc3_as_field(x), ...)
#' @export
vc_divergence.function <- function(x, ...) vc_divergence(.vc3_as_field(x), ...)
#' @export
vc_curl.function <- function(x, ...) vc_curl(.vc3_as_field(x), ...)

#' @export
vc_partial.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_partial()")
#' @export
vc_derivative.default <- function(x, ...) .vc3_require(x, c("vc_scalar_field", "vc_curve"), "vc_derivative()")
#' @export
vc_gradient.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_gradient()")
#' @export
vc_directional.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_directional()")
#' @export
vc_hessian.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_hessian()")
#' @export
vc_laplacian.default <- function(x, ...) .vc3_require(x, "vc_scalar_field", "vc_laplacian()")
#' @export
vc_jacobian.default <- function(x, ...) .vc3_require(x, c("vc_vector_field", "vc_curve"), "vc_jacobian()")
#' @export
vc_divergence.default <- function(x, ...) .vc3_require(x, "vc_vector_field", "vc_divergence()")
#' @export
vc_curl.default <- function(x, ...) .vc3_require(x, "vc_vector_field", "vc_curl()")

# ---- scalar fields -----------------------------------------------------------

#' @export
vc_partial.vc_scalar_field <- function(x, var, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  i <- .vc3_var_index(x, var)
  sym <- .vc3_sym_d(x$exact, i)
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_partial, x, p, ctl, i)
    list(value = e$res$estimate, reliable = e$res$reliable, method = e$method, raw = e$res)
  }
  label <- paste0("\u2202", .vc3_sym_name(x), "/\u2202", x$vars[i])
  .vc3_apply(x, at, ctl, "partial", label, pointwise, "vc_scalar_field", sym, 1L)
}

#' @export
vc_gradient.vc_scalar_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  sym <- if (is.null(x$exact)) NULL else .vc3_sym_stack(lapply(seq_len(x$n), function(i) .vc3_sym_d(x$exact, i)))
  exact <- x$derivatives$grad
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else if (!is.null(exact)) {
    function(p) list(value = as.double(exact(p)), reliable = TRUE, method = "exact", raw = NULL)
  } else function(p) {
    e <- .vc3_call_engine(.vc2_gradient, x, p, ctl)
    list(value = unname(e$res$estimate), reliable = e$res$reliable, method = e$method, raw = e$res)
  }
  .vc3_apply(x, at, ctl, "gradient", paste0("\u2207", .vc3_sym_name(x)), pointwise, "vc_vector_field",
             sym, x$n, names = paste0(if (is.null(x$history)) x$symbol else "grad", .vc3_sub(x$vars)))
}

#' @export
vc_directional.vc_scalar_field <- function(x, u, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  if (missing(u)) .vc3_stop("Falta la direcci\u00f3n 'u'.", "Missing the direction 'u'.")
  u <- .vc3_vec(u, "u")
  if (length(u) != x$n) {
    .vc3_stop("'u' debe tener %d componentes.", "'u' must have %d components.", x$n)
  }
  u <- as.double(vc_unit(u))
  sym <- NULL
  if (!is.null(x$exact)) {
    parts <- lapply(seq_len(x$n), function(i) .vc3_sym_d(x$exact, i))
    if (!any(vapply(parts, is.null, logical(1)))) {
      terms <- lapply(seq_len(x$n), function(i) call("*", signif(u[i], 15), parts[[i]]$exprs[[1]]))
      e <- .vc3_sym_clean(Reduce(function(a, b) call("+", a, b), terms))
      sym <- list(exprs = list(e), vars = x$exact$vars, env = x$exact$env)
    }
  }
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_directional, x, p, ctl, u)
    list(value = e$res$estimate, reliable = e$res$reliable, method = e$method, raw = e$res)
  }
  label <- paste0("D_u ", .vc3_sym_name(x))
  r <- .vc3_apply(x, at, ctl, "directional", label, pointwise, "vc_scalar_field", sym, 1L)
  if (inherits(r, "vc_object")) r$u <- u
  r
}

.vc3_hessian_sym <- function(x) {
  if (is.null(x$exact)) return(NULL)
  cols <- lapply(seq_len(x$n), function(j) {
    gj <- .vc3_sym_d(x$exact, j)
    .vc3_sym_stack(lapply(seq_len(x$n), function(i) .vc3_sym_d(gj, i)))
  })
  s <- .vc3_sym_stack(cols)
  if (!is.null(s)) s$dim <- c(x$n, x$n)
  s
}

#' @export
vc_hessian.vc_scalar_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  sym <- .vc3_hessian_sym(x)
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_hessian, x, p, ctl, method = FALSE)
    list(value = as.vector(e$res$estimate), reliable = e$res$all_reliable, method = "central", raw = e$res)
  }
  dims <- list(d = c(x$n, x$n), names = list(x$vars, x$vars))
  .vc3_apply(x, at, ctl, "hessian", paste0("H", .vc3_sym_name(x)), pointwise, "vc_matrix_field",
             sym, x$n * x$n, dims = dims)
}

#' @export
vc_laplacian.vc_scalar_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  sym <- if (is.null(x$exact)) NULL else
    .vc3_sym_sum(lapply(seq_len(x$n), function(i) .vc3_sym_d(.vc3_sym_d(x$exact, i), i)))
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_hessian, x, p, ctl, method = FALSE)
    list(value = sum(diag(e$res$estimate)), reliable = all(diag(e$res$reliable)),
         method = "central", raw = e$res)
  }
  .vc3_apply(x, at, ctl, "laplacian", paste0("\u2207\u00b2", .vc3_sym_name(x)), pointwise,
             "vc_scalar_field", sym, 1L)
}

#' @export
vc_derivative.vc_scalar_field <- function(x, at = NULL, order = 1L, control = NULL, ...) {
  if (x$n != 1L) {
    .vc3_stop("%s tiene %d variables: use vc_partial(), vc_gradient() o vc_directional().",
              "%s has %d variables: use vc_partial(), vc_gradient() or vc_directional().",
              x$symbol, x$n)
  }
  order <- .vc3_order(order)
  if (order > 1L) {
    return(vc_derivative(vc_derivative(x, order = order - 1L, control = control),
                         at = at, control = control))
  }
  ctl <- .vc3_control(control)
  sym <- .vc3_sym_d(x$exact, 1L)
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    m <- .vc3_fd_method(x, p, ctl)
    a <- .vc3_engine_args(ctl)
    res <- .vc2_derivative(function(z) x$fn(stats::setNames(z, x$vars)), unname(p), method = m,
                           h = a$h, atol = a$atol, rtol = a$rtol, warn = FALSE)
    list(value = res$estimate, reliable = res$reliable, method = m, raw = res)
  }
  .vc3_apply(x, at, ctl, "derivative", paste0(x$symbol, "\u2032"), pointwise,
             "vc_scalar_field", sym, 1L)
}

.vc3_order <- function(order) {
  if (!is.numeric(order) || length(order) != 1L || !order %in% 1:3) {
    .vc3_stop("'order' debe ser 1, 2 o 3.", "'order' must be 1, 2 or 3.")
  }
  as.integer(order)
}

# ---- curves ------------------------------------------------------------------

#' @export
vc_derivative.vc_curve <- function(x, at = NULL, order = 1L, control = NULL, ...) {
  order <- .vc3_order(order)
  if (order > 1L) {
    return(vc_derivative(vc_derivative(x, order = order - 1L, control = control),
                         at = at, control = control))
  }
  ctl <- .vc3_control(control)
  sym <- .vc3_sym_d(x$exact, 1L)
  given <- x$derivatives$d1
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else if (!is.null(given)) {
    function(p) list(value = as.double(given(p[[1]])), reliable = TRUE, method = "exact", raw = NULL)
  } else function(p) {
    e <- .vc3_call_engine(.vc2_jacobian, x, p, ctl)
    list(value = as.vector(e$res$estimate), reliable = e$res$all_reliable, method = e$method, raw = e$res)
  }
  m <- x$m
  comp <- if (is.na(m)) NULL else paste0(.vc3_component_names(x, m), .vc3_sub(x$vars))
  out <- .vc3_apply(x, at, ctl, "derivative", paste0(x$symbol, "\u2032"), pointwise, "vc_curve",
                    sym, m, names = comp)
  if (inherits(out, "vc_curve")) {
    d <- x$derivatives
    out$derivatives <- list(d1 = d$d2, d2 = d$d3, d3 = NULL)
  }
  out
}

# ---- vector fields -------------------------------------------------------------

.vc3_jacobian_sym <- function(x) {
  if (is.null(x$exact)) return(NULL)
  s <- .vc3_sym_stack(lapply(seq_len(x$n), function(j) .vc3_sym_d(x$exact, j)))
  if (!is.null(s)) s$dim <- c(length(x$exact$exprs), x$n)
  s
}

#' @export
vc_jacobian.vc_vector_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  sym <- .vc3_jacobian_sym(x)
  m <- x$m
  if (is.na(m) && !is.null(x$exact)) m <- length(x$exact$exprs)
  exact <- x$derivatives$jacobian
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else if (!is.null(exact)) {
    function(p) list(value = as.vector(exact(p)), reliable = TRUE, method = "exact", raw = NULL)
  } else function(p) {
    e <- .vc3_call_engine(.vc2_jacobian, x, p, ctl)
    list(value = as.vector(e$res$estimate), reliable = e$res$all_reliable, method = e$method, raw = e$res)
  }
  if (is.na(m)) {
    .vc3_stop("No se pudo saber cu\u00e1ntas componentes tiene %s; eval\u00faelo antes en un punto.",
              "Could not tell how many components %s has; evaluate it at a point first.", x$symbol)
  }
  dims <- list(d = c(m, x$n), names = list(.vc3_component_names(x, m), x$vars))
  .vc3_apply(x, at, ctl, "jacobian", paste0("J", .vc3_sym_name(x)), pointwise, "vc_matrix_field",
             sym, m * x$n, dims = dims)
}

#' @export
vc_jacobian.vc_curve <- function(x, at = NULL, control = NULL, ...) {
  vc_derivative(x, at = at, control = control)
}

.vc3_square <- function(x, what) {
  m <- if (is.na(x$m) && !is.null(x$exact)) length(x$exact$exprs) else x$m
  if (is.na(m) || m != x$n) {
    .vc3_stop("%s necesita un campo con tantas componentes como variables (aqu\u00ed %d y %s).",
              "%s needs a field with as many components as variables (here %d and %s).",
              what, x$n, format(m))
  }
  m
}

#' @export
vc_divergence.vc_vector_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  .vc3_square(x, "vc_divergence()")
  sym <- if (is.null(x$exact)) NULL else
    .vc3_sym_sum(lapply(seq_len(x$n), function(i) .vc3_sym_d(.vc3_sym_comp(x$exact, i), i)))
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_divergence, x, p, ctl)
    list(value = e$res$estimate, reliable = e$res$reliable, method = e$method, raw = e$res)
  }
  .vc3_apply(x, at, ctl, "divergence", paste0("\u2207\u00b7", .vc3_sym_name(x)), pointwise,
             "vc_scalar_field", sym, 1L)
}

#' @export
vc_curl.vc_vector_field <- function(x, at = NULL, control = NULL, ...) {
  ctl <- .vc3_control(control)
  m <- .vc3_square(x, "vc_curl()")
  if (!m %in% 2:3) {
    .vc3_stop("El rotacional se define en 2D (escalar) y 3D (vector).",
              "The curl is defined in 2D (a scalar) and 3D (a vector).")
  }
  label <- paste0("\u2207\u00d7", .vc3_sym_name(x))
  d <- function(i, j) .vc3_sym_d(.vc3_sym_comp(x$exact, i), j)
  if (m == 2L) {
    sym <- if (is.null(x$exact)) NULL else .vc3_sym_diff(d(2, 1), d(1, 2))
    pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
      e <- .vc3_call_engine(.vc2_jacobian, x, p, ctl)
      J <- e$res$estimate
      list(value = J[2, 1] - J[1, 2], reliable = e$res$reliable[2, 1] && e$res$reliable[1, 2],
           method = e$method, raw = e$res)
    }
    return(.vc3_apply(x, at, ctl, "curl", label, pointwise, "vc_scalar_field", sym, 1L))
  }
  sym <- if (is.null(x$exact)) NULL else
    .vc3_sym_stack(list(.vc3_sym_diff(d(3, 2), d(2, 3)), .vc3_sym_diff(d(1, 3), d(3, 1)),
                        .vc3_sym_diff(d(2, 1), d(1, 2))))
  pointwise <- if (!is.null(sym)) .vc3_sym_pointwise(sym) else function(p) {
    e <- .vc3_call_engine(.vc2_curl, x, p, ctl)
    list(value = unname(e$res$estimate), reliable = all(e$res$reliable), method = e$method, raw = e$res)
  }
  .vc3_apply(x, at, ctl, "curl", label, pointwise, "vc_vector_field", sym, 3L,
             names = paste0("curl", .vc3_sub(x$vars)))
}

# ---- matrix fields -------------------------------------------------------------

#' @export
vc_evaluate.vc_matrix_field <- function(x, at, ...) {
  if (missing(at)) {
    .vc3_stop("Falta 'at': el punto donde evaluar.", "Missing 'at': the point to evaluate at.")
  }
  pts <- .vc3_points(at, x$vars)
  dims <- x$dims
  mats <- lapply(seq_len(nrow(pts$points)), function(i) {
    p <- pts$points[i, ]
    names(p) <- x$vars
    if (!isTRUE(.vc3_in_domain(x, p))) {
      .vc3_stop("El punto %s est\u00e1 fuera del dominio de %s.",
                "The point %s is outside the domain of %s.", .vc3_format_point(p), x$symbol)
    }
    matrix(x$fn(p), dims$d[1], dims$d[2], dimnames = dims$names)
  })
  if (pts$single) return(mats[[1]])
  flat <- do.call(rbind, lapply(mats, as.vector))
  dn <- dims$names
  colnames(flat) <- as.vector(outer(dn[[1]], dn[[2]], paste, sep = "_"))
  cbind(as.data.frame(pts$points), as.data.frame(flat))
}

#' @export
print.vc_matrix_field <- function(x, ...) {
  dims <- x$dims
  cat(.vc3_txt("Campo matricial ", "Matrix field "), x$symbol, ": ", .vc3_space(x$n), " \u2192 ",
      .vc3_txt("matrices ", "matrices "), dims$d[1], "\u00d7", dims$d[2], "\n", sep = "")
  if (!is.null(x$exact)) {
    cells <- vapply(x$exact$exprs, function(e) paste(deparse(e, width.cutoff = 500L), collapse = " "), character(1))
    m <- matrix(cells, dims$d[1], dims$d[2], dimnames = dims$names)
    out <- utils::capture.output(print(noquote(m)))
    cat(paste0("  ", out), sep = "\n")
  } else {
    cat("  ", .vc3_rule_text(x), "\n", sep = "")
  }
  cat("  ", .vc3_txt("dominio: ", "domain: "), .vc3_domain_text(x), "\n", sep = "")
  invisible(x)
}
