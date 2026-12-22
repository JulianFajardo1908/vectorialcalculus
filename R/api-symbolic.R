# Exact derivatives of simple expressions with base R's D().
#
# When a field is written as one expression in its coordinates, for example
# \(x, y) x^2 * y or \(t) c(cos(t), sin(t), t), its derivatives can be computed
# exactly and shown as formulas, which is what a student writes on paper.
# Anything D() cannot handle (if/else, user functions, vector input) falls back
# to the finite-difference engine of version 2.0.

.vc3_symbolic <- function(f, sig) {
  if (!is.function(f) || is.primitive(f) || sig$input != "coordinates") return(NULL)
  b <- body(f)
  if (is.call(b) && identical(b[[1]], as.name("{"))) {
    if (length(b) != 2L) return(NULL)
    b <- b[[2]]
  }
  comps <- if (is.call(b) && identical(b[[1]], as.name("c"))) as.list(b)[-1] else list(b)
  if (!length(comps) || !is.null(names(comps)) && any(nzchar(names(comps)))) return(NULL)
  ok <- vapply(comps, function(e) is.call(e) || is.name(e) || (is.numeric(e) && length(e) == 1L),
               logical(1))
  if (!all(ok)) return(NULL)
  fm <- .vc3_formals(f)
  vars <- if (length(fm$required)) fm$required else fm$names
  if (length(vars) != sig$n) return(NULL)
  list(exprs = comps, vars = vars, env = environment(f))
}

# Keep the expressions only if they match the number of components.
.vc3_sym_check <- function(sym, m) {
  if (is.null(sym) || is.na(m) || length(sym$exprs) != m) NULL else sym
}

# Derivative of every component with respect to variable number i.
.vc3_sym_d <- function(sym, i) {
  if (is.null(sym)) return(NULL)
  out <- tryCatch(lapply(sym$exprs, function(e) {
    d <- stats::D(e, sym$vars[i])
    .vc3_sym_clean(d)
  }), error = function(e) NULL)
  if (is.null(out)) return(NULL)
  list(exprs = out, vars = sym$vars, env = sym$env)
}

# Small algebraic cleanup so printed formulas look like hand-written ones.
.vc3_sym_clean <- function(e) {
  if (!is.call(e)) return(e)
  e[-1] <- lapply(as.list(e)[-1], .vc3_sym_clean)
  op <- as.character(e[[1]])
  num <- function(z) is.numeric(z) && length(z) == 1L && !is.na(z)
  if (op == "(" && length(e) == 2L && (is.name(e[[2]]) || num(e[[2]]))) return(e[[2]])
  if (length(e) == 3L) {
    a <- e[[2]]; b <- e[[3]]
    if (op == "*") {
      if ((num(a) && a == 0) || (num(b) && b == 0)) return(0)
      if (num(a) && a == 1) return(b)
      if (num(b) && b == 1) return(a)
      if (num(a) && num(b)) return(a * b)
    }
    if (op == "+") {
      if (num(a) && a == 0) return(b)
      if (num(b) && b == 0) return(a)
      if (num(a) && num(b)) return(a + b)
      if (num(b) && b < 0) return(call("-", a, -b))
      if (is.call(b) && identical(b[[1]], as.name("*")) && num(b[[2]]) && b[[2]] < 0) {
        b[[2]] <- -b[[2]]
        return(call("-", a, if (b[[2]] == 1) b[[3]] else b))
      }
      if (is.call(b) && identical(b[[1]], as.name("/")) && num(b[[2]]) && b[[2]] < 0) {
        b[[2]] <- -b[[2]]
        return(call("-", a, b))
      }
      if (is.call(b) && identical(b[[1]], as.name("*")) && is.call(b[[2]]) &&
          identical(b[[2]][[1]], as.name("/")) && num(b[[2]][[2]]) && b[[2]][[2]] < 0) {
        b[[2]][[2]] <- -b[[2]][[2]]
        return(call("-", a, b))
      }
    }
    if (op == "-") {
      if (num(b) && b == 0) return(a)
      if (num(a) && num(b)) return(a - b)
      if (num(a) && a == 0) return(call("-", b))
    }
    if (op == "/" && num(a) && a == 0) return(0)
    if (op == "^" && num(b) && b == 1) return(a)
    if (op == "^" && num(a) && num(b)) return(a^b)
  }
  if (op == "-" && length(e) == 2L && num(e[[2]])) return(-e[[2]])
  e
}

# Combine components of several symbolic objects into one (e.g. a gradient).
.vc3_sym_stack <- function(parts) {
  if (any(vapply(parts, is.null, logical(1)))) return(NULL)
  list(exprs = unlist(lapply(parts, `[[`, "exprs"), recursive = FALSE),
       vars = parts[[1]]$vars, env = parts[[1]]$env)
}

.vc3_sym_sum <- function(parts) {
  if (any(vapply(parts, is.null, logical(1)))) return(NULL)
  terms <- unlist(lapply(parts, `[[`, "exprs"), recursive = FALSE)
  e <- Reduce(function(a, b) call("+", a, b), terms)
  list(exprs = list(.vc3_sym_clean(e)), vars = parts[[1]]$vars, env = parts[[1]]$env)
}

.vc3_sym_diff <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NULL)
  list(exprs = list(.vc3_sym_clean(call("-", a$exprs[[1]], b$exprs[[1]]))),
       vars = a$vars, env = a$env)
}

.vc3_sym_fn <- function(sym) {
  exprs <- sym$exprs; vars <- sym$vars; env <- sym$env
  function(p) {
    e <- list2env(stats::setNames(as.list(unname(p)), vars), parent = env)
    vapply(exprs, function(x) {
      v <- eval(x, e)
      if (!is.numeric(v) || length(v) != 1L) NA_real_ else as.double(v)
    }, numeric(1))
  }
}

.vc3_sym_text <- function(sym) {
  txt <- vapply(sym$exprs, function(e) paste(deparse(e, width.cutoff = 500L), collapse = " "),
                character(1))
  if (length(txt) == 1L) txt else paste0("(", paste(txt, collapse = ", "), ")")
}
