# Internal helpers for the 3.0 object API (constructors, regions, vectors).
# The 2.0 numerical engine lives in the .vc2_* functions and is not modified.

.vc3_lang <- function() {
  lang <- getOption("vectorialcalculus.lang", NULL)
  if (is.null(lang)) {
    env <- paste(Sys.getenv(c("LANGUAGE", "LANG")), collapse = " ")
    lang <- if (grepl("(^|[ :])es", env)) "es" else "en"
  }
  if (identical(lang, "es")) "es" else "en"
}

# Pick the Spanish or English text, then fill sprintf() slots.
.vc3_txt <- function(es, en, ...) {
  msg <- if (.vc3_lang() == "es") es else en
  if (...length()) sprintf(msg, ...) else msg
}

.vc3_stop <- function(es, en, ...) {
  stop(structure(class = c("vc_error", "error", "condition"),
                 list(message = .vc3_txt(es, en, ...), call = NULL)))
}

.vc3_warn <- function(es, en, ...) {
  warning(.vc3_txt(es, en, ...), call. = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

.vc3_is_number <- function(x) {
  is.numeric(x) && !is.complex(x) && length(x) == 1L && !is.na(x)
}

.vc3_range <- function(x, name, finite = TRUE) {
  ok <- is.numeric(x) && !is.complex(x) && length(x) == 2L && !anyNA(x) &&
    (!finite || all(is.finite(x))) && x[1] < x[2]
  if (!ok) {
    if (finite) {
      .vc3_stop("'%s' debe ser un vector c(a, b) de dos n\u00fameros finitos con a < b.",
                "'%s' must be a vector c(a, b) of two finite numbers with a < b.", name)
    }
    .vc3_stop("'%s' debe ser un vector c(a, b) de dos n\u00fameros con a < b (se admiten -Inf e Inf).",
              "'%s' must be a vector c(a, b) of two numbers with a < b (-Inf and Inf allowed).", name)
  }
  as.double(x)
}

.vc3_superscript <- function(n) {
  digits <- c("\u2070", "\u00b9", "\u00b2", "\u00b3", "\u2074",
              "\u2075", "\u2076", "\u2077", "\u2078", "\u2079")
  if (is.na(n)) return("\u1d50")
  paste(digits[as.integer(strsplit(as.character(n), "")[[1]]) + 1L], collapse = "")
}

.vc3_space <- function(n) {
  if (identical(as.integer(n), 1L)) "\u211d" else paste0("\u211d", .vc3_superscript(n))
}

# Names of the formal arguments of a function, required ones first.
.vc3_formals <- function(f) {
  fm <- formals(args(f))
  if (is.null(fm)) return(list(names = character(), required = character(), dots = FALSE))
  nm <- names(fm)
  dots <- "..." %in% nm
  nm <- setdiff(nm, "...")
  missing_default <- vapply(fm[nm], function(a) identical(a, quote(expr = )), logical(1))
  list(names = nm, required = nm[missing_default], dots = dots)
}

# Decide how a user function receives a point: as separate coordinates
# \(x, y) or as one vector \(p). Returns input type, dimension and names.
.vc3_signature <- function(f, input = c("auto", "coordinates", "vector"), vars = NULL,
                           what = "f") {
  if (!is.function(f)) {
    .vc3_stop("'%s' debe ser una funci\u00f3n de R, por ejemplo \\(x, y) x * y.",
              "'%s' must be an R function, for example \\(x, y) x * y.", what)
  }
  input <- match.arg(input)
  if (!is.null(vars)) {
    if (!is.character(vars) || !length(vars) || anyNA(vars) || any(!nzchar(vars)) ||
        anyDuplicated(vars)) {
      .vc3_stop("'vars' debe ser un vector de nombres distintos, por ejemplo c(\"x\", \"y\").",
                "'vars' must be a vector of distinct names, for example c(\"x\", \"y\").")
    }
  }
  fm <- .vc3_formals(f)
  arity <- length(if (length(fm$required)) fm$required else fm$names)
  if (input == "auto") {
    if (arity >= 2L) {
      input <- "coordinates"
    } else if (arity == 1L) {
      input <- if (length(vars) > 1L) "vector" else "coordinates"
    } else if (length(vars)) {
      input <- "coordinates"
    } else {
      .vc3_stop(paste("No se puede saber cu\u00e1ntas variables recibe '%s'.",
                      "Indique vars = c(\"x\", \"y\") o escriba la funci\u00f3n como \\(x, y) ..."),
                paste("Cannot tell how many variables '%s' takes.",
                      "Give vars = c(\"x\", \"y\") or write the function as \\(x, y) ..."), what)
    }
  }
  if (input == "vector") {
    if (is.null(vars)) {
      .vc3_stop(paste("Con input = \"vector\" hay que dar los nombres de las variables,",
                      "por ejemplo vars = c(\"x\", \"y\")."),
                paste("With input = \"vector\" the variable names are required,",
                      "for example vars = c(\"x\", \"y\")."))
    }
    n <- length(vars)
  } else {
    n <- if (length(vars)) length(vars) else arity
    if (arity >= 1L && length(vars) && length(vars) != arity && !fm$dots) {
      .vc3_stop("'%s' recibe %d argumentos pero 'vars' tiene %d nombres.",
                "'%s' takes %d arguments but 'vars' has %d names.",
                what, arity, length(vars))
    }
    if (is.null(vars)) vars <- if (length(fm$required)) fm$required else fm$names[seq_len(n)]
  }
  list(input = input, n = as.integer(n), vars = vars)
}

# Wrap the user's function so the engine can call it with one numeric vector.
.vc3_vectorize_input <- function(f, sig) {
  force(f)
  vars <- sig$vars
  if (sig$input == "vector") {
    function(p) {
      names(p) <- vars
      f(p)
    }
  } else {
    function(p) do.call(f, unname(as.list(p)))
  }
}

.vc3_body_text <- function(f) {
  if (!is.function(f) || is.primitive(f)) {
    return(NULL)
  }
  b <- body(f)
  if (is.call(b) && identical(b[[1]], as.name("{"))) {
    if (length(b) != 2L) return(NULL)
    b <- b[[2]]
  }
  txt <- paste(deparse(b, width.cutoff = 60L), collapse = " ")
  if (nchar(txt) > 70L) paste0(substr(txt, 1L, 67L), "...") else txt
}

# Coerce 'at' to a k x n matrix of points with column names 'vars'.
.vc3_points <- function(at, vars, what = "at") {
  n <- length(vars)
  single <- FALSE
  if (is.data.frame(at)) {
    if (all(vars %in% names(at))) {
      at <- at[vars]
    } else if (ncol(at) == n) {
      names(at) <- vars
    } else {
      .vc3_stop("'%s' debe tener las columnas %s.", "'%s' must have the columns %s.",
                what, paste(vars, collapse = ", "))
    }
    m <- as.matrix(at)
  } else if (is.matrix(at)) {
    if (!is.null(colnames(at)) && all(vars %in% colnames(at))) {
      at <- at[, vars, drop = FALSE]
    } else if (ncol(at) != n) {
      .vc3_stop("'%s' debe tener %d columnas (%s).", "'%s' must have %d columns (%s).",
                what, n, paste(vars, collapse = ", "))
    }
    m <- at
  } else if (is.numeric(at) && is.null(dim(at))) {
    if (n == 1L) {
      m <- matrix(at, ncol = 1L)
      single <- length(at) == 1L
    } else {
      if (length(at) != n) {
        .vc3_stop("'%s' debe ser un punto con %d coordenadas (%s).",
                  "'%s' must be a point with %d coordinates (%s).",
                  what, n, paste(vars, collapse = ", "))
      }
      if (!is.null(names(at)) && all(nzchar(names(at)))) {
        if (!setequal(names(at), vars)) {
          .vc3_stop("Los nombres de '%s' (%s) no coinciden con las variables (%s).",
                    "The names in '%s' (%s) do not match the variables (%s).",
                    what, paste(names(at), collapse = ", "), paste(vars, collapse = ", "))
        }
        at <- at[vars]
      }
      m <- matrix(at, nrow = 1L)
      single <- TRUE
    }
  } else {
    .vc3_stop("'%s' debe ser un punto, una matriz o un data frame de puntos.",
              "'%s' must be a point, a matrix or a data frame of points.", what)
  }
  if (!is.numeric(m) || is.complex(m) || anyNA(m) || any(!is.finite(m)) || !nrow(m)) {
    .vc3_stop("'%s' debe contener solo n\u00fameros reales finitos.",
              "'%s' must contain finite real numbers only.", what)
  }
  storage.mode(m) <- "double"
  colnames(m) <- vars
  rownames(m) <- NULL
  list(points = m, single = single)
}

.vc3_format_point <- function(p) {
  nm <- names(p)
  vals <- format(signif(p, 6), trim = TRUE)
  if (is.null(nm)) return(paste0("(", paste(vals, collapse = ", "), ")"))
  paste0("(", paste(nm, "=", vals, collapse = ", "), ")")
}

# Turn a number or a function into a function, for region bounds.
.vc3_bound <- function(b, name, args = 1L) {
  if (is.function(b)) return(b)
  if (.vc3_is_number(b) && is.finite(b)) {
    value <- as.double(b)
    return(if (args == 1L) function(x) value else function(x, y) value)
  }
  .vc3_stop("'%s' debe ser un n\u00famero finito o una funci\u00f3n.",
            "'%s' must be a finite number or a function.", name)
}

.vc3_bound_text <- function(b) {
  if (is.function(b)) .vc3_body_text(b) %||% "<funci\u00f3n>" else format(b)
}

.vc3_tol <- function(x) 1e-10 * max(1, abs(x))
