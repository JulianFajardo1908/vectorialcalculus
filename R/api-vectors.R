#' Operations with vectors
#'
#' Points and vectors are ordinary numeric vectors, optionally named, such as
#' `c(x = 1, y = 2)`. These functions add the operations that base R lacks.
#'
#' * `vc_dot(u, v)`: dot product.
#' * `vc_cross(u, v)`: cross product in \eqn{\mathbb{R}^3}; in
#'   \eqn{\mathbb{R}^2} it returns the scalar \eqn{u_1 v_2 - u_2 v_1}.
#' * `vc_norm(u)`: Euclidean norm, computed without overflow.
#' * `vc_unit(u)`: unit vector in the direction of `u`.
#' * `vc_angle(u, v)`: angle between two nonzero vectors, in radians unless
#'   `degrees = TRUE`.
#'
#' @param u,v Numeric vectors of the same length.
#' @param degrees Logical; return the angle in degrees.
#' @param ... Unused.
#' @return A number or a numeric vector.
#' @examples
#' u <- c(x = 1, y = 2, z = 2)
#' v <- c(1, 0, 0)
#' vc_dot(u, v)
#' vc_cross(u, v)
#' vc_norm(u)
#' vc_unit(u)
#' vc_angle(u, v, degrees = TRUE)
#' @name vc_vectors
NULL

.vc3_vec <- function(u, name) {
  if (!is.numeric(u) || is.complex(u) || !length(u) || !is.null(dim(u)) || any(!is.finite(u))) {
    .vc3_stop("'%s' debe ser un vector num\u00e9rico de valores finitos.",
              "'%s' must be a numeric vector of finite values.", name)
  }
  u
}

.vc3_same_length <- function(u, v) {
  if (length(u) != length(v)) {
    .vc3_stop("'u' y 'v' deben tener la misma longitud (tienen %d y %d).",
              "'u' and 'v' must have the same length (they have %d and %d).",
              length(u), length(v))
  }
}

#' @rdname vc_vectors
#' @export
vc_dot <- function(u, v) {
  u <- .vc3_vec(u, "u"); v <- .vc3_vec(v, "v")
  .vc3_same_length(u, v)
  sum(as.double(u) * as.double(v))
}

#' @rdname vc_vectors
#' @export
vc_cross <- function(u, v) {
  u <- .vc3_vec(u, "u"); v <- .vc3_vec(v, "v")
  .vc3_same_length(u, v)
  u <- as.double(u); v <- as.double(v)
  if (length(u) == 2L) return(u[1] * v[2] - u[2] * v[1])
  if (length(u) != 3L) {
    .vc3_stop("El producto cruz se define para vectores de 2 o 3 componentes.",
              "The cross product is defined for vectors with 2 or 3 components.")
  }
  c(x = u[2] * v[3] - u[3] * v[2], y = u[3] * v[1] - u[1] * v[3], z = u[1] * v[2] - u[2] * v[1])
}

#' @rdname vc_vectors
#' @export
vc_norm <- function(u, ...) UseMethod("vc_norm")

#' @export
vc_norm.default <- function(u, ...) {
  u <- .vc3_vec(u, "u")
  .vc_norm(as.double(u))
}

#' @rdname vc_vectors
#' @export
vc_unit <- function(u) {
  u <- .vc3_vec(u, "u")
  len <- .vc_norm(as.double(u))
  if (len == 0) {
    .vc3_stop("El vector cero no tiene direcci\u00f3n: no existe un vector unitario.",
              "The zero vector has no direction: there is no unit vector.")
  }
  u / len
}

#' @rdname vc_vectors
#' @export
vc_angle <- function(u, v, degrees = FALSE) {
  u <- .vc3_vec(u, "u"); v <- .vc3_vec(v, "v")
  .vc3_same_length(u, v)
  if (.vc_norm(as.double(u)) == 0 || .vc_norm(as.double(v)) == 0) {
    .vc3_stop("El \u00e1ngulo no est\u00e1 definido si uno de los vectores es cero.",
              "The angle is undefined when one of the vectors is zero.")
  }
  a <- as.double(vc_unit(u)); b <- as.double(vc_unit(v))
  angle <- 2 * atan2(.vc_norm(a - b), .vc_norm(a + b))
  if (isTRUE(degrees)) angle * 180 / pi else angle
}
