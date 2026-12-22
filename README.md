# vectorialcalculus

Calculus for university courses in R: differential and integral calculus of
one variable, multivariable calculus and vector calculus, written the way the
procedures are taught.

The package is built around a few objects that chain with the native pipe
`|>`. Each link of a chain is one step of the procedure, so a teacher can
write the chain on the board and a student can run it and look at every
step.

| Object | Constructor |
|---|---|
| scalar field \(f: \mathbb{R}^n \to \mathbb{R}\) (one variable is n = 1) | `vc_scalar_field()` |
| vector field \(F: \mathbb{R}^n \to \mathbb{R}^m\) | `vc_vector_field()` |
| parametric curve \(r(t)\) | `vc_curve()` |
| parametric surface \(s(u, v)\) | `vc_surface()`, `vc_graph_surface()`, `vc_revolve()` |
| regions and solids | `vc_interval()`, `vc_rectangle()`, `vc_region_x()`, `vc_region_y()`, `vc_region_polar()`, `vc_cuboid()`, `vc_solid()`, `vc_solid_cylindrical()`, `vc_solid_spherical()` |

Every exported name starts with `vc_`. Operations return either a new
object (so the chain goes on) or a `vc_result` with the value, the method,
the numerical checks and the steps.

## Installation

```r
# install.packages("remotes")
remotes::install_github("JulianFajardo1908/vectorialcalculus")
```

`plotly` is needed for the plots and `ggplot2` for `autoplot()`; nothing else
is required.

## A few chains

```r
library(vectorialcalculus)

# Differential calculus
f <- vc_scalar_field(\(x) x^3 - 3 * x)
f |> vc_derivative()                       # f'(x) = 3 * x^2 - 3, exact
f |> vc_critical_points(vc_interval(-2, 2))
vc_taylor(\(x) exp(x), at = 0, order = 4)  # 1 + x + 1/2 * x^2 + 1/6 * x^3 + 1/24 * x^4
vc_newton(\(x) x^2 - 2, at = 1)            # iteration table and steps

# Integral calculus
vc_riemann(\(x) x^2, vc_interval(0, 1), n = c(4, 8, 16, 32))
sin |> vc_integral(vc_interval(0, pi))
vc_revolve(\(x) sqrt(x), c(0, 4)) |> vc_measure()   # volume of revolution: 8 pi

# Multivariable calculus
g <- vc_scalar_field(\(x, y) x^2 * y)
g |> vc_gradient(at = c(1, 2))
g |> vc_hessian()
g |> vc_integral(vc_region_x(c(0, 1), 0, \(x) x))
vc_lagrange(\(x, y) x * y, \(x, y) x + y - 2, at = c(1, 1))

# Vector calculus
helix <- vc_curve(\(t) c(cos(t), sin(t), t), t_range = c(0, 2 * pi))
helix |> vc_derivative() |> vc_norm() |> vc_integral()  # arc length, step by step
helix |> vc_curvature(at = 0)
F <- vc_vector_field(\(x, y) c(-y, x))
F |> vc_line_integral(along = vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi)))
F |> vc_green(vc_region_polar(c(0, 2 * pi), 0, 1))     # both sides of Green's theorem
vc_vector_field(\(x, y) c(2 * x * y, x^2)) |> vc_potential()
```

Every result can be inspected:

```r
r <- vc_gradient(g, at = c(1, 2))
vc_value(r)        # the number, vector or matrix
vc_steps(r)        # the procedure, one row per step
summary(r)         # method, error estimate and numerical checks
as.data.frame(r)   # tables (Riemann sums, iterations, critical points)
vc_latex(r)        # LaTeX for notes and exams
vc_as_json(r)      # for apps (Shiny, webR)
```

## Plots

`plot()` works on every object, region and result and returns a **plotly**
object, which can still be edited with `plotly::layout()` or saved with
`htmlwidgets::saveWidget()`. Results are drawn as their operation
(Newton's iterations, Riemann rectangles, regions of integration, theorems),
and `steps = TRUE` animates the operations that have a sequence. Layers chain
with the pipe:

```r
plot(g, type = "contour") |>
  vc_add_point(c(1, 2), label = "a") |>
  vc_add_vector(c(1, 2), c(4, 1), name = "gradient")

plot(vc_newton(\(x) x^2 - 2, at = 3), steps = TRUE)
plot(vc_solid_spherical(rho_outer = 1, phi = c(0, pi / 2)))
```

`autoplot()` gives static ggplot2 figures of plane objects for printed
material.

## Exact and numerical

A field written as one expression, such as `\(x, y) x^2 * y`, is
differentiated exactly with `stats::D()`, so its derivatives print as
formulas. Anything else uses the numerical engines of version 2.0, whose
diagnostics travel with every result. Numerical evidence never proves
smoothness, extrema or convergence: second derivative tests need the C2
hypothesis (`assume_c2`), which is taken for single expressions and must be
stated otherwise, and results say when a check did not pass.

## Language

Messages and steps are in English. For Spanish:

```r
options(vectorialcalculus.lang = "es")
```

## Learning more

* `vignette("differential-calculus")`, `vignette("integral-calculus")` and
  `vignette("vector-calculus")` follow the courses.
* `NEWS.md` lists what is new in 3.0. The names of version 1.0.5 still work
  for one more version and warn with their replacement (`?vc_deprecated`).
* `development/STATUS.md` records validation and pending reviews.

## Authors

Julio Lizarazo Osorio and Julian Mauricio Fajardo. MIT license.
