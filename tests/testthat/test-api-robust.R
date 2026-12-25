# Odd inputs, both message languages, and the common finish of the plots.

test_that("odd inputs stop with a package error in both languages", {
  for (lang in c("en", "es")) {
    local_lang(lang)
    f <- vc_scalar_field(\(x, y) x^2 + y^2)
    expect_error(vc_gradient(f, at = c(NA, 1)), class = "vc_error")
    expect_error(vc_gradient(f, at = "a"), class = "vc_error")
    expect_error(vc_gradient(f, at = c(1, 2, 3)), class = "vc_error")
    expect_error(vc_interval(2, 1), class = "vc_error")
    expect_error(vc_rectangle(c(1, 0), c(0, 1)), class = "vc_error")
    expect_error(vc_scalar_field(3), class = "vc_error")
    expect_error(vc_taylor(\(x) exp(x), at = 0, order = -1), class = "vc_error")
    expect_error(vc_newton(\(x) x^2 - 2), class = "vc_error")
    expect_error(vc_lagrange(\(x, y) x + y, \(x, y) x^2 + y^2 - 2), class = "vc_error")
    expect_error(vc_riemann(\(x) x, vc_interval(0, 1), n = 0), class = "vc_error")
    expect_error(vc_integral(f, vc_interval(0, 1)), class = "vc_error")
    expect_error(vc_curve(\(t) c(t, t), c(1, 0)), class = "vc_error")
    expect_error(plot(vc_newton(\(x) x^2 - 2, at = 3), steps = NA), class = "vc_error")
  }
})

test_that("no derivative where the function itself is not defined", {
  local_lang("en")
  expect_error(vc_derivative(\(x) log(x), at = -1), "not defined", class = "vc_error")
  expect_error(vc_gradient(\(x, y) sqrt(x - y), at = c(0, 1)), class = "vc_error")
  expect_equal(vc_value(vc_derivative(\(x) log(x), at = 2)), 0.5)
  local_lang("es")
  expect_error(vc_derivative(\(x) log(x), at = -1), "no est\u00e1 definida", class = "vc_error")
})

test_that("results print, summarise and export in Spanish too", {
  local_lang("es")
  rs <- list(vc_gradient(\(x, y) x * y, at = c(1, 2)),
             vc_newton(\(x) cos(x) - x, at = 1),
             vc_integral(\(x, y) x + y, vc_rectangle(c(0, 1), c(0, 1))),
             vc_green(vc_vector_field(\(x, y) c(-y, x)), vc_rectangle(c(0, 1), c(0, 1))))
  for (r in rs) {
    expect_true(length(capture.output(print(r))) > 0L)
    expect_true(length(capture.output(summary(r))) > 0L)
    expect_s3_class(vc_steps(r), "data.frame")
    expect_type(vc_latex(r), "character")
  }
  expect_match(paste(capture.output(print(rs[[2]])), collapse = " "), "m\u00e9todo|valor")
})

skip_if_not_installed("plotly")

fin <- function(p) plotly::plotly_build(p)$x

test_that("plots share a clean finish: title, legend, axes", {
  local_lang("en")
  nw <- fin(plot(vc_newton(\(x) x^2 - 2, at = 3)))
  expect_equal(nw$layout$title$xanchor, "left")
  expect_false(grepl("<br>", nw$layout$title$text, fixed = TRUE))   # subtitle moved out of the title
  expect_true(any(vapply(nw$layout$annotations, function(a) grepl("not a proof", a$text), logical(1))))
  expect_null(nw$layout$legend$orientation)                         # legend at the side, not over the title
  ct <- fin(plot(vc_scalar_field(\(x, y) x * y), type = "contour"))
  expect_equal(ct$layout$xaxis$constrain, "domain")
  sf <- fin(plot(vc_scalar_field(\(x, y) x^2 - y^2)))                # z range 3x the others
  expect_equal(sf$layout$scene$aspectmode, "manual")
  expect_lt(sf$layout$scene$aspectratio$z / sf$layout$scene$aspectratio$x, 2)
  ns <- fin(plot(vc_newton(vc_vector_field(\(x, y) c(x^2 + y^2 - 4, x - y)), at = c(1, 2))))
  shown <- Filter(function(tr) !isFALSE(tr$showlegend), ns$data)
  expect_true(all(vapply(shown, function(tr) !is.null(tr$name) && nzchar(tr$name), logical(1))))
  vol <- fin(plot(vc_measure(vc_revolve(\(x) sqrt(x), c(0, 4)))))
  nm <- vapply(Filter(function(tr) !isFALSE(tr$showlegend), vol$data), function(tr) tr$name %||% "", "")
  expect_false(anyDuplicated(nm[nzchar(nm)]) > 0L)                  # each legend entry once
  expect_match(vol$layout$title$text, "V = 8")
})

test_that("results with their own picture", {
  local_lang("en")
  r2 <- vc_riemann(\(x, y) x - y, vc_rectangle(c(0, 1), c(0, 1)), n = 2)
  expect_no_warning(b <- fin(plot(r2)))
  cols <- unique(unlist(lapply(b$data, function(tr) tr$facecolor)))
  expect_setequal(cols[!is.na(cols)], c("#c44736", "#188367"))      # sign colors, not a palette
  i3 <- vc_integral(\(x, y, z) 1, vc_cuboid(c(0, 1), c(0, 1), c(0, 1)))
  b3 <- fin(plot(i3))
  expect_true("surface" %in% vapply(b3$data, function(tr) tr$type, ""))
  expect_match(b3$layout$title$text, "\u2248 1")
  w <- vc_line_integral(vc_vector_field(\(x, y) c(-y, x)), vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi)))
  bw <- fin(plot(w))
  expect_true(any(vapply(bw$data, function(tr) identical(tr$name, "F on C"), logical(1))))
  g <- vc_gauss(vc_vector_field(\(x, y, z) c(x, y, z)), vc_cuboid(c(0, 1), c(0, 1), c(0, 1)))
  bg <- fin(plot(g))
  expect_match(bg$layout$title$text, "= 3")
  gr <- vc_gradient(\(x, y) x^2 + y^2, at = c(1, 1))
  bgr <- fin(plot(gr))
  xr <- range(bgr$data[[1]]$x); yr <- range(bgr$data[[1]]$y)
  expect_true(xr[2] >= 3 && yr[2] >= 3)                                # the arrow tip (3, 3) is in view
})

test_that("labels of points are readable and layers still work after the finish", {
  local_lang("en")
  p <- plot(vc_scalar_field(\(x, y) x^2 - y^2), type = "contour") |>
    vc_add_point(c(0, 0), label = "saddle") |>
    vc_add_vector(c(1, 1), c(1, -1))
  b <- fin(p)
  a <- Filter(function(z) identical(z$text, "saddle"), b$layout$annotations)
  expect_length(a, 1L)
  expect_match(a[[1]]$bgcolor, "rgba")
  expect_equal(fin(plotly::layout(p, title = "mine"))$layout$title, "mine")
})

test_that("one-variable teaching plots are single, labelled panels", {
  local_lang("en")
  nw <- vc_newton(\(x) x^2 - 2, at = 3)
  b <- fin(plot(nw))
  expect_null(b$layout$xaxis2)                                        # one panel, no residual subplot
  tan <- Filter(function(tr) identical(tr$name, "tangent down to the axis"), b$data)[[1]]
  expect_equal(tan$x[2], nw$raw[[1]]$iterations$x[2])                 # tangent from x0 lands on x1
  expect_equal(tan$y[2], 0)
  expect_match(b$layout$title$text, "1.414214")
  expect_true(length(fin(plot(nw, steps = TRUE))$frames) >= 5L)
  lb <- fin(plot(vc_limit(\(x) sin(x) / x, at = 0)))
  hole <- Filter(function(tr) identical(tr$name, "limit value (not f(a))"), lb$data)[[1]]
  expect_equal(c(hole$x, hole$y), c(0, 1), tolerance = 1e-6)
  sd <- fin(plot(vc_limit(\(x) abs(x) / x, at = 0)))
  expect_match(sd$layout$title$text, "differ")
  cb <- fin(plot(vc_concavity(\(x) x^3 - 3 * x, vc_interval(-2, 2))))
  nm <- vapply(Filter(function(tr) !isFALSE(tr$showlegend), cb$data), function(tr) tr$name, "")
  expect_setequal(nm, c("concave down", "concave up", "inflection point"))
  kb <- fin(plot(vc_critical_points(\(x) x^3 - 3 * x, vc_interval(-2, 2))))
  labs <- vapply(kb$layout$annotations, function(a) a$text, "")
  expect_true(all(c("maximum (-1)", "minimum (1)") %in% labs))
  local_lang("es")
  expect_match(fin(plot(nw))$layout$title$text, "pasos")
})

test_that("Riemann sums animate as n grows, streamlines show their field", {
  local_lang("en")
  r <- vc_riemann(\(x) x^2, vc_interval(0, 1), n = 8)
  b <- plot(r, steps = TRUE)
  expect_equal(vapply(b$x$frames, function(f) f$name, ""), as.character(c(1, 2, 4, 8, 16, 32, 64)))
  txt <- b$x$frames[[4]]$data[[4]]$text
  expect_match(txt, "n = 8")
  expect_match(txt, "S = 0.332031")                                    # the midpoint sum for n = 8
  expect_length(plot(r)$x$frames, 0L)                                  # static without steps
  expect_length(plot(vc_riemann(\(x) x^2, vc_interval(0, 1), n = c(2, 4, 8)))$x$frames, 3L)
  b2 <- plot(vc_riemann(\(x, y) x^2 + y^2, vc_rectangle(c(0, 1), c(0, 1)), n = 4), steps = TRUE)
  expect_equal(vapply(b2$x$frames, function(f) f$name, ""), as.character(c(1, 2, 4, 8, 16)))
  m <- b2$x$frames[[3]]$data[[1]]
  expect_equal(length(m$i), 12L * 16L)                                 # 4 x 4 prisms, 12 triangles each
  G <- vc_vector_field(\(x, y, z) c(-y, x, 0.2))
  s3 <- fin(plot(vc_streamline(G, from = c(1, 0, 0), t_range = c(0, 2 * pi))))
  expect_true("cone" %in% vapply(s3$data, function(tr) tr$type, ""))
  s2 <- fin(plot(vc_streamline(vc_vector_field(\(x, y) c(-y, x)), from = c(1, 0), t_range = c(0, pi))))
  expect_true(any(vapply(s2$data, function(tr) identical(tr$name, "field F"), logical(1))))
})
