skip_if_not_installed("plotly")

nframes <- function(p) length(p$x$frames)
info_at <- function(p, i) unlist(p$x$frames[[i]]$layout)

test_that("steps takes TRUE or a number of steps, speed sets the pace", {
  local_lang("en")
  nw <- vc_newton(\(x) x^2 - 2, at = 3)
  expect_equal(nframes(plot(nw, steps = 3)), 3L)
  expect_gt(nframes(plot(nw, steps = TRUE)), 3L)
  p <- plot(vc_riemann(\(x) x^2, vc_interval(0, 1), n = 4), steps = 10, speed = 2)
  expect_equal(nframes(p), 10L)
  expect_equal(p$x$layout$updatemenus[[1]]$buttons[[1]]$args[[2]]$frame$duration, 400)
  expect_error(plot(nw, steps = 1), class = "vc_error")
  expect_error(plot(nw, steps = 2.5), class = "vc_error")
  expect_error(plot(nw, steps = TRUE, speed = 0), class = "vc_error")
  expect_equal(nframes(plot(vc_measure(vc_revolve(\(x) sqrt(x), c(0, 4))), steps = 6)), 6L)
})

test_that("one-variable animations", {
  local_lang("en")
  ty <- plot(vc_taylor(\(x) cos(x), at = 0, order = 6), steps = TRUE)
  expect_equal(vapply(ty$x$frames, function(f) f$name, ""), as.character(0:6))
  expect_match(info_at(ty, 3), "T2\\(x\\) = 1 - 1/2 \\* x\\^2")
  expect_equal(nframes(plot(vc_taylor(\(x) cos(x), at = 0, order = 6), steps = 4)), 4L)
  lm <- plot(vc_limit(\(x) sin(x) / x, at = 0), steps = 5)
  expect_equal(nframes(lm), 5L)
  expect_match(info_at(lm, 5), "f\\(-")
  tg <- plot(vc_critical_points(\(x) x^3 - 3 * x, vc_interval(-2, 2)), steps = 5)
  expect_equal(vapply(tg$x$frames, function(f) f$name, ""), c("-2", "-1", "0", "1", "2"))
  expect_match(info_at(tg, 2), "f'\\(x\\) = 0")                       # horizontal tangent at x = -1
  expect_match(info_at(tg, 1), "f'\\(x\\) = 9")
  expect_equal(nframes(plot(vc_derivative(\(x) sin(x), at = 1), steps = 7)), 7L)
})

test_that("curve and vector calculus animations", {
  local_lang("en")
  helix <- vc_curve(\(t) c(cos(t), sin(t), t), c(0, 2 * pi))
  ar <- plot(vc_arc_length(helix), steps = TRUE)
  last <- info_at(ar, nframes(ar))
  pol <- as.numeric(sub(".*polygonal = ([0-9.]+).*", "\\1", last))
  expect_equal(pol, 2 * pi * sqrt(2), tolerance = 1e-3)               # 64 segments: close to L
  wk <- plot(vc_line_integral(vc_vector_field(\(x, y) c(-y, x)), vc_curve(\(t) c(cos(t), sin(t)), c(0, 2 * pi))),
             steps = 9)
  w_end <- as.numeric(sub(".*W\\(t\\) = ([0-9.]+).*", "\\1", info_at(wk, 9)))
  expect_equal(w_end, 2 * pi, tolerance = 1e-3)
  fr <- plot(vc_frenet(helix, at = 1), steps = 6)
  expect_equal(nframes(fr), 6L)
  expect_match(info_at(fr, 1), "\u03ba = 0.5")
  expect_equal(nframes(plot(vc_osculating(helix, at = 1), steps = 4)), 4L)
  expect_equal(nframes(plot(vc_streamline(vc_vector_field(\(x, y) c(-y, x)), from = c(1, 0),
                                          t_range = c(0, pi)), steps = 5)), 5L)
  pf <- plot(vc_vector_field(\(x, y, z) c(-y, x, 0.3)), steps = 5)
  expect_equal(nframes(pf), 5L)
  gr <- plotly::plotly_build(plot(vc_gradient(\(x, y) x^2 + y^2)))$x
  expect_true("contour" %in% vapply(gr$data, function(tr) tr$type, ""))   # level curves under the gradient
  dv <- plot(vc_divergence(vc_vector_field(\(x, y) c(x, y)), at = c(0, 0)), steps = 6)
  msg <- info_at(dv, 6)
  ratio <- as.numeric(sub(".*initial area = ([0-9.]+).*", "\\1", msg))
  expo <- as.numeric(sub(".*e\\^\\(div\u00b7t\\) = ([0-9.]+).*", "\\1", msg))
  expect_equal(ratio, expo, tolerance = 0.02)                         # linear field: area grows like e^(div t)
  cu <- plot(vc_curl(vc_vector_field(\(x, y) c(-y, x)), at = c(0, 0)), steps = 5)
  expect_match(info_at(cu, 5), "angle turned = 6.28")                 # one full turn at curl/2 = 1
  expect_equal(nframes(plot(vc_curl(vc_vector_field(\(x, y, z) c(-y, x, 0)), at = c(0, 0, 0)), steps = 4)), 4L)
})

test_that("every animation carries its moving traces in the frames", {
  local_lang("en")
  chk <- function(p) {
    b <- plotly::plotly_build(p)$x
    expect_gt(length(b$frames), 1L)
    tr <- unlist(b$frames[[1]]$traces)
    expect_gt(length(tr), 0L)
    expect_true(all(tr < length(b$data)))                              # the animated traces exist
    expect_equal(length(b$frames[[1]]$data), length(tr))
  }
  chk(plot(vc_vector_field(\(x, y) c(y, -sin(x))), steps = 4))
  chk(plot(vc_vector_field(\(x, y, z) c(-y, x, 0.3)), steps = 3))
  chk(plot(vc_curve(\(t) c(cos(t), sin(t)), c(0, pi)), steps = 3))
  chk(plot(vc_taylor(\(x) exp(x), at = 0, order = 3), steps = TRUE))
  chk(plot(vc_critical_points(\(x) x^3 - 3 * x, vc_interval(-2, 2)), steps = 4))
  chk(plot(vc_riemann(\(x) x^2, vc_interval(0, 1), n = 4), steps = 3))
  chk(plot(vc_newton(\(x) x^2 - 2, at = 3), steps = 3))
})
