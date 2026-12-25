test_that("a solid can be described in any of the six orders", {
  local_lang("en")
  T1 <- vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, \(x) 1 - x), z = c(0, \(x, y) 1 - x - y))
  T2 <- vc_solid_limits("dx dz dy", y = c(0, 1), z = c(0, \(y) 1 - y), x = c(0, \(y, z) 1 - y - z))
  T3 <- vc_solid_limits("yxz", z = c(0, 1), x = list(0, \(z) 1 - z), y = list(0, \(x, z) 1 - x - z))
  T4 <- vc_solid_limits("zxy", y = c(0, 1), x = c(0, \(y) 1 - y), z = c(0, \(x, y) 1 - x - y))
  T5 <- vc_solid_limits("xyz", z = c(0, 1), y = c(0, \(z) 1 - z), x = c(0, \(y, z) 1 - y - z))
  T6 <- vc_solid_limits("y z x", x = c(0, 1), z = c(0, \(x) 1 - x), y = c(0, \(x, z) 1 - x - z))
  for (T in list(T1, T2, T3, T4, T5, T6)) {
    expect_s3_class(T, "vc_solid_limits")
    expect_equal(vc_measure(T), 1 / 6, tolerance = 1e-8)
    expect_equal(vc_integral(\(x, y, z) x, T)$value, 1 / 24, tolerance = 1e-8)
    expect_equal(vc_integral(\(x, y, z) z^2, T)$value, 1 / 60, tolerance = 1e-4)
    expect_equal(vc_contains(T, rbind(c(0.2, 0.2, 0.2), c(0.5, 0.5, 0.5), c(0.1, 0.7, 0.1))),
                 c(TRUE, FALSE, TRUE))
  }
  expect_match(format(T2), "0 \u2264 x \u2264 1 - y - z", fixed = TRUE)
  expect_match(format(T2), "dx dz dy", fixed = TRUE)
  st <- vc_integral(\(x, y, z) 1, T2)$steps
  expect_true(any(grepl("Order of integration", st)))
})

test_that("positional limits are read from the outermost variable inwards", {
  A <- vc_solid_limits("dz dx dy", y = c(0, 2), x = c(0, function(a) a), z = c(0, function(a, b) a + b))
  # z <= y + x over 0 <= x <= y <= 2
  expect_equal(vc_measure(A), 4, tolerance = 1e-8)
})

test_that("bad descriptions give clear errors", {
  local_lang("en")
  expect_error(vc_solid_limits("dz dy", x = c(0, 1), y = c(0, 1), z = c(0, 1)), "once each")
  expect_error(vc_solid_limits("dz dy dx", x = c(0, \(y) y), y = c(0, 1), z = c(0, 1)), "finite numeric")
  expect_error(vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, \(z) z), z = c(0, 1)), "integrated earlier")
  expect_error(vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, 1)), "Missing")
  expect_error(vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, 1), z = c(1, 0)), "exceeds")
})

test_that("the same solid in two orders gives the same picture", {
  skip_if_not_installed("plotly")
  T1 <- vc_solid_limits("dz dy dx", x = c(0, 1), y = c(0, \(x) 1 - x), z = c(0, \(x, y) 1 - x - y))
  T2 <- vc_solid_limits("dx dz dy", y = c(0, 1), z = c(0, \(y) 1 - y), x = c(0, \(y, z) 1 - y - z))
  rng <- function(T) {
    d <- plotly::plotly_build(plot(T))$x$data
    sapply(c("x", "y", "z"), function(a) range(unlist(lapply(d, `[[`, a)), na.rm = TRUE))
  }
  expect_equal(rng(T1), rng(T2), tolerance = 1e-8)
  b <- plotly::plotly_build(plot(vc_integral(\(x, y, z) 1, T2)))$x
  expect_gt(length(b$data), 1L)
})

test_that("solids and triple integrals animate by slices in the chosen order", {
  skip_if_not_installed("plotly")
  local_lang("en")
  T2 <- vc_solid_limits("dx dz dy", y = c(0, 1), z = c(0, \(y) 1 - y), x = c(0, \(y, z) 1 - y - z))
  b <- plot(T2, steps = 6)$x
  expect_length(b$frames, 6L)
  last <- b$frames[[6]]$layout[[1]]
  expect_match(last, "y = 1", fixed = TRUE)
  expect_match(last, "volume so far = 0.1667", fixed = TRUE)
  tr <- unlist(b$frames[[1]]$traces)
  expect_true(all(tr < length(b$data)))
  i <- plot(vc_integral(\(x, y, z) x, T2), steps = 5)$x
  expect_length(i$frames, 5L)
  expect_match(i$frames[[5]]$layout[[1]], "so far = 0.0416", fixed = TRUE)
  s <- plot(vc_solid(vc_region_y(c(0, 1), 0, \(y) y), 0, 1), steps = 4)$x
  expect_match(s$frames[[4]]$layout[[1]], "volume so far = 0.5", fixed = TRUE)
  expect_error(plot(vc_rectangle(c(0, 1), c(0, 1)), steps = 3), "for solids")
  expect_error(plot(vc_solid_spherical(rho_outer = 1), steps = 3), "Cartesian solid")
})
