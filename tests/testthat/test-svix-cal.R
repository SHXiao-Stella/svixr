test_that("SVIX_cal works on a simulated multi-id multi-maturity panel", {
  sim_data <- make_simulated_svix_inputs()

  result <- SVIX_cal(
    option_data = sim_data$option_data,
    zerodata = sim_data$zerodata,
    filter = sim_data$filter,
    grid = sim_data$grid,
    version = "ALL"
  )

  expect_s3_class(result, "data.frame")
  expect_named(
    result,
    c(
      "id", "date", "days",
      "svix", "svix_put", "svix_call", "dsvix",
      "lvix", "lvix_put", "lvix_call", "dlvix",
      "vix", "vix_put", "vix_call", "dvix"
    )
  )
  expect_equal(nrow(result), 8L)
  expect_equal(sort(unique(result$days)), c(30L, 91L))
  expect_true(all(is.finite(as.matrix(result[setdiff(names(result), c("id", "date", "days"))]))))
})

test_that("single-measure outputs match the ALL output on simulated data", {
  sim_data <- make_simulated_svix_inputs()
  sort_result <- function(x) x[order(x$id, x$date, x$days), , drop = FALSE]

  all_result <- SVIX_cal(
    sim_data$option_data, sim_data$zerodata, sim_data$filter, sim_data$grid, "ALL"
  )
  svix_result <- SVIX_cal(
    sim_data$option_data, sim_data$zerodata, sim_data$filter, sim_data$grid, "SVIX"
  )
  lvix_result <- SVIX_cal(
    sim_data$option_data, sim_data$zerodata, sim_data$filter, sim_data$grid, "LVIX"
  )
  vix_result <- SVIX_cal(
    sim_data$option_data, sim_data$zerodata, sim_data$filter, sim_data$grid, "VIX"
  )

  all_result <- sort_result(all_result)
  svix_result <- sort_result(svix_result)
  lvix_result <- sort_result(lvix_result)
  vix_result <- sort_result(vix_result)

  expect_equal(svix_result$svix, all_result$svix)
  expect_equal(svix_result$svix_put, all_result$svix_put)
  expect_equal(svix_result$svix_call, all_result$svix_call)
  expect_equal(svix_result$dsvix, all_result$dsvix)

  expect_equal(lvix_result$lvix, all_result$lvix)
  expect_equal(lvix_result$lvix_put, all_result$lvix_put)
  expect_equal(lvix_result$lvix_call, all_result$lvix_call)
  expect_equal(lvix_result$dlvix, all_result$dlvix)

  expect_equal(vix_result$vix, all_result$vix)
  expect_equal(vix_result$vix_put, all_result$vix_put)
  expect_equal(vix_result$vix_call, all_result$vix_call)
  expect_equal(vix_result$dvix, all_result$dvix)
})

test_that("duplicate mnes handling is stable on simulated data", {
  sim_data <- make_simulated_svix_inputs(seed = 321, duplicate_mnes = FALSE)
  group_mask <- with(
    sim_data$option_data,
    id == 108105L & date == as.Date("2024-01-31") & days == 30L
  )

  option_data <- sim_data$option_data[group_mask, , drop = FALSE]
  option_data_dup <- rbind(option_data, option_data[3, , drop = FALSE])
  zerodata <- sim_data$zerodata[
    sim_data$zerodata$date == as.Date("2024-01-31"),
    ,
    drop = FALSE
  ]

  result_unique <- SVIX_cal(
    option_data, zerodata, sim_data$filter, sim_data$grid, "SVIX"
  )
  result_default <- SVIX_cal(
    option_data_dup, zerodata, sim_data$filter, sim_data$grid, "SVIX"
  )
  # splinefun averages tied strikes when duplicates are passed through.
  option_data_dup$impl_volatility[nrow(option_data_dup)] <- option_data$impl_volatility[3] + 0.02
  result_no_drop <- SVIX_cal(
    option_data_dup,
    zerodata,
    sim_data$filter,
    sim_data$grid,
    "SVIX",
    drop_duplicate_mnes = FALSE
  )
  option_data$impl_volatility[3] <- option_data$impl_volatility[3] + 0.01
  result_averaged <- SVIX_cal(
    option_data, zerodata, sim_data$filter, sim_data$grid, "SVIX"
  )

  expect_equal(result_default, result_unique)
  expect_equal(result_no_drop, result_averaged)
})

test_that("SVIX_reshape creates day blocks from simulated results", {
  sim_data <- make_simulated_svix_inputs()

  result_long <- SVIX_cal(
    sim_data$option_data, sim_data$zerodata, sim_data$filter, sim_data$grid, "ALL"
  )
  result_wide <- SVIX_reshape(result_long)
  result_wide_full <- SVIX_reshape(result_long, include_components = TRUE)

  expect_equal(nrow(result_wide), 4L)
  expect_named(
    result_wide,
    c("id", "date", "svix_30", "lvix_30", "vix_30", "svix_91", "lvix_91", "vix_91")
  )
  expect_true(all(c("svix_put_30", "svix_call_91", "dvix_91") %in% names(result_wide_full)))
})

test_that("batch results agree with single groups regardless of input order and extra rates", {
  s <- make_simulated_svix_inputs()
  x <- s$option_data
  calc <- function(data) SVIX_cal(data, s$zerodata, s$filter, s$grid, "ALL")
  groups <- split(x, list(x$id, x$date, x$days), drop = TRUE)
  solo <- do.call(rbind, lapply(groups, calc))
  rownames(solo) <- NULL

  expect_equal(calc(x), solo)
  extra <- transform(x[c(24, 40, 56), ], impl_volatility = impl_volatility + 0.1)
  expect_equal(calc(rbind(x, extra)), solo)
  x$rate <- 999
  expect_equal(calc(x[sample(nrow(x)), ]), solo)
})

test_that("tied endpoint quotes use the same IV for interpolation and extrapolation", {
  s <- make_simulated_svix_inputs()
  x <- s$option_data[1:8, ]
  ends <- c(1, 8)
  extra <- transform(x[ends, ], impl_volatility = impl_volatility + 0.1)
  tied <- SVIX_cal(rbind(x, extra), s$zerodata, s$filter, s$grid, "ALL", FALSE)
  x$impl_volatility[ends] <- x$impl_volatility[ends] + 0.05
  expect_equal(tied, SVIX_cal(x, s$zerodata, s$filter, s$grid, "ALL"))
})

test_that("rates use the latest available date and prefer exact maturities", {
  date <- as.Date("2024-01-31")
  z <- data.frame(
    date = date + c(-1, -1, -1, -2, 1),
    days = c(10L, 30L, 50L, 30L, 30L),
    rate = c(3, 5, 4, 2, 8)
  )
  lookup <- function(curve) rate_batch(rep(date, 2), c(30L, 40L), curve)
  expect_equal(lookup(z), c(0.05, 0.045))
  expect_equal(lookup(z[5:1, ]), c(0.05, 0.045))
  expect_equal(lookup(z[2, ])[1], 0.05)
  expect_true(all(is.na(lookup(z[5, ]))))
})

test_that("sparse groups keep their keys and empty results can be reshaped", {
  s <- make_simulated_svix_inputs()
  x <- s$option_data
  for (version in c("SVIX", "LVIX", "VIX", "ALL")) {
    calc <- function(data) SVIX_cal(data, s$zerodata, s$filter, s$grid, version)
    result <- calc(x[1:11, ])
    expect_equal(result$id, x$id[c(1, 9)])
    expect_true(all(is.na(result[2, -(1:3)])))
    expect_equal(calc(x[1:3, ])$id, x$id[1])

    empty <- calc(transform(x, delta = 0))
    expect_named(empty, names(result))
    expect_equal(nrow(empty), 0L)
    expect_named(SVIX_reshape(empty), c("id", "date"))
  }
  sparse <- x[c(1:3, 1), ]
  result <- SVIX_cal(sparse, s$zerodata, s$filter, s$grid, "SVIX", FALSE)
  expect_true(is.na(result$svix))
})

test_that("IDs retain their values and types", {
  s <- make_simulated_svix_inputs()
  x <- s$option_data[1:8, ]
  for (id in list("0012", factor("SPX"), 3000000000, 1.5)) {
    x$id <- id
    result <- SVIX_cal(x, s$zerodata, s$filter, s$grid, "SVIX")
    expect_identical(result$id, id)
  }
})

test_that("invalid inputs fail before pricing", {
  s <- make_simulated_svix_inputs()
  x <- s$option_data[1:8, ]
  calc <- function(data = x, grid = s$grid, filter = s$filter, version = "ALL") {
    SVIX_cal(data, s$zerodata, filter, grid, version)
  }
  expect_error(calc(version = "svix"), "version")
  expect_error(calc(grid = 80L), "grid")
  expect_error(calc(grid = c(80, 0)), "grid")
  expect_error(calc(grid = c(0, 2)), "grid")
  expect_error(calc(grid = c(1.5, 2)), "grid")
  expect_error(calc(filter = c(50, 20)), "filter")
  expect_error(calc(transform(x, days = 0)), "days")
  expect_error(calc(transform(x, mnes = NA_real_)), "mnes")
  expect_error(calc(transform(x, impl_volatility = -0.2)), "impl_volatility")
})

test_that("constant volatility agrees with analytic values at zero interest", {
  s <- make_simulated_svix_inputs()
  x <- transform(s$option_data[1:8, ], days = 365L, impl_volatility = 0.2)
  z <- data.frame(date = x$date[1], days = 365L, rate = 0)
  calc <- function(data) SVIX_cal(data, z, s$filter, c(1000L, 2L), "ALL")
  result <- calc(x)
  # Allow for truncation and discretization of the finite strike grid.
  expect_lt(abs(result$svix - expm1(0.2^2)), 1e-6)
  expect_lt(abs(result$lvix - 0.2^2 / 2), 1e-6)
  expect_lt(abs(result$vix - 0.2^2), 1e-6)
  zero <- calc(transform(x, impl_volatility = 0))
  expect_true(all(zero[-(1:3)] == 0))
})
