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
  result_no_drop <- SVIX_cal(
    option_data,
    zerodata,
    sim_data$filter,
    sim_data$grid,
    "SVIX",
    drop_duplicate_mnes = FALSE
  )

  expect_equal(result_default, result_unique)
  expect_equal(result_no_drop, result_unique)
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
