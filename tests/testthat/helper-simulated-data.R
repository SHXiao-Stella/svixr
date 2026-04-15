make_simulated_svix_inputs <- function(seed = 123, duplicate_mnes = FALSE) {
  set.seed(seed)

  ids <- c(108105L, 208205L)
  dates <- as.Date(c("2024-01-31", "2024-02-29"))
  maturities <- c(30L, 91L)
  mnes_template <- c(0.85, 0.90, 0.95, 0.98, 1.02, 1.05, 1.10, 1.15)
  delta_template <- c(-45, -38, -30, -22, 22, 30, 38, 45)

  groups <- expand.grid(
    id = ids,
    date = dates,
    days = maturities,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  option_chunks <- lapply(seq_len(nrow(groups)), function(i) {
    group_row <- groups[i, ]
    smile_level <- runif(1, min = 0.16, max = 0.24)
    smile_slope <- runif(1, min = 0.20, max = 0.35)
    iv_noise <- rnorm(length(mnes_template), mean = 0, sd = 0.003)

    data.frame(
      id = rep(group_row$id, length(mnes_template)),
      date = rep(group_row$date, length(mnes_template)),
      days = rep(group_row$days, length(mnes_template)),
      mnes = mnes_template,
      impl_volatility = pmax(
        0.05,
        smile_level + smile_slope * abs(mnes_template - 1) + iv_noise
      ),
      delta = delta_template
    )
  })

  option_data <- do.call(rbind, option_chunks)

  if (duplicate_mnes) {
    option_data <- rbind(option_data, option_data[c(3, 19), , drop = FALSE])
  }

  zerodata <- do.call(
    rbind,
    lapply(dates, function(dt) {
      curve_days <- c(7L, 15L, 60L, 120L, 365L)
      date_shift <- as.integer(dt - min(dates)) / 365
      data.frame(
        date = rep(dt, length(curve_days)),
        days = curve_days,
        rate = 4.5 + 0.004 * curve_days + date_shift
      )
    })
  )

  list(
    option_data = option_data,
    zerodata = zerodata,
    filter = c(20, 50),
    grid = c(80L, 2L)
  )
}
