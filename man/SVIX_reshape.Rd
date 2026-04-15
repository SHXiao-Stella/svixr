\name{SVIX_reshape}
\alias{SVIX_reshape}
\title{Reshape long-format SVIX results into wide format}
\description{
Convert long-format output from \code{\link{SVIX_cal}} into a wide table with
column blocks organized by \code{days}.
}
\usage{
SVIX_reshape(result_data, include_components = FALSE)
}
\arguments{
  \item{result_data}{A data frame returned by \code{\link{SVIX_cal}}.}

  \item{include_components}{Logical scalar. If \code{FALSE}, keep only core
  measures among \code{svix}, \code{lvix}, and \code{vix}. If \code{TRUE},
  keep all non-key result columns.}
}
\value{
A wide-format data frame keyed by \code{id} and \code{date}. For each
\code{days} value, the selected measures are added as one block of columns
named \code{measure_days}.
}
\examples{
option_data <- data.frame(
  id = rep(108105L, 12),
  date = rep(as.Date("1996-01-04"), 12),
  days = c(rep(30L, 6), rep(91L, 6)),
  mnes = rep(c(0.90, 0.95, 0.98, 1.02, 1.05, 1.10), 2),
  impl_volatility = c(
    0.24, 0.22, 0.21, 0.20, 0.21, 0.23,
    0.27, 0.25, 0.24, 0.23, 0.24, 0.26
  ),
  delta = rep(c(-45, -35, -25, 25, 35, 45), 2)
)

zerodata <- data.frame(
  date = as.Date(c("1996-01-04", "1996-01-04", "1996-01-04")),
  days = c(15L, 50L, 100L),
  rate = c(5.70, 5.60, 5.50)
)

result_long <- SVIX_cal(option_data, zerodata, c(20, 50), c(50L, 2L), "ALL")
SVIX_reshape(result_long)
}
