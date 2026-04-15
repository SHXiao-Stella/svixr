\name{SVIX_cal}
\alias{SVIX_cal}
\title{Calculate SVIX, LVIX, and VIX-style option-implied measures}
\description{
Compute option-implied lower-bound measures from option surface data and
zero-coupon rates.
}
\usage{
SVIX_cal(option_data, zerodata, filter, grid, version,
  drop_duplicate_mnes = TRUE)
}
\arguments{
  \item{option_data}{A data frame with columns \code{id}, \code{date},
  \code{days}, \code{mnes}, \code{impl_volatility}, and \code{delta}.}

  \item{zerodata}{A data frame with columns \code{date}, \code{days}, and
  \code{rate}.}

  \item{filter}{A length-two numeric vector used to filter option deltas by
  absolute value.}

  \item{grid}{A length-two integer vector controlling the interpolation grid.}

  \item{version}{One of \code{"SVIX"}, \code{"LVIX"}, \code{"VIX"}, or
  \code{"ALL"}.}

  \item{drop_duplicate_mnes}{Logical scalar. If \code{TRUE}, duplicated
  \code{mnes} values are dropped within each group before interpolation.}
}
\value{
A data frame with one row per \code{id}-\code{date}-\code{days} group and the
requested measure columns.
}
\examples{
option_data <- data.frame(
  id = rep(108105L, 6),
  date = rep(as.Date("1996-01-04"), 6),
  days = rep(30L, 6),
  mnes = c(0.90, 0.95, 0.98, 1.02, 1.05, 1.10),
  impl_volatility = c(0.24, 0.22, 0.21, 0.20, 0.21, 0.23),
  delta = c(-45, -35, -25, 25, 35, 45)
)

zerodata <- data.frame(
  date = as.Date(c("1996-01-02", "1996-01-04", "1996-01-04")),
  days = c(15L, 15L, 50L),
  rate = c(5.75, 5.70, 5.60)
)

SVIX_cal(option_data, zerodata, c(20, 50), c(50L, 2L), "ALL")
}
