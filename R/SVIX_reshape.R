#' SVIX_reshape
#' @description Reshape long-format SVIX results into a wide table with
#'   day-based column blocks.
#' @param result_data A data frame returned by \code{SVIX_cal()}.
#' @param include_components Logical scalar. If \code{FALSE}, keep only core
#'   measures among \code{svix}, \code{lvix}, and \code{vix}. If \code{TRUE},
#'   keep all non-key result columns.
#' @export
SVIX_reshape <- function(result_data, include_components = FALSE)
{
  if (!is.data.frame(result_data)) {
    stop("result_data must be a data.frame.")
  }

  if (!is.logical(include_components) ||
      length(include_components) != 1L ||
      is.na(include_components)) {
    stop("include_components must be a single TRUE/FALSE value.")
  }

  key_cols <- c("id", "date", "days")
  missing_cols <- setdiff(key_cols, names(result_data))
  if (length(missing_cols) > 0) {
    stop(
      "result_data must contain columns: ",
      paste(key_cols, collapse = ", "),
      ". Missing: ",
      paste(missing_cols, collapse = ", "),
      "."
    )
  }

  if (anyDuplicated(result_data[key_cols]) > 0) {
    stop("result_data must have unique id-date-days rows before reshaping.")
  }

  if (include_components) {
    measure_cols <- setdiff(names(result_data), key_cols)
  } else {
    measure_cols <- intersect(c("svix", "lvix", "vix"), names(result_data))
  }

  if (length(measure_cols) == 0) {
    stop("No reshapeable measure columns found in result_data.")
  }

  if (!nrow(result_data)) return(result_data[c("id", "date")])

  reshape_input <- result_data[c(key_cols, measure_cols)]
  day_values <- sort(unique(reshape_input$days))

  wide <- stats::reshape(
    reshape_input,
    idvar = c("id", "date"),
    timevar = "days",
    direction = "wide",
    sep = "__"
  )

  names(wide) <- gsub("__", "_", names(wide), fixed = TRUE)

  ordered_measure_cols <- unlist(
    lapply(day_values, function(day_value) {
      paste0(measure_cols, "_", day_value)
    }),
    use.names = FALSE
  )

  wide <- wide[c("id", "date", ordered_measure_cols)]
  wide <- wide[order(wide$id, wide$date), , drop = FALSE]
  rownames(wide) <- NULL

  return(wide)
}
