#' SVIX_cal
#' @description This function calculate SVIX and other indicators related with option
#' @param option_data, Dataframe, column: id | date | days | mnes | impl_volatility | delta
#' @param zerodata, Dataframe, column: date | days | rate
#' @param filter, Vector, choose some option data 
#' @param grid, Vertor, used when interplating
#' @param version, Int, if "SVIX", calculate SVIX; if "LVIX", calculate LVIX
#' @param version, if "VIX", calculate VIX; if "ALL", calculate all indicators 
#' @param drop_duplicate_mnes Logical scalar. If TRUE, drop duplicated moneyness
#'   points within each group before interpolation.
#' @export

SVIX_cal <- function(option_data, zerodata, filter, grid, version,
                     drop_duplicate_mnes = TRUE) 
{
  # Deal with data, use the function and output the result

  if (!is.logical(drop_duplicate_mnes) ||
      length(drop_duplicate_mnes) != 1L ||
      is.na(drop_duplicate_mnes)) {
    stop("drop_duplicate_mnes must be a single TRUE/FALSE value.")
  }
  
  if (!is.character(version) || length(version) != 1L ||
      !version %in% c("SVIX", "LVIX", "VIX", "ALL")) {
    stop("version must be one of SVIX, LVIX, VIX or ALL.")
  }
  if (!is.numeric(grid) || length(grid) != 2L || any(!is.finite(grid)) ||
      any(grid <= 0 | grid != floor(grid)) ||
      grid[1] > .Machine$integer.max %/% 2L || grid[2] > .Machine$integer.max) {
    stop("grid must contain two positive integers within range.")
  }
  if (!is.numeric(filter) || length(filter) != 2L || any(!is.finite(filter)) ||
      filter[1] < 0 || filter[1] > filter[2]) {
    stop("filter must contain two non-negative bounds in ascending order.")
  }

  option_cols <- c("id", "date", "days", "mnes", "impl_volatility", "delta")
  if (!is.data.frame(option_data) || !all(option_cols %in% names(option_data))) {
    stop("option_data must contain: ", paste(option_cols, collapse = ", "), ".")
  }
  if (!is.data.frame(zerodata) || !all(c("date", "days", "rate") %in% names(zerodata))) {
    stop("zerodata must contain: date, days, rate.")
  }
  if (!is.numeric(option_data$delta)) stop("delta must be numeric.")

  # Only carry option columns into the merge. Rates come from zerodata.
  delta <- abs(option_data$delta)
  keep <- is.finite(delta) & delta >= filter[1] & delta <= filter[2]
  option_data <- option_data[keep, option_cols, drop = FALSE]
  option_data$date <- as.Date(option_data$date)

  if (anyNA(option_data$id) || anyNA(option_data$date)) {
    stop("Option id and date must not be missing.")
  }
  valid_days <- function(x) {
    is.numeric(x) && all(is.finite(x) & x == floor(x) & x <= .Machine$integer.max)
  }
  if (!valid_days(option_data$days) || any(option_data$days <= 0)) {
    stop("Option days must be positive integers.")
  }
  option_data$days <- as.integer(option_data$days)
  if (!is.numeric(option_data$mnes) || any(!is.finite(option_data$mnes) | option_data$mnes <= 0)) {
    stop("mnes must be finite and positive.")
  }
  iv <- option_data$impl_volatility
  if (!is.numeric(iv) || any(!is.finite(iv) | iv < 0)) {
    stop("impl_volatility must be finite and non-negative.")
  }

  # Use the same measure columns for sparse groups and empty filtered panels.
  missing_result <- function(rows) {
    out <- rows[c("id", "date", "days")]
    measures <- if (version == "ALL") c("svix", "lvix", "vix") else tolower(version)
    for (v in measures) {
      cols <- c(v, paste0(v, c("_put", "_call")), paste0("d", v))
      out[cols] <- list(rep(NA_real_, nrow(out)))
    }
    out
  }
  if (!nrow(option_data)) return(missing_result(option_data))

  zerodata$date <- as.Date(zerodata$date)
  if (anyNA(zerodata$date) || !valid_days(zerodata$days) || any(zerodata$days < 0) ||
      !is.numeric(zerodata$rate) || any(!is.finite(zerodata$rate))) {
    stop("zerodata requires valid dates, non-negative integer days and finite rates.")
  }
  unique_comb <- unique(option_data[c("date", "days")])
  unique_comb$rate <- rate_batch(unique_comb$date, unique_comb$days, zerodata)
  # Keep the first input quote for tied strikes even if merge reorders rows.
  option_data$.row <- seq_len(nrow(option_data))
  option_data <- merge(option_data, unique_comb, by = c("date", "days"))
  rm(unique_comb)
  option_data <- option_data[order(option_data$id, option_data$date, option_data$days,
                                   option_data$mnes, option_data$.row), ]
  option_data$.row <- NULL

  groups <- split(
    option_data,
    list(option_data$id, option_data$date, option_data$days),
    drop = TRUE
  )
  svix_result <- do.call(
    rbind,
    lapply(groups, function(group) {
      if (drop_duplicate_mnes) {
        group <- group[!duplicated(group$mnes), , drop = FALSE]
      }
      if (nrow(group) < 4L || (!drop_duplicate_mnes && length(unique(group$mnes)) < 4L)) {
        return(missing_result(group[1L, , drop = FALSE]))
      }
      Moments_Interpol(group, grid, version)
    })
  )
  rownames(svix_result) <- NULL

  return(svix_result)
}


# #' OM_Interpolate
# #' @description This function Interpolate
# OM_Interpolate <- function(mnes, vol, grid) 
# {
#   # Set the grid in terms of moneyness
#   # Use points -500:500, i.e., 1001 points for integral approximation
#   m <- grid[1]  
#   # Use moneyness 1/(1+2) to 1+2 - should be enough as claimed
#   k <- grid[2]  
#   u <- (1 + k)^(1/m)
  
#   # Create strikes using s=1, i.e., get k/s = moneyness
#   mi <- seq(-m, m, by = 1)
#   ki <- u^mi
#   iv <- rep(NA, length(ki))
  
#   mnes <- as.vector(mnes)
#   vol <- as.vector(vol)
  
#   # Sort the data by mnes
#   sort_order <- order(mnes)
#   mnes <- mnes[sort_order]
#   vol <- vol[sort_order]
  
#   # Using monotone Hermite spline according to the method of Fritsch and Carlson
#   currspline <- splinefun(mnes, vol, method = "monoH.FC")

#   # OTM calls
#   k_s_max <- max(mnes)  
#   # OTM puts
#   k_s_min <- min(mnes)  
#   # IV for more OTM puts (min k/s)
#   iv_max <- vol[1]       
#   # IV for more OTM calls (max k/s)
#   iv_min <- vol[length(vol)]  
  
#   ## Calculate the interpolated/extrapolated IV for these k/s
#   # More OTM calls
#   ks_larger_ind <- ki > k_s_max  
#   # More OTM puts
#   ks_smaller_ind <- ki < k_s_min  
#   ks_between_ind <- ki >= k_s_min & ki <= k_s_max
  
#   if (sum(ks_larger_ind) > 0) 
#   {
#     iv[ks_larger_ind] <- iv_min
#   }
  
#   if (sum(ks_smaller_ind) > 0) 
#   {
#     iv[ks_smaller_ind] <- iv_max
#   }
  
#   # Evaluate the spline at ki[ks_between_ind]
#   if (sum(ks_between_ind) > 0) 
#   {
#     s <- currspline(ki[ks_between_ind])
#     iv[ks_between_ind] <- s
#   }
  
#   return(list(iv = iv, ki = ki))
# }


# # `Moments_Interpol
# #' @description This function calculate SVIX
# Moments_Interpol <- function(data,grid,version){
#   mnes <- data$mnes
#   vol <- data$impl_volatility
  
#   id <- unique(data$id)
#   date <- unique(data$date)
#   days <- unique(data$days)
#   zero_rate <- unique(data$rate)
  
#   # Set the grid in terms of moneyness
#   # Use points -500:500, i.e., 1001 points for integral approximation
#   m <- grid[1] 
#   # Use moneyness 1/(1+2) to 1+2 - should be enough as claimed
#   k <- grid[2] 
#   # grid <- c(m,k)
#   # Create strikes using s=1, i.e., get k/s = moneyness
#   mi <- seq(-m, m, by = 1)
#   u <- (1 + k)^(1/m)
#   ki <- u^mi
  
#   # define maturity and forward price (for S0=1)
#   mat <- days / 365
#   er <- exp(mat * zero_rate)
  
#   # compute the moments with interpolation
#   nopt <- length(mnes)
#   svix <- NA; svix_call <- NA; svix_put <- NA; dsvix <- NA
#   lvix <- NA; lvix_call <- NA; lvix_put <- NA; dlvix <- NA
#   vix <- NA; vix_call <- NA; vix_put <- NA; dvix <- NA
  
#   # if (length(mnes) >= 4 & length(unique(mnes)) == length(mnes)) {
#   if (length(mnes) >= 4) {
#     # Interpolate
#     result <- OM_IV(mnes, vol, ki)
#     # result <- OM_Interpolate(mnes, vol, grid)
#     iv <- result$iv
#     ki <- result$ki

#     # Set constant values
#     r <- rep(zero_rate[1], length(ki))
#     T <- rep(mat[1], length(ki))
    
#     # Calculate a bunch of BS prices
#     # OTM calls, mnes > 1
#     otmcalls <- ki >= 1
#     kicalls <- ki[otmcalls]
#     currcalls <- mapply(BlackScholes_call_cpp, S0 = rep(1, length(kicalls)), K = ki[otmcalls], r = r[otmcalls], sigma = iv[otmcalls], T = T[otmcalls])
    
#     # OTM puts,  mnes <= 1
#     kiputs <- ki[!otmcalls]
#     currputs <- mapply(BlackScholes_put_cpp, S0 = rep(1, length(kiputs)), K = kiputs, r = r[!otmcalls], sigma = iv[!otmcalls], T = T[!otmcalls])
    
#     ### use the gridparams to define some variables
#     u <- (1 + k)^(1/m)
#     mi <- seq(-m, m)
#     ic <- mi[otmcalls]
#     ip <- mi[!otmcalls]
    
#     # Create Ki
#     Ki <- c(u^ip, u^ic)
#     Ki <- matrix(Ki, ncol = 1)
    
#     # Create Q
#     Q <- c(currputs, currcalls)
#     Q <- matrix(Q, ncol = 1)
    
#     # Calculate dKi
#     dKi <- matrix(NA, nrow = length(Q), ncol = 1)
    
#     x <- (Ki[3:length(Ki),] - Ki[1:(length(Ki)-2),]) / 2
#     x <- matrix(x, ncol = 1)
#     dKi[2:(length(Q)-1),] <- x
#     dKi[1,] <- Ki[2,] - Ki[1,]
#     dKi[length(Q),] <- Ki[length(Ki),] - Ki[length(Ki)-1,]
#     dKi <- abs(dKi)
    
#     # Set K0sq
#     K0sq <- 1
    
#     # compute SVIX
#     if (version == 'SVIX'){ 
#       # Set svar_multiplier
#       svar_multiplier <- 2 * er

#       # Calculate svar_ingredients
#       svar_ingredients <- (dKi * Q) / K0sq

#       # Calculate SVIX
#       svix <- svar_multiplier * sum(svar_ingredients) / mat
      
#       # for OTM put fraction in SVIX 
#       svar_put <- svar_ingredients[1:m,1]
#       svix_put <- svar_multiplier * sum(svar_put)/mat
      
#       # for OTM call fraction in SVIX
#       svar_call <- svar_ingredients[(m+1): dim(svar_ingredients)[1], 1]
#       svix_call <- svar_multiplier * sum(svar_call) / mat
      
#       # dsvix
#       dsvix <- svix - (svix_put + svix_call)
#       dicct <- data.frame(id = id[1], date = date[1], days = days[1], svix = svix, svix_put = svix_put, svix_call = svix_call, dsvix = dsvix)
#     }
#     # dicct <- data.frame(id = id[1], date = date[1], days = days[1], svix = svix, svix_put = svix_put, svix_call = svix_call, dsvix = dsvix)
#     else if (version == 'VIX') {
      
#       vix_multiplier <- 2 * er 
      
#       # 1/K^2
#       vix_frac_1 <- 1 / (Ki ** 2)
#       # 1/K^2 * option price
#       vix_frac_2 <- vix_frac_1 * Q
#       # 1/K^2 * option price * delta K
#       vix_ingredients <- (dKi * vix_frac_2) / K0sq

#       # Calculate VIX
#       vix <- vix_multiplier * sum(vix_ingredients) / mat

#       # for OTM put fraction in VIX 
#       var_put <- vix_ingredients[1:m, 1]
#       vix_put <- vix_multiplier * sum(var_put) / mat
#       # for OTM call fraction in VIX
#       var_call <- vix_ingredients[(m+1): dim(vix_ingredients)[1], 1]
#       vix_call <- vix_multiplier * sum(var_call) / mat
#       # dvix
#       dvix <- vix - (vix_put + vix_call)

#       # Output
#       dicct <- data.frame(id = id[1], date = date[1], days = days[1], vix = vix, vix_put = vix_put, vix_call = vix_call, dvix = dvix) 
#     }
#     else if (version == 'LVIX'){

#       lvix_multiplier <- er 

#       # 1/K * option price 
#       lvix_frac <- (1 / Ki) * Q
#       # 1/K * option price * delta K
#       lvix_ingredients <- (dKi * lvix_frac) / K0sq

#       # Calculate LVIX
#       lvix <- lvix_multiplier * sum(lvix_ingredients) / mat
      
#       # for OTM put fraction in LVIX 
#       lvar_put <- lvix_ingredients[1:m, 1]
#       lvix_put <- lvix_multiplier * sum(lvar_put) / mat
#       # for OTM call fraction in LVIX
#       lvar_call <- lvix_ingredients[(m+1): dim(lvix_ingredients)[1], 1]
#       lvix_call <- lvix_multiplier * sum(lvar_call) / mat
#       # dlvix
#       dlvix <- lvix - (lvix_put + lvix_call)

#       # Output
#       dicct <- data.frame(id = id[1], date = date[1], days = days[1], lvix = lvix, lvix_put = lvix_put, lvix_call = lvix_call, dlvix = dlvix) 
#     }
#     else if (version == 'ALL'){
#       # SVIX
#       svar_multiplier <- 2 * er
#       svar_ingredients <- (dKi * Q) / K0sq
#       svix <- svar_multiplier * sum(svar_ingredients) / mat
#       svar_put <- svar_ingredients[1:m,1]
#       svix_put <- svar_multiplier * sum(svar_put)/mat
#       svar_call <- svar_ingredients[(m+1): dim(svar_ingredients)[1], 1]
#       svix_call <- svar_multiplier * sum(svar_call) / mat
#       dsvix <- svix - (svix_put + svix_call)
      
#       # LVIX
#       lvix_multiplier <- er 
#       lvix_frac <- (1 / Ki) * Q
#       lvix_ingredients <- (dKi * lvix_frac) / K0sq
#       lvix <- lvix_multiplier * sum(lvix_ingredients) / mat
#       lvar_put <- lvix_ingredients[1:m, 1]
#       lvix_put <- lvix_multiplier * sum(lvar_put) / mat
#       lvar_call <- lvix_ingredients[(m+1): dim(lvix_ingredients)[1], 1]
#       lvix_call <- lvix_multiplier * sum(lvar_call) / mat
#       dlvix <- lvix - (lvix_put + lvix_call)

#       # VIX
#       vix_multiplier <- 2 * er 
#       vix_frac_1 <- 1 / (Ki ** 2)
#       vix_frac_2 <- vix_frac_1 * Q
#       vix_ingredients <- (dKi * vix_frac_2) / K0sq
#       vix <- vix_multiplier * sum(vix_ingredients) / mat
#       var_put <- vix_ingredients[1:m, 1]
#       vix_put <- vix_multiplier * sum(var_put) / mat
#       var_call <- vix_ingredients[(m+1): dim(vix_ingredients)[1], 1]
#       vix_call <- vix_multiplier * sum(var_call) / mat
#       dvix <- vix - (vix_put + vix_call)

#       # Output
#       dicct <- data.frame(id = id[1], date = date[1], days = days[1], svix = svix, svix_put = svix_put, svix_call = svix_call, dsvix = dsvix, lvix = lvix, lvix_put = lvix_put, lvix_call = lvix_call, dlvix = dlvix, vix = vix, vix_put = vix_put, vix_call = vix_call, dvix = dvix)
#     }
#   }
#   return(dicct)
# }
