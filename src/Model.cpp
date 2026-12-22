// Some tips:
// If you want to update your function, you should add an export note
#include "RcppArmadillo.h"
#include <Rcpp.h>
#include <cmath>
#include "Model.h"

double BlackScholes_call_cpp(double S0, double K, double r, double sigma, double T) 
{
    if (sigma == 0.0) return std::max(S0 - K * exp(-r * T), 0.0);
    double d1 = (log(S0 / K) + (r + std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
    double d2 = (log(S0 / K) + (r - std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
    double call = S0 * R::pnorm(d1, 0.0, 1.0, true, false) - K * exp(-r * T) * R::pnorm(d2, 0.0, 1.0, true, false);
    return call;
}

double BlackScholes_put_cpp(double S0, double K, double r, double sigma, double T) 
{
    if (sigma == 0.0) return std::max(K * exp(-r * T) - S0, 0.0);
    double d1 = (log(S0 / K) + (r + std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
    double d2 = (log(S0 / K) + (r - std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
    double put = K * exp(-r * T) * R::pnorm(-d2, 0.0, 1.0, true, false) - S0 * R::pnorm(-d1, 0.0, 1.0, true, false);
    return put;
}

double rate_impl(double target_date, int days, const DateVector& dates,
                 const IntegerVector& day_vec, const NumericVector& rates)
{
  int n = dates.size();
  bool date_found = false;
  bool has_rate1 = false;
  bool has_rate2 = false;
  bool has_closest = false;
  double rate1 = NA_REAL, rate2 = NA_REAL;
  int days1 = NA_INTEGER, days2 = NA_INTEGER;
  double closest_date = NA_REAL;

  for (int i = 0; i < n; ++i)
  {
    double current_date = double(dates[i]);
    if (current_date == target_date)
    {
      date_found = true;
      if (day_vec[i] == days)
      {
        return rates[i] / 100;
      }
      if (day_vec[i] > days && (!has_rate1 || day_vec[i] < days1))
      {
        rate1 = rates[i];
        days1 = day_vec[i];
        has_rate1 = true;
      }
      if (day_vec[i] < days && (!has_rate2 || day_vec[i] > days2))
      {
        rate2 = rates[i];
        days2 = day_vec[i];
        has_rate2 = true;
      }
    }

    if (current_date < target_date && (!has_closest || current_date > closest_date))
    {
      closest_date = current_date;
      has_closest = true;
    }
  }

  if (!date_found && has_closest)
  {
    for (int i = 0; i < n; ++i)
    {
      if (double(dates[i]) == closest_date)
      {
        if (day_vec[i] == days)
        {
          return rates[i] / 100;
        }
        if (day_vec[i] > days && (!has_rate1 || day_vec[i] < days1))
        {
          rate1 = rates[i];
          days1 = day_vec[i];
          has_rate1 = true;
        }
        if (day_vec[i] < days && (!has_rate2 || day_vec[i] > days2))
        {
          rate2 = rates[i];
          days2 = day_vec[i];
          has_rate2 = true;
        }
      }
    }
  }

  if (has_rate1 && has_rate2)
  {
    return (rate2 + (rate1 - rate2) * (days - days2) / (days1 - days2)) / 100;
  }
  else if (has_rate1)
  {
    return rate1 / 100;
  }
  else if (has_rate2)
  {
    return rate2 / 100;
  }

  return NA_REAL;
}

// [[Rcpp::export]]
double rate(Date date, int days, DataFrame ratedata_year) 
{
  DateVector dates = as<DateVector>(ratedata_year["date"]);
  IntegerVector day_vec = as<IntegerVector>(ratedata_year["days"]);
  NumericVector rates = as<NumericVector>(ratedata_year["rate"]);
  return rate_impl(double(date), days, dates, day_vec, rates);
}

// [[Rcpp::export]]
NumericVector rate_batch(DateVector dates_query, IntegerVector days_query, DataFrame ratedata_year)
{
  DateVector dates = as<DateVector>(ratedata_year["date"]);
  IntegerVector day_vec = as<IntegerVector>(ratedata_year["days"]);
  NumericVector rates = as<NumericVector>(ratedata_year["rate"]);

  int n_query = dates_query.size();
  NumericVector out(n_query);
  for (int i = 0; i < n_query; ++i)
  {
    out[i] = rate_impl(double(dates_query[i]), days_query[i], dates, day_vec, rates);
  }
  return out;
}


List OM_IV(NumericVector mnes, NumericVector vol, NumericVector ki) 
{
  // int m = grid[0];
  // double k = grid[1];
  // double u = pow(1 + k, 1.0 / m);

  // Use the same mean for tied strikes as splinefun, including at the tails.
  double k_s_min = min(mnes);
  double k_s_max = max(mnes);
  NumericVector left_vol = vol[mnes == k_s_min];
  NumericVector right_vol = vol[mnes == k_s_max];
  double iv_max = mean(left_vol);
  double iv_min = mean(right_vol);

  // NumericVector mi = Rcpp::wrap(seq(-m, m));
  // NumericVector ki(mi.size());
  // std::transform(mi.begin(), mi.end(), ki.begin(), [u](double x) { return pow(u, x); });
  NumericVector iv(ki.size(), NA_REAL);
  
  // Call R function: splinefun
  // Using monotone Hermite spline according to the method of Fritsch and Carlson
  Environment stats("package:stats");
  Function splinefun = stats["splinefun"];
  Function ties = Environment::base_env()["mean"];
  SEXP currspline = splinefun(Named("x") = mnes, Named("y") = vol,
                              Named("method") = "monoH.FC", Named("ties") = ties);
  Function currsplineFunc(currspline);
  
  // Calculate the interpolated/extrapolated IV for these k/s
  LogicalVector ks_between_ind = (ki >= k_s_min) & (ki <= k_s_max);
  NumericVector ki_between = ki[ks_between_ind];
  NumericVector spline_vals;
  if (ki_between.size() > 0) {
    spline_vals = Rcpp::as<NumericVector>(currsplineFunc(ki_between));
  }

  int spline_index = 0;
  for (int i = 0; i < ki.size(); ++i) 
  {
    if (ki[i] < k_s_min) 
    {
      // More OTM puts
      iv[i] = iv_max;
    } 
    else if (ki[i] > k_s_max) 
    {
      // More OTM calls
      iv[i] = iv_min;
    } 
    else 
    {
      // Evaluate the spline at ki[ks_between_ind]
      iv[i] = spline_vals[spline_index];
      spline_index++;
    }
  }
  return List::create(Named("iv") = iv, Named("ki") = ki);
}

// [[Rcpp::export]]
DataFrame Moments_Interpol(DataFrame data, IntegerVector grid, std::string version) 
{
  NumericVector mnes = data["mnes"];
  NumericVector vol = data["impl_volatility"];
  
  // Use R subsetting to preserve character IDs, factors and large numeric IDs.
  Function subset = Environment::base_env()["["];
  RObject id = subset(data["id"], 1L);
  DateVector dateVec = data["date"];
  Date date = dateVec[0];
  IntegerVector daysVec = data["days"];
  int days = daysVec[0];
  NumericVector rateVec = data["rate"];
  double zero_rate = rateVec[0];
  
  // Grid and ki calculation
  int m = grid[0];
  double k = grid[1];
  double u = pow(1 + k, 1.0 / m);
  NumericVector mi = Rcpp::wrap(seq(-m, m));
  NumericVector ki(mi.size());
  std::transform(mi.begin(), mi.end(), ki.begin(), [u](double x) { return pow(u, x); });
  
  // Define maturity and Annualize (T-t)/365
  double mat = days / 365.0;
  
  // Risk-free return
  double er = exp(mat * zero_rate);

  // Declare DataFrame  
  DataFrame dicct;

  // Start calculate (compute the moments WITH INTERPOLATION)
  if (mnes.size() >= 4) {
    // Define forward price (for S0=1)
    double K0sq = 1;

    // Interpolate
    List result = OM_IV(mnes, vol, ki);
    NumericVector iv = result["iv"];
    ki = result["ki"];

    LogicalVector otmcalls = ki >= 1;
    NumericVector kicalls = ki[otmcalls];
    NumericVector kiputs = ki[!otmcalls];
    NumericVector ivcalls = iv[otmcalls];
    NumericVector ivputs = iv[!otmcalls];

    NumericVector currcalls(kicalls.size());
    NumericVector currputs(kiputs.size());

    // Calculate a bunch of BS prices for values in otmcalls = ki >= 1
    // OTM calls, mnes >= 1
    for (int i = 0; i < kicalls.size(); ++i) {
      currcalls[i] = BlackScholes_call_cpp(1, kicalls[i], zero_rate, ivcalls[i], mat);
    }
    
    // Calculate a bunch of BS prices for values in otmcalls = ki < 1 (or, !otmcalls)
    // OTM puts, mnes < 1
    for (int i = 0; i < kiputs.size(); ++i) {
      currputs[i] = BlackScholes_put_cpp(1, kiputs[i], zero_rate, ivputs[i], mat);
    }
    
    // Create Q
    int totalSize = currputs.size() + currcalls.size();
    NumericVector Q(totalSize);
    // Copy currputs and currcalls into Q
    std::copy(currputs.begin(), currputs.end(), Q.begin());
    std::copy(currcalls.begin(), currcalls.end(), Q.begin() + currputs.size());
    

    // Create dki
    NumericVector dKi(Q.size(), NA_REAL);
    // Calculate dKi
    for (int i = 1; i < Q.size() - 1; ++i) {
      dKi[i] = std::abs((ki[i + 1] - ki[i - 1]) / 2);
    }
    dKi[0] = std::abs(ki[1] - ki[0]);
    dKi[Q.size() - 1] = std::abs(ki[ki.size() - 1] - ki[ki.size() - 2]);
    

    // Calculate the required value based on "version"
    if (version == "SVIX") 
    {
      // Declare the variable that in the if-else structure
      double svix = NA_REAL, svix_call = NA_REAL, svix_put = NA_REAL, dsvix = NA_REAL;

      //NumericVector svar_ingredients = (dKi * Q) / K0sq;
      //double svar_multiplier = 2 * er;
      //double svix = svar_multiplier * sum((dKi * Q) / K0sq) / mat;
      //double svix_put = svar_multiplier * sum((dKi[Range(0, m - 1)] * Q[Range(0, m - 1)]) / K0sq) / mat;
      //double svix_call = svar_multiplier * sum((dKi[Range(m, Q.size() - 1)] * Q[Range(m, Q.size() - 1)]) / K0sq) / mat;
      //double dsvix = svix - (svix_put + svix_call);
      
      // Calculate SVIX
      // Set svix_multiplier
      double svix_multiplier = 2 * er;
      
      // Calculate svix_ingredients
      NumericVector svix_ingredients = (dKi * Q) / K0sq;
      
      // Calculate SVIX
      // double svix = svix_multiplier * sum(svix_ingredients) / mat;
      svix = svix_multiplier * sum(svix_ingredients) / mat;
      
      // for OTM put fraction in SVIX 
      NumericVector svar_put = svix_ingredients[Range(0, m - 1)];
      // double svix_put = svix_multiplier * sum(svar_put) / mat;
      svix_put = svix_multiplier * sum(svar_put) / mat;
      
      // for OTM call fraction in SVIX
      NumericVector svar_call = svix_ingredients[Range(m, svix_ingredients.size() - 1)];
      svix_call = svix_multiplier * sum(svar_call) / mat;
      
      // dsvix
      dsvix = svix - (svix_put + svix_call);
      
      
      dicct = DataFrame::create(
        Named("id") = id,
        Named("date") = date,
        Named("days") = days,
        Named("svix") = svix,
        Named("svix_put") = svix_put,
        Named("svix_call") = svix_call,
        Named("dsvix") = dsvix
      );
    } 
    else if (version == "LVIX") 
    {
      // Declare the variable that in the if-else structure
      double lvix = NA_REAL, lvix_call = NA_REAL, lvix_put = NA_REAL, dlvix = NA_REAL;

      // Calculate LVIX

      // Set lvix_multiplier
      double lvix_multiplier = er;
      
      // 1/K * option price 
      NumericVector lvix_frac = (1 / ki) * Q;
      
      // 1/K * option price * delta K
      NumericVector lvix_ingredients = (dKi * lvix_frac) / K0sq;
      
      // Calculate LVIX
      lvix = lvix_multiplier * sum(lvix_ingredients) / mat;
      
      // for OTM put fraction in LVIX
      NumericVector lvar_put = lvix_ingredients[Range(0, m - 1)];
      lvix_put = lvix_multiplier * sum(lvar_put) / mat;
      
      // for OTM call fraction in LVIX
      NumericVector lvar_call = lvix_ingredients[Range(m, lvix_ingredients.size() - 1)];
      lvix_call = lvix_multiplier * sum(lvar_call) / mat;
      
      // dlvix
      dlvix = lvix - (lvix_put + lvix_call);
      
      
      dicct = DataFrame::create(
        Named("id") = id,
        Named("date") = date,
        Named("days") = days,
        Named("lvix") = lvix,
        Named("lvix_put") = lvix_put,
        Named("lvix_call") = lvix_call,
        Named("dlvix") = dlvix
      );
    } 
    else if (version == "VIX")
    {
      // Declare the variable that in the if-else structure
      double vix = NA_REAL, vix_call = NA_REAL, vix_put = NA_REAL, dvix = NA_REAL;

      // Calculate VIX
      
      // Set vix_multiplier
      double vix_multiplier = 2 * er;
      
      // 1/K^2
      NumericVector vix_frac_1 = 1 / pow(ki, 2);
      
      // 1/K^2 * option price
      NumericVector vix_frac_2 = vix_frac_1 * Q;
      
      // 1/K^2 * option price * delta K
      NumericVector vix_ingredients = (dKi * vix_frac_2) / K0sq;
      
      // Calculate VIX
      vix = vix_multiplier * sum(vix_ingredients) / mat;

      // for OTM put fraction in VIX
      NumericVector var_put = vix_ingredients[Range(0, m - 1)];
      vix_put = vix_multiplier * sum(var_put) / mat;
      
      // for OTM call fraction in VIX
      NumericVector var_call = vix_ingredients[Range(m, vix_ingredients.size() - 1)];
      vix_call = vix_multiplier * sum(var_call) / mat;
      
      // dvix
      dvix = vix - (vix_put + vix_call);
    

      dicct = DataFrame::create(
        Named("id") = id,
        Named("date") = date,
        Named("days") = days,
        Named("vix") = vix,
        Named("vix_put") = vix_put,
        Named("vix_call") = vix_call,
        Named("dvix") = dvix
      );
    }
    else if (version == "ALL")
    {
      // Declare the variable that in the if-else structure
      double svix = NA_REAL, svix_call = NA_REAL, svix_put = NA_REAL, dsvix = NA_REAL;
      double lvix = NA_REAL, lvix_call = NA_REAL, lvix_put = NA_REAL, dlvix = NA_REAL;
      double vix = NA_REAL, vix_call = NA_REAL, vix_put = NA_REAL, dvix = NA_REAL;
      
      // Calculate ALL Indicators

      //  SVIX
      double svix_multiplier = 2 * er;
      NumericVector svix_ingredients = (dKi * Q) / K0sq;
      svix = svix_multiplier * sum(svix_ingredients) / mat;
      NumericVector svar_put = svix_ingredients[Range(0, m - 1)];
      svix_put = svix_multiplier * sum(svar_put) / mat;
      NumericVector svar_call = svix_ingredients[Range(m, svix_ingredients.size() - 1)];
      svix_call = svix_multiplier * sum(svar_call) / mat;
      dsvix = svix - (svix_put + svix_call);
      
      // LVIX
      double lvix_multiplier = er;
      NumericVector lvix_frac = (1 / ki) * Q;
      NumericVector lvix_ingredients = (dKi * lvix_frac) / K0sq;
      lvix = lvix_multiplier * sum(lvix_ingredients) / mat;
      NumericVector lvar_put = lvix_ingredients[Range(0, m - 1)];
      lvix_put = lvix_multiplier * sum(lvar_put) / mat;
      NumericVector lvar_call = lvix_ingredients[Range(m, lvix_ingredients.size() - 1)];
      lvix_call = lvix_multiplier * sum(lvar_call) / mat;
      dlvix = lvix - (lvix_put + lvix_call);
      
      // VIX
      double vix_multiplier = 2 * er;
      NumericVector vix_frac_1 = 1 / pow(ki, 2);
      NumericVector vix_frac_2 = vix_frac_1 * Q;
      NumericVector vix_ingredients = (dKi * vix_frac_2) / K0sq;
      vix = vix_multiplier * sum(vix_ingredients) / mat;
      NumericVector var_put = vix_ingredients[Range(0, m - 1)];
      vix_put = vix_multiplier * sum(var_put) / mat;
      NumericVector var_call = vix_ingredients[Range(m, vix_ingredients.size() - 1)];
      vix_call = vix_multiplier * sum(var_call) / mat;
      dvix = vix - (vix_put + vix_call);
      
      dicct = DataFrame::create(
        Named("id") = id,
        Named("date") = date,
        Named("days") = days,
        Named("svix") = svix,
        Named("svix_put") = svix_put,
        Named("svix_call") = svix_call,
        Named("dsvix") = dsvix,
        Named("lvix") = lvix,
        Named("lvix_put") = lvix_put,
        Named("lvix_call") = lvix_call,
        Named("dlvix") = dlvix,
        Named("vix") = vix,
        Named("vix_put") = vix_put,
        Named("vix_call") = vix_call,
        Named("dvix") = dvix
      );
    }
    return dicct;
  }
  // else, return a NA DataFrame
  return DataFrame::create(); 
}

// // [[Rcpp::export]]
// Rcpp::NumericVector BlackScholes_call_cpp(double S0, double K, double r, double sigma, double T) 
// {
//   double d1 = (log(S0 / K) + (r + std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
//   double d2 = (log(S0 / K) + (r - std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
  
//   double call = S0 * R::pnorm(d1, 0.0, 1.0, true, false) - K * exp(-r * T) * R::pnorm(d2, 0.0, 1.0, true, false);
//   // double put = K * exp(-r * T) * R::pnorm(-d2, 0.0, 1.0, true, false) - S0 * R::pnorm(-d1, 0.0, 1.0, true, false);
  
//   return Rcpp::NumericVector::create(call);
// }

// // [[Rcpp::export]]
// Rcpp::NumericVector BlackScholes_put_cpp(double S0, double K, double r, double sigma, double T) 
// {
//   double d1 = (log(S0 / K) + (r + std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
//   double d2 = (log(S0 / K) + (r - std::pow(sigma, 2) / 2) * T) / (sigma * sqrt(T));
  
//   // double call = S0 * R::pnorm(d1, 0.0, 1.0, true, false) - K * exp(-r * T) * R::pnorm(d2, 0.0, 1.0, true, false);
//   double put = K * exp(-r * T) * R::pnorm(-d2, 0.0, 1.0, true, false) - S0 * R::pnorm(-d1, 0.0, 1.0, true, false);
  
//   return Rcpp::NumericVector::create(put);
// }
