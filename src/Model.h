#ifndef GUARD_model_h
#define GUARD_model_h

#include "State.h"
#include <iostream>
using namespace Rcpp;
using namespace std;

class Model
{
public:
    Model(){};    

    double BlackScholes_call_cpp(double S0, double K, double r, double sigma, double T);
    double BlackScholes_put_cpp(double S0, double K, double r, double sigma, double T);
    double rate(Date date, int days, DataFrame ratedata_year);
    List OM_IV(NumericVector mnes, NumericVector vol, NumericVector ki);
    DataFrame Moments_Interpol(DataFrame data, IntegerVector grid, std::string version);
};


#endif
