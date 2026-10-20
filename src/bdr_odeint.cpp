// bdr_odeint.cpp
//
// Solution of the ODE system of the BDR model with the solvers of Boost.odeint, in the style of
// DDD (src/dd_integrate_odeint.cpp): a functor with the right-hand side, a driver that integrates it with
// an odeint stepper chosen by name, and a NumericVector as result.
//
// THE RIGHT-HAND SIDE.  For a state vector x of length d the equation is
//     dx[i]/dt = dg[i] * x[i] + sum_t C[i, t] * x[S[i, t]]
// where t runs over the terms of the equation, S[i, t] is the state that feeds state i in term t (the
// source: the destination state shifted back by the shift of the term, as in DDD where xx[(2:(lx+1))-1] is
// the source of state n) and C[i, t] is the coefficient of the term at that source state.  In R the
// matrices S and C are built by bdr_rhs_setup() (likelihood) and bdr_cond_rhs_setup() (conditioning),
// and passed as vectors with the column-major layout of matrix(., nrow = d).  Entries with a zero
// coefficient (sources outside the state space, marked by the index d + 1) are dropped here, so the
// right-hand side visits only the nonzero terms and the state vector needs no padding.

#define STRICT_R_HEADERS
#include "config.h"
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include "odeint_helper.h"

using namespace Rcpp;

class bdr_rhs
{
public:
  bdr_rhs(const NumericVector& dg_, const IntegerVector& S_, const NumericVector& C_)
  {
    d = static_cast<size_t>(dg_.size());
    if (d == 0 || S_.size() != C_.size() || (static_cast<size_t>(S_.size()) % d) != 0) {
      throw std::runtime_error("bdr_rhs: inconsistent dimensions of dg, S and C");
    }
    const size_t nt = static_cast<size_t>(S_.size()) / d;
    dg.assign(dg_.begin(), dg_.end());
    row.assign(d + 1, 0);
    // pass 1: count the nonzero terms per state; pass 2: fill (stored per state for memory locality)
    for (size_t t = 0; t < nt; ++t) for (size_t i = 0; i < d; ++i) {
      if (C_[i + t * d] != 0.0) ++row[i + 1];
    }
    for (size_t i = 0; i < d; ++i) row[i + 1] += row[i];
    col.resize(row[d]); val.resize(row[d]);
    std::vector<size_t> pos(row.begin(), row.end() - 1);
    for (size_t t = 0; t < nt; ++t) for (size_t i = 0; i < d; ++i) {
      const double c = C_[i + t * d];
      if (c == 0.0) continue;
      const int s = S_[i + t * d] - 1;                     // 1-based in R
      if (s < 0 || static_cast<size_t>(s) >= d) throw std::runtime_error("bdr_rhs: source index out of range");
      col[pos[i]] = static_cast<size_t>(s); val[pos[i]] = c; ++pos[i];
    }
  }

  size_t size() const { return d; }

  void operator()(const std::vector<double>& x, std::vector<double>& dx, double /* t */) const
  {
    for (size_t i = 0; i < d; ++i) {
      double s = dg[i] * x[i];
      for (size_t k = row[i]; k < row[i + 1]; ++k) s += val[k] * x[col[k]];
      dx[i] = s;
    }
  }

private:
  size_t d;
  std::vector<double> dg;
  std::vector<size_t> row, col;
  std::vector<double> val;
};


// Create the right-hand side once; the external pointer is reused for all segments of a likelihood.
// [[Rcpp::export]]
SEXP bdr_rhs_create(NumericVector dg, IntegerVector S, NumericVector C)
{
  XPtr<bdr_rhs> ptr(new bdr_rhs(dg, S, C), true);
  return ptr;
}

// Evaluate the right-hand side (for testing against the R version).
// [[Rcpp::export]]
NumericVector bdr_rhs_eval(SEXP ptr, NumericVector x)
{
  XPtr<bdr_rhs> rhs(ptr);
  if (static_cast<size_t>(x.size()) != rhs->size()) throw std::runtime_error("bdr_rhs_eval: wrong length of x");
  std::vector<double> xv(x.begin(), x.end()), dx(x.size(), 0.0);
  (*rhs)(xv, dx, 0.0);
  return NumericVector(dx.begin(), dx.end());
}

// Integrate from t0 to t1 with the odeint stepper `stepper` (names as in DDD:
// "odeint::runge_kutta_cash_karp54", "odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_dopri5",
// "odeint::bulirsch_stoer").
// [[Rcpp::export]]
NumericVector bdr_integrate_odeint(SEXP ptr, NumericVector ry, double t0, double t1,
                                   double atol, double rtol, std::string stepper)
{
  XPtr<bdr_rhs> rhs(ptr);
  if (static_cast<size_t>(ry.size()) != rhs->size()) throw std::runtime_error("bdr_integrate_odeint: wrong length of ry");
  std::vector<double> y(ry.begin(), ry.end());
  if (t1 > t0) {
    odeint_helper::integrate(stepper, std::ref(*rhs), y, t0, t1, 0.1 * (t1 - t0), atol, rtol);
  }
  return NumericVector(y.cbegin(), y.cend());
}
