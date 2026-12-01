// This header is taken from the R package DDD (Etienne et al.), file src/odeint_helper.h, GPL (>= 3).
// It dispatches on the name of an odeint stepper, as DDD does.
// [[Rcpp::depends(BH)]]
// [[Rcpp::plugins(cpp14)]]
#include "config.h"
#ifndef ODEINT_HELPER_HPP_INCLUDED
#define ODEINT_HELPER_HPP_INCLUDED


/*

  class MyOde
  {
  private:

  public:
    // x: current state
    // dxdt: result
    // t: current time
    //
    // state_type must match the state_type that was deduced for
    // 'y' in the call ODEINT::integrate (s. below).
    //
    void operator(const state_type& x, state_type& dxdt, double t);
  };


  and export a driver function e.g:


  RcppExport
  SEXP myode(SEXP rpars, SEXP rx, SEXP rt0, SEXP rt1, SEXP rstepper_name)
  {
    BEGIN_RCPP
      auto pars = as<List>(rpars);

      auto x = as<std::vector<double>>(rx);
      auto t0 as<double>(rt0);
      auto t1 as<double>(rt1);
      auto stepper_name = as<std::string>(Stepper);

      auto ode = std::make_unique<MyOde>(pars);
      ODEINT::integrate(stepper_name, std::move(ode), y, t0, t1);

      Rcpp::RObject rcpp_result_gen = y;
      return rcpp_result_gen;
    END_RCPP
  }


*/

// [[Rcpp::depends(BH)]]

#include <memory>
#include <exception>
// Only the parts of Boost.odeint that are used (BDR change; DDD includes <boost/numeric/odeint.hpp>, which also
// pulls in Boost.uBLAS, Boost.Serialization and Boost.MPL: a much heavier compilation and, with GCC 14 and
// -Wall -pedantic, warnings from those headers).
#include <boost/numeric/odeint/stepper/runge_kutta_cash_karp54.hpp>
#include <boost/numeric/odeint/stepper/runge_kutta_fehlberg78.hpp>
#include <boost/numeric/odeint/stepper/runge_kutta_dopri5.hpp>
#include <boost/numeric/odeint/stepper/bulirsch_stoer.hpp>
#include <boost/numeric/odeint/stepper/generation.hpp>
#include <boost/numeric/odeint/stepper/controlled_step_result.hpp>
// BDR change: boost/numeric/odeint/integrate/integrate_adaptive.hpp is NOT included any more; see integrate_adaptive_loop() below.
#include <limits>
#include <stdexcept>


namespace odeint_helper {


#ifndef ODEINT_DEFAULT_STEPPER_NAME
#define ODEINT_DEFAULT_STEPPER_NAME "odeint::runge_kutta_fehlberg78"
#endif


#ifndef ODEINT_DEFAULT_ATOL
#define ODEINT_DEFAULT_ATOL 1E-6
#endif


#ifndef ODEINT_DEFAULT_RTOL
#define ODEINT_DEFAULT_RTOL 1E-6
#endif


  constexpr char default_stepper_name[] = ODEINT_DEFAULT_STEPPER_NAME;
  constexpr double default_atol = ODEINT_DEFAULT_ATOL;
  constexpr double default_rtol = ODEINT_DEFAULT_RTOL;


  // BDR change.  This is the loop of boost::numeric::odeint::integrate_adaptive for a controlled stepper (Boost 1.83,
  // integrate/detail/integrate_adaptive.hpp, the overload for controlled_stepper_tag, without an observer), step for step: the same
  // calls of try_step() with the same arguments, so the numbers that it produces are the same.  The only difference is the error for
  // too many failed step-size trials: Boost builds its message with std::sprintf (in odeint/integrate/max_step_checker.hpp), a call that
  // R CMD check reports in the compiled code of a package ("Found '__sprintf_chk'"); here the same condition (the trial number 501
  // in a row) throws a std::runtime_error with a fixed text.
  template <typename STEPPER, typename SYSTEM, typename STATE>
  inline void integrate_adaptive_loop(STEPPER stepper, SYSTEM system, STATE& state, double t, double t_end, double dt)
  {
    namespace bno = boost::numeric::odeint;
    constexpr int max_trials = 500;
    constexpr double eps = std::numeric_limits<double>::epsilon();
    auto less_with_sign = [](double t1, double t2, double step) { return step > 0 ? (t2 - t1 > eps) : (t1 - t2 > eps); };   // as in odeint/util/detail/less_with_sign.hpp
    while (less_with_sign(t, t_end, dt)) {
      if (less_with_sign(t_end, static_cast<double>(t + dt), dt)) dt = t_end - t;
      bno::controlled_step_result res;
      int trials = 0;
      do {
        res = stepper.try_step(system, state, t, dt);
        if (trials++ >= max_trials) throw std::runtime_error("ODEINT::integrate: max number of iterations exceeded (500): a new step size was not found");
      } while (res == bno::fail);
    }
  }


  template <
    typename ODE,
    typename STATE
  >
  inline void integrate(const std::string& stepper_name, ODE ode, STATE& start_state, double t0, double t1, double dt, double atol, double rtol)
  {
    namespace bno = boost::numeric::odeint;

    if ("odeint::runge_kutta_cash_karp54" == stepper_name) {
      integrate_adaptive_loop(bno::make_controlled<bno::runge_kutta_cash_karp54<STATE>>(atol, rtol), ode, start_state, t0, t1, dt);
    }
    else if ("odeint::runge_kutta_fehlberg78" == stepper_name) {
      integrate_adaptive_loop(bno::make_controlled<bno::runge_kutta_fehlberg78<STATE>>(atol, rtol), ode, start_state, t0, t1, dt);
    }
    else if ("odeint::runge_kutta_dopri5" == stepper_name) {
      integrate_adaptive_loop(bno::make_controlled<bno::runge_kutta_dopri5<STATE>>(atol, rtol), ode, start_state, t0, t1, dt);
    }
    else if ("odeint::bulirsch_stoer" == stepper_name) {
      integrate_adaptive_loop(bno::bulirsch_stoer<STATE>(atol, rtol), ode, start_state, t0, t1, dt);
    }
    else {
      throw std::runtime_error("ODEINT::integrate: unknown stepper");
    }
  }


  template <
    typename ODE,
    typename STATE
  >
  inline void integrate(const std::string& stepper_name, ODE ode, STATE& start_state, double t0, double t1, double dt)
  {
    integrate(stepper_name, ode, start_state, t0, t1, dt, default_atol, default_rtol);
  }


  template <
    typename ODE,
    typename STATE
  >
  inline void integrate(ODE ode, STATE& start_state, double t0, double t1, double dt, double atol, double rtol)
  {
    integrate(default_stepper_name, ode, start_state, t0, t1, dt, atol, rtol);
  }


  template <
    typename ODE,
    typename STATE
  >
  inline void integrate(ODE ode, STATE& start_state, double t0, double t1, double dt)
  {
    integrate(default_stepper_name, ode, start_state, t0, t1, dt);
  }

  
  // for debuging
  template <typename IT>
  inline void printf(IT first, IT last)
  {
    for (; first != last; ++first) {
      Rprintf("%f ", *first);
    }
    Rprintf("\n");
  }
  
}

#endif
