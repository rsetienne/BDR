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
// matrices S and C are built by BDR_rhs_setup() (likelihood) and BDR_cond_rhs_setup() (conditioning),
// and passed as vectors with the column-major layout of matrix(., nrow = d).  Entries with a zero
// coefficient (sources outside the state space, marked by the index d + 1) are dropped here, so the
// right-hand side visits only the nonzero terms and the state vector needs no padding.

#define STRICT_R_HEADERS
#include "config.h"
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <cstddef>
#include "odeint_helper.h"

using namespace Rcpp;

// A right-hand side: the tables version (BDR_rhs) or the direct version (BDR_rhs_direct, below).
class BDR_rhs_base
{
public:
  virtual ~BDR_rhs_base() {}
  virtual size_t size() const = 0;
  virtual void operator()(const std::vector<double>& x, std::vector<double>& dx, double t) const = 0;
};

class BDR_rhs : public BDR_rhs_base
{
public:
  BDR_rhs(const NumericVector& dg_, const IntegerVector& S_, const NumericVector& C_)
  {
    d = static_cast<size_t>(dg_.size());
    if (d == 0 || S_.size() != C_.size() || (static_cast<size_t>(S_.size()) % d) != 0) {
      throw std::runtime_error("BDR_rhs: inconsistent dimensions of dg, S and C");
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
      if (s < 0 || static_cast<size_t>(s) >= d) throw std::runtime_error("BDR_rhs: source index out of range");
      col[pos[i]] = static_cast<size_t>(s); val[pos[i]] = c; ++pos[i];
    }
  }

  size_t size() const override { return d; }

  void operator()(const std::vector<double>& x, std::vector<double>& dx, double /* t */) const override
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



// ---------------------------------------------------------------------------------------------------------------
// THE DIRECT RIGHT-HAND SIDE (new in 1.0.2, option rhs = "direct" of BDR_loglik).
//
// It evaluates the same equation as BDR_rhs, but it does not build or store the tables S and C (one index and one
// coefficient for every state and every term).  The index and the coefficient are computed from the state itself, which
// is described by three small numbers:  state = ((pool * NR + code) * np + pair), with
//   pool  the composition (a0, q) of the L pooled lineages                           (tables of size npool)
//   code  the digits of the tracked entities, in mixed radix (entity 1 fastest)     (tables of size NR)
//   pair  the numbers (n0, n1) of unobserved 0- and 1-species                       (tables of size np)
// Everything that depends on the pool and on the code only is computed once per (pool, code) and not once per state;
// the tracked terms are kept as short lists per code.  The equation is the one of BDR_terms() (R/bdr_terms.R), term by term
// (the comments name the terms of that file), in "scatter" form: every state adds its contribution to the states that it
// feeds.  Memory: the state vector, its derivative and the small tables only.
// ---------------------------------------------------------------------------------------------------------------
class BDR_rhs_direct : public BDR_rhs_base
{
public:
  BDR_rhs_direct(const IntegerVector& rad_, int L_, int nmax_, const NumericVector& pars_, bool species_)
    : L(L_), nmax(nmax_), species(species_)
  {
    if (pars_.size() != 11) throw std::runtime_error("BDR_rhs_direct: pars must have 11 elements");
    lam = pars_[0]; ls0 = pars_[1]; mu = pars_[2]; mus = pars_[3]; eh11 = pars_[4]; ei11 = pars_[5]; K = pars_[6];
    eh01 = pars_[7]; eh00 = pars_[8]; ei01 = pars_[9]; ei00 = pars_[10];
    m = rad_.size();
    rad.assign(rad_.begin(), rad_.end());
    stride.assign(m, 1);
    for (int i = 1; i < m; ++i) stride[i] = stride[i - 1] * static_cast<size_t>(rad[i - 1]);
    NR = 1; for (int i = 0; i < m; ++i) NR *= static_cast<size_t>(rad[i]);
    np = static_cast<size_t>((nmax + 1) * (nmax + 2) / 2);
    // pairs (n0, n1) with n0 + n1 <= nmax: n0 is the row, n1 varies fastest
    pn0.reserve(np); pn1.reserve(np);
    for (int a = 0; a <= nmax; ++a) for (int b = 0; b <= nmax - a; ++b) { pn0.push_back(a); pn1.push_back(b); }
    // the pooled compositions (a0, q): q outer, a0 inner (as BDR_pool_table)
    lkq = L / 2 + 1;
    lk.assign(static_cast<size_t>(L + 1) * lkq, -1);
    for (int qq = 0; qq <= L / 2; ++qq) for (int a = 0; a <= L - 2 * qq; ++a) {
      lk[static_cast<size_t>(a) + static_cast<size_t>(L + 1) * qq] = static_cast<int>(pa0.size());
      pa0.push_back(a); pq.push_back(qq);
    }
    npool = pa0.size();
    d = npool * NR * np;
    // tables per code: counts of the tracked species and the lists of the tracked terms
    Zc.assign(NR, 0); Hpc.assign(NR, 0); Qtc.assign(NR, 0);
    cstart.assign(NR + 1, 0);
    std::vector<int> bit; std::vector<int> ent; std::vector<int> wgt;          // the slots: bit (0, 1, 2 = pending), entity, weight
    for (size_t c = 0; c < NR; ++c) {
      bit.clear(); ent.clear(); wgt.clear();
      int Z = 0, Hp = 0, Qt = 0;
      std::vector<int> dg(m);
      for (int i = 0; i < m; ++i) {
        dg[i] = static_cast<int>((c / stride[i]) % static_cast<size_t>(rad[i]));
        if (rad[i] == 2) {
          bit.push_back(dg[i]); ent.push_back(i); wgt.push_back(1);
          if (dg[i] == 0) ++Z; else ++Hp;
        } else {
          if (dg[i] == 4) {
            bit.push_back(2); bit.push_back(2); ++Qt;
          } else {
            const int b1 = dg[i] % 2, b2 = dg[i] / 2;
            bit.push_back(b1); bit.push_back(b2);
            Z += (b1 == 0) + (b2 == 0); Hp += b1 + b2;
          }
          ent.push_back(i); ent.push_back(i); wgt.push_back(1); wgt.push_back(2);
        }
      }
      Zc[c] = Z; Hpc[c] = Hp; Qtc[c] = Qt;
      const int K_ = static_cast<int>(bit.size());
      // hidden subdivision (bit 0 -> 1) and loss/completion/hybridization of the partner (bit 1 -> 0)
      for (int k = 0; k < K_; ++k) {
        if (bit[k] == 0) cl.push_back({0, c + static_cast<size_t>(wgt[k]) * stride[ent[k]]});
        else if (bit[k] == 1) cl.push_back({1, c - static_cast<size_t>(wgt[k]) * stride[ent[k]]});
      }
      // partners of two tracked lineages hybridize (both bits 1)
      for (int k = 0; k + 1 < K_; ++k) for (int l = k + 1; l < K_; ++l) {
        if (bit[k] == 1 && bit[l] == 1) {
          size_t dst;
          if (ent[k] == ent[l]) dst = c - 3 * stride[ent[k]];                    // (b1, b2) = (1, 1) -> (0, 0)
          else dst = c - static_cast<size_t>(wgt[k]) * stride[ent[k]] - static_cast<size_t>(wgt[l]) * stride[ent[l]];
          cl.push_back({2, dst});
        }
      }
      // completion of a pending pair (digit 4 -> 0)
      for (int i = 0; i < m; ++i) if (rad[i] == 5 && dg[i] == 4) cl.push_back({3, c - 4 * stride[i]});
      cstart[c + 1] = cl.size();
    }
  }

  size_t size() const override { return d; }

  void operator()(const std::vector<double>& x, std::vector<double>& dx, double /* t */) const override
  {
    std::fill(dx.begin(), dx.end(), 0.0);
    double* out = dx.data();
    for (size_t pj = 0; pj < npool; ++pj) {
      const int a0 = pa0[pj], q = pq[pj], hs = L - a0 - 2 * q;
      // the pools that the pooled terms lead to (-1: outside the state space)
      const int pj_am1 = poolidx(a0 - 1, q), pj_ap1 = poolidx(a0 + 1, q), pj_ap2 = poolidx(a0 + 2, q), pj_qm1 = poolidx(a0 + 2, q - 1);
      for (size_t c = 0; c < NR; ++c) {
        const size_t base = (pj * NR + c) * np;
        const int Z = a0 + Zc[c], Hp = hs + Hpc[c], Qt = q + Qtc[c];
        const double visint = ei00 * ch2(Z) + ei01 * Z * (Hp / 2.0 + Qt) + ei11 * (ch2(Hp) / 4.0 + Hp * Qt / 2.0 + ch2(Qt));
        const size_t c0 = cstart[c], c1 = cstart[c + 1];
        for (size_t p = 0; p < np; ++p) {
          const double xs = x[base + p];
          if (xs == 0.0) continue;
          const int n0 = pn0[p], n1 = pn1[p];
          const int s0 = Z + n0, s1 = Hp + Qt + n1;
          const double N = species ? static_cast<double>(s0 + s1) : static_cast<double>(Z + 2 * Hp + 2 * Qt + n0 + 2 * n1);
          const double f = std::max(0.0, 1.0 - N / K);
          const double ls = species ? ls0 : ls0 * f;
          const double lamN = species ? lam * f : lam;
          const double h11 = species ? eh11 * f : eh11, h01 = eh01, h00 = eh00;       // only the 1 x 1 hybridization increases the number of species
          // the total rate of leaving the state (the diagonal)
          const double diag = -(ls * s0 + (mus + lamN) * s1 + mu * (s0 + s1) + h00 * ch2(s0) + h01 * s0 * s1 + h11 * ch2(s1) + visint);
          out[base + p] += diag * xs;
          // ---- unobserved species (n0, n1 change; pool and code stay)
          put(out, base, n0 + (-1), n1 + 1, n0 * ls * xs);                         // subdivision
          put(out, base, n0 + 1, n1 - 1, n1 * mus * xs);                           // loss of a subpopulation
          put(out, base, n0 + 2, n1 - 1, n1 * lamN * xs);                          // completion
          put(out, base, n0 - 1, n1, n0 * mu * xs);                                // extinction
          put(out, base, n0, n1 - 1, n1 * mu * xs);
          put(out, base, n0 - 1, n1, h00 * ch2(n0) * xs);                          // hybridization of two 0-species
          put(out, base, n0 + 1, n1 - 1, h01 * n0 * n1 * xs);                      // 0 x 1
          put(out, base, n0 + 3, n1 - 2, h11 * ch2(n1) * xs);                      // 1 x 1
          // ---- pooled lineages (only with L > 0; the coefficients are zero otherwise)
          if (L > 0) {
            if (pj_am1 >= 0) put(out, dbase(pj_am1, c), n0, n1, 2.0 * ls * a0 * xs);                     // hidden subdivision
            if (pj_ap1 >= 0) {
              const size_t b1 = dbase(pj_ap1, c);
              put(out, b1, n0, n1, mus / 2.0 * hs * xs);                                                 // loss of the hidden partner
              put(out, b1, n0 + 1, n1, lamN * hs * xs);                                                  // completion
              put(out, b1, n0, n1, h01 / 2.0 * n0 * hs * xs);                                            // partner x unobserved 0-species
              put(out, b1, n0 + 2, n1 - 1, h11 / 2.0 * n1 * hs * xs);                                    // partner x unobserved 1-species
            }
            if (pj_ap2 >= 0) put(out, dbase(pj_ap2, c), n0 + 1, n1, h11 / 4.0 * ch2(hs) * xs);           // partner x partner (pooled)
            if (pj_qm1 >= 0) put(out, dbase(pj_qm1, c), n0, n1, lamN * q * xs);                          // completion of a pending pooled pair
          }
          // ---- tracked lineages
          for (size_t t = c0; t < c1; ++t) {
            const size_t dc = cl[t].dst;
            switch (cl[t].kind) {
              case 0:                                                                                      // hidden subdivision
                put(out, dbase(pj, dc), n0, n1, 2.0 * ls * xs);
                break;
              case 1: {                                                                                    // the partner of a tracked lineage
                const size_t b0 = dbase(pj, dc);
                put(out, b0, n0, n1, mus / 2.0 * xs);                                                      // loss
                put(out, b0, n0 + 1, n1, lamN * xs);                                                       // completion
                put(out, b0, n0, n1, h01 / 2.0 * n0 * xs);                                                 // x unobserved 0-species
                put(out, b0, n0 + 2, n1 - 1, h11 / 2.0 * n1 * xs);                                         // x unobserved 1-species
                if (L > 0 && pj_ap1 >= 0) put(out, dbase(pj_ap1, dc), n0 + 1, n1, h11 / 4.0 * hs * xs);   // x pooled partner
                break;
              }
              case 2:                                                                                      // partners of two tracked lineages
                put(out, dbase(pj, dc), n0 + 1, n1, h11 / 4.0 * xs);
                break;
              default:                                                                                     // completion of a pending pair
                put(out, dbase(pj, dc), n0, n1, lamN * xs);
            }
          }
        }
      }
    }
  }

private:
  struct CT { int kind; size_t dst; };
  static double ch2(double v) { return v * (v - 1.0) / 2.0; }
  int poolidx(int a, int qq) const {
    if (a < 0 || qq < 0 || a + 2 * qq > L) return -1;
    return lk[static_cast<size_t>(a) + static_cast<size_t>(L + 1) * qq];
  }
  size_t dbase(size_t pj, size_t c) const { return (pj * NR + c) * np; }
  size_t dbase(int pj, size_t c) const { return (static_cast<size_t>(pj) * NR + c) * np; }
  // add `val` to the state (n0, n1) of the block that starts at `base` (nothing if the coefficient is zero or the
  // destination has negative counts or more than nmax unobserved species: the mass leaves the state space, as in the tables)
  inline void put(double* out, size_t base, int a, int b, double val) const {
    if (!(val > 0.0) || a < 0 || b < 0 || a + b > nmax) return;
    out[base + static_cast<size_t>(a) * (nmax + 1) - static_cast<size_t>(a) * (a - 1) / 2 + b] += val;
  }

  int L, nmax, m, lkq;
  bool species;
  double lam, ls0, mu, mus, eh11, ei11, K, eh01, eh00, ei01, ei00;
  size_t NR, np, npool, d;
  std::vector<int> rad; std::vector<size_t> stride;
  std::vector<int> pn0, pn1, pa0, pq, lk;
  std::vector<int> Zc, Hpc, Qtc;
  std::vector<size_t> cstart; std::vector<CT> cl;
};


// ---------------------------------------------------------------------------------------------------------------
// THE NODE STEP, DIRECT (new in 1.0.2, rhs = "direct").  The step of BDR_event() (R/bdr_events.R) without vectors of the length of the
// state space in R.  R describes the event for every CODE of the tracked entities (a table of the length NR of the number of
// configurations): which rate it uses (`kind`), the factor of the weight (`fac`), the code of the entities after the event
// (`code2`), and the changes of the pooled composition (`da0`, `dq`) and of the number of unobserved 0-species (`dn0`).  This function
// expands that description to all states (pool, code, pair): it computes the weight of every state, from the number N of the
// state (subpopulations or species), and adds Q * weight to the destination state.  The numbers kind: 1 subdivision, 2-4
// hybridization of two 0-species, a 0- and a 1-species, two 1-species, 5-7 the same for introgression.
// ---------------------------------------------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector BDR_event_apply(NumericVector Q, int NR, int L, int L2, int NR2, int nmax, NumericVector pars, bool species,
                              IntegerVector Zc, IntegerVector Hpc, IntegerVector Qtc, IntegerVector kind, NumericVector fac,
                              IntegerVector code2, IntegerVector da0, IntegerVector dq, IntegerVector dn0)
{
  if (pars.size() != 11) throw std::runtime_error("BDR_event_apply: pars must have 11 elements");
  const double ls0 = pars[1], eh11 = pars[4], ei11 = pars[5], K = pars[6], eh01 = pars[7], eh00 = pars[8], ei01 = pars[9],
               ei00 = pars[10];
  const size_t np = static_cast<size_t>((nmax + 1) * (nmax + 2) / 2);
  auto make_pool = [](int Lx, std::vector<int>& a0v, std::vector<int>& qv, std::vector<int>& lk) {
    lk.assign(static_cast<size_t>(Lx + 1) * (Lx / 2 + 1), -1);
    for (int qq = 0; qq <= Lx / 2; ++qq) for (int a = 0; a <= Lx - 2 * qq; ++a) {
      lk[static_cast<size_t>(a) + static_cast<size_t>(Lx + 1) * qq] = static_cast<int>(a0v.size());
      a0v.push_back(a); qv.push_back(qq);
    }
  };
  std::vector<int> pa0, pq, lk1, pa02, pq2, lk2;
  make_pool(L, pa0, pq, lk1); make_pool(L2, pa02, pq2, lk2);
  const size_t npool = pa0.size(), npool2 = pa02.size();
  if (static_cast<size_t>(Q.size()) != npool * static_cast<size_t>(NR) * np) throw std::runtime_error("BDR_event_apply: wrong length of Q");
  NumericVector out(npool2 * static_cast<size_t>(NR2) * np);            // zero
  double* o = out.begin();
  for (size_t pj = 0; pj < npool; ++pj) {
    const int a0 = pa0[pj], q = pq[pj], hs = L - a0 - 2 * q;
    for (int c = 0; c < NR; ++c) {
      const double fc = fac[c];
      if (!(fc > 0.0)) continue;
      const int kd = kind[c];
      // the pool after the event (-1: outside)
      const int a0n = a0 + da0[c], qn = q + dq[c];
      if (a0n < 0 || qn < 0 || a0n + 2 * qn > L2) continue;
      const size_t pj2 = static_cast<size_t>(lk2[static_cast<size_t>(a0n) + static_cast<size_t>(L2 + 1) * qn]);
      const size_t dbase = (pj2 * static_cast<size_t>(NR2) + static_cast<size_t>(code2[c])) * np;
      const size_t base = (pj * static_cast<size_t>(NR) + static_cast<size_t>(c)) * np;
      const int Z = a0 + Zc[c], Hp = hs + Hpc[c], Qt = q + Qtc[c];
      const int dn = dn0[c];
      size_t p = 0;
      for (int n0 = 0; n0 <= nmax; ++n0) for (int n1 = 0; n1 <= nmax - n0; ++n1, ++p) {
        const double qs = Q[base + p];
        if (qs == 0.0) continue;
        const double N = species ? static_cast<double>(Z + n0 + Hp + Qt + n1) : static_cast<double>(Z + 2 * Hp + 2 * Qt + n0 + 2 * n1);
        const double f = std::max(0.0, 1.0 - N / K);
        double rate;
        switch (kd) {
          case 1: rate = species ? ls0 : ls0 * f; break;
          case 2: rate = eh00; break;                                   // constants: they do not increase the number of species
          case 3: rate = eh01; break;
          case 4: rate = species ? eh11 * f : eh11; break;
          case 5: rate = ei00; break;
          case 6: rate = ei01; break;
          default: rate = ei11;
        }
        const double val = qs * rate * fc;
        if (!(val > 0.0) || !std::isfinite(val)) continue;
        const int a = n0 + dn;
        if (a < 0 || a + n1 > nmax) continue;
        o[dbase + static_cast<size_t>(a) * (nmax + 1) - static_cast<size_t>(a) * (a - 1) / 2 + n1] += val;
      }
    }
  }
  return out;
}

// Create the right-hand side once; the external pointer is reused for all segments of a likelihood.
// [[Rcpp::export]]
SEXP BDR_rhs_create(NumericVector dg, IntegerVector S, NumericVector C)
{
  XPtr<BDR_rhs_base> ptr(new BDR_rhs(dg, S, C), true);
  return ptr;
}

// The direct right-hand side (no tables): the entities with radices `rad` (2: single lineage, 5: pair), L pooled lineages,
// at most nmax unobserved species, the 11 parameters, and the type of diversity dependence (species = TRUE).
// [[Rcpp::export]]
SEXP BDR_rhs_direct_create(IntegerVector rad, int L, int nmax, NumericVector pars, bool species)
{
  XPtr<BDR_rhs_base> ptr(new BDR_rhs_direct(rad, L, nmax, pars, species), true);
  return ptr;
}

// Evaluate the right-hand side (for testing against the R version).
// [[Rcpp::export]]
NumericVector BDR_rhs_eval(SEXP ptr, NumericVector x)
{
  XPtr<BDR_rhs_base> rhs(ptr);
  if (static_cast<size_t>(x.size()) != rhs->size()) throw std::runtime_error("BDR_rhs_eval: wrong length of x");
  std::vector<double> xv(x.begin(), x.end()), dx(x.size(), 0.0);
  (*rhs)(xv, dx, 0.0);
  return NumericVector(dx.begin(), dx.end());
}

// Integrate from t0 to t1 with the odeint stepper `stepper` (names as in DDD:
// "odeint::runge_kutta_cash_karp54", "odeint::runge_kutta_fehlberg78", "odeint::runge_kutta_dopri5",
// "odeint::bulirsch_stoer").
// [[Rcpp::export]]
NumericVector BDR_integrate_odeint(SEXP ptr, NumericVector ry, double t0, double t1,
                                   double atol, double rtol, std::string stepper)
{
  XPtr<BDR_rhs_base> rhs(ptr);
  if (static_cast<size_t>(ry.size()) != rhs->size()) throw std::runtime_error("BDR_integrate_odeint: wrong length of ry");
  std::vector<double> y(ry.begin(), ry.end());
  if (t1 > t0) {
    odeint_helper::integrate(stepper, std::ref(*rhs), y, t0, t1, 0.1 * (t1 - t0), atol, rtol);
  }
  return NumericVector(y.cbegin(), y.cend());
}
