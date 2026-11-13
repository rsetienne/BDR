// bdr_odeint.cpp
//
// Solution of the ODE system of the BDR model: a functor with the right-hand side, and two ways to propagate the state over
// a time interval:
//   * the solvers of Boost.odeint, in the style of DDD (src/dd_integrate_odeint.cpp): a driver that integrates the
//     right-hand side with an odeint stepper chosen by name (BDR_integrate_odeint);
//   * uniformization (new in 1.0.16, BDR_integrate_unif; see the comment there), which is the default of the package.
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
// Both also give two numbers of the matrix A of the equation dx/dt = A x that the uniformization needs:
//   max_rate()    the largest rate of leaving a state, max_i (-A[i, i])
//   max_colsum()  an upper bound of the largest column sum of A, max_j sum_i A[i, j] (it can be positive: a hidden subdivision
//                 of an observed lineage has the coefficient 2 lambda_s, because either of the two new subpopulations can be the
//                 observed one, against lambda_s in the rate of leaving the state)
class BDR_rhs_base
{
public:
  virtual ~BDR_rhs_base() {}
  virtual size_t size() const = 0;
  virtual void operator()(const std::vector<double>& x, std::vector<double>& dx, double t) const = 0;
  virtual double max_rate() const = 0;
  virtual double max_colsum() const = 0;
};

// The number of evaluations of a right-hand side since the last reset (for tests and for timing; see BDR_rhs_counter).
static double bdr_rhs_evaluations = 0.0;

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
    std::vector<double> csum(dg);                           // column sums of A: the diagonal plus the terms that leave the state
    for (size_t t = 0; t < nt; ++t) for (size_t i = 0; i < d; ++i) {
      const double c = C_[i + t * d];
      if (c == 0.0) continue;
      const int s = S_[i + t * d] - 1;                     // 1-based in R
      if (s < 0 || static_cast<size_t>(s) >= d) throw std::runtime_error("BDR_rhs: source index out of range");
      col[pos[i]] = s; val[pos[i]] = c; ++pos[i];          // the index is an int (4 bytes; 8 bytes up to version 1.0.15)
      csum[static_cast<size_t>(s)] += c;
    }
    mrate = 0.0; mcol = csum[0];
    for (size_t i = 0; i < d; ++i) { mrate = std::max(mrate, -dg[i]); mcol = std::max(mcol, csum[i]); }
  }

  size_t size() const override { return d; }
  double max_rate() const override { return mrate; }
  double max_colsum() const override { return mcol; }

  void operator()(const std::vector<double>& x, std::vector<double>& dx, double /* t */) const override
  {
    bdr_rhs_evaluations += 1.0;
    for (size_t i = 0; i < d; ++i) {
      double s = dg[i] * x[i];
      for (size_t k = row[i]; k < row[i + 1]; ++k) s += val[k] * x[static_cast<size_t>(col[k])];
      dx[i] = s;
    }
  }

private:
  size_t d;
  double mrate, mcol;
  std::vector<double> dg;
  std::vector<size_t> row;
  std::vector<int> col;
  std::vector<double> val;
};



// ---------------------------------------------------------------------------------------------------------------
// THE DIRECT RIGHT-HAND SIDE (option rhs = "direct" of BDR_loglik; new in 1.0.2, rewritten in 1.0.16).
//
// It evaluates the same equation as BDR_rhs, but it does not build or store the tables S and C (one index and one
// coefficient for every state and every term).  A state is described by three small numbers:
//     state = ((pool * NR + code) * np + pair), with
//   pool  the composition (a0, q) of the L pooled lineages                           (npool compositions)
//   code  the digits of the tracked entities, in mixed radix (entity 1 fastest)     (NR codes)
//   pair  the numbers (n0, n1) of unobserved 0- and 1-species, n0 + n1 <= nmax       (np pairs; n0 is the row, n1 runs fastest)
// The np states with the same pool and code are a BLOCK; they are next to each other in the state vector.  The equation is
// the one of BDR_terms() (R/bdr_terms.R), term by term, in "scatter" form: every state adds its contribution to the states that
// it feeds.
//
// HOW IT IS FAST (1.0.16).  Every term of the equation moves a whole block to a block (the same block for the unobserved
// species; another pool or another code for the observed lineages), with a fixed shift of (n0, n1) and with a coefficient
// that is the product of a number of the block (how many lineages can have the event) and a number that depends on the
// pair (n0, n1) and, through the diversity dependence, on the number of observed subpopulations or species of the block.
// So
//   * the numbers that depend on the pair are computed once, as short arrays of np elements ("profiles").  The observed
//     lineages of a block are Z lone lineages, Hp lineages with a hidden partner and Qt pending pairs, and Z + Hp + 2 Qt is
//     the number of observed lineages, the same for all blocks; the blocks with the same (Hp, Qt) are a CLASS and share
//     their profiles.  There are few classes (at most a few hundred), so the profiles are small (they stay in the cache of
//     the processor) whereas the tables of rhs = "tables" have an entry for every state and every term;
//   * a shift of (n0, n1) moves a row of the triangle of pairs (fixed n0, consecutive n1) to consecutive states, so that every
//     term is a few loops over consecutive elements, without a test and without an index per element;
//   * a block that is zero everywhere is skipped (the state vector is zero in most blocks just after the root and after
//     a node).
// Memory: the state vector, its derivative and the small tables only.
// ---------------------------------------------------------------------------------------------------------------
class BDR_rhs_direct : public BDR_rhs_base
{
public:
  BDR_rhs_direct(const IntegerVector& rad_, int L_, int nmax_, const NumericVector& pars_, bool species_)
    : L(L_), nmax(nmax_), species(species_)
  {
    if (pars_.size() != 11) throw std::runtime_error("BDR_rhs_direct: pars must have 11 elements");
    if (L < 0 || nmax < 0) throw std::runtime_error("BDR_rhs_direct: L and nmax must not be negative");
    const double lam = pars_[0], ls0 = pars_[1], mu = pars_[2], mus = pars_[3], eh11 = pars_[4], ei11 = pars_[5], K = pars_[6],
                 eh01 = pars_[7], eh00 = pars_[8], ei01 = pars_[9], ei00 = pars_[10];
    m = rad_.size();
    rad.assign(rad_.begin(), rad_.end());
    stride.assign(m, 1);
    for (int i = 1; i < m; ++i) stride[i] = stride[i - 1] * static_cast<size_t>(rad[i - 1]);
    NR = 1; for (int i = 0; i < m; ++i) NR *= static_cast<size_t>(rad[i]);
    np = static_cast<size_t>(nmax + 1) * static_cast<size_t>(nmax + 2) / 2;
    // pairs (n0, n1) with n0 + n1 <= nmax: n0 is the row, n1 varies fastest; rs[n0] is the first pair of row n0
    std::vector<double> pn0, pn1;
    pn0.reserve(np); pn1.reserve(np); rs.assign(static_cast<size_t>(nmax) + 2, 0);
    for (int a = 0; a <= nmax; ++a) {
      rs[a] = static_cast<int>(pn0.size());
      for (int b = 0; b <= nmax - a; ++b) { pn0.push_back(a); pn1.push_back(b); }
    }
    rs[nmax + 1] = static_cast<int>(np);
    // the pooled compositions (a0, q): q outer, a0 inner (as BDR_pool_table)
    lk.assign(static_cast<size_t>(L + 1) * static_cast<size_t>(L / 2 + 1), -1);
    for (int qq = 0; qq <= L / 2; ++qq) for (int a = 0; a <= L - 2 * qq; ++a) {
      lk[static_cast<size_t>(a) + static_cast<size_t>(L + 1) * qq] = static_cast<int>(pa0.size());
      pa0.push_back(a); pq.push_back(qq);
    }
    npool = pa0.size();
    d = npool * NR * np;
    // tables per code: counts of the tracked species and the lists of the tracked terms
    Zc.assign(NR, 0); Hpc.assign(NR, 0); Qtc.assign(NR, 0);
    cstart.assign(NR + 1, 0);
    kobs = L;                                                                  // the number of observed lineages
    for (int i = 0; i < m; ++i) kobs += (rad[i] == 2) ? 1 : 2;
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

    // ---- the shifts of (n0, n1): for every row n0 of the source the consecutive pairs that have a destination
    segs_m1p1 = make_segs(-1, 1); segs_p1m1 = make_segs(1, -1); segs_p2m1 = make_segs(2, -1); segs_m10 = make_segs(-1, 0);
    segs_0m1 = make_segs(0, -1); segs_p3m2 = make_segs(3, -2); segs_p10 = make_segs(1, 0);

    // ---- the profiles.  The ones that do not depend on the diversity dependence are stored once; the ones that do are
    // stored for every number of observed subpopulations (dd_type "population": kobs + Hp) or species ("species":
    // kobs - Qt); the diagonal is stored for every class (Hp, Qt).
    auto ch2 = [](double v) { return v * (v - 1.0) / 2.0; };
    auto newprof = [this]() { const size_t o = store.size(); store.resize(o + np, 0.0); return o; };
    // (the offsets are taken first and the values written afterwards, because store grows)
    const size_t o_s2 = newprof(), o_s4 = newprof(), o_s5 = newprof(), o_gA = newprof();
    for (size_t p = 0; p < np; ++p) {
      const double n0 = pn0[p], n1 = pn1[p];
      store[o_s2 + p] = n1 * mus + eh01 * n0 * n1;          // loss of a subpopulation; hybridization 0 x 1         -> (n0 + 1, n1 - 1)
      store[o_s4 + p] = n0 * mu + eh00 * ch2(n0);           // extinction of a 0-species; hybridization 0 x 0       -> (n0 - 1, n1)
      store[o_s5 + p] = n1 * mu;                            // extinction of a 1-species                            -> (n0, n1 - 1)
      store[o_gA + p] = mus / 2.0 + eh01 / 2.0 * n0;        // the hidden partner is lost, or hybridizes with an unobserved 0-species
    }
    // the profiles that depend on f(N) = max(0, 1 - N / K): one set for every number Nobs of observed subpopulations or species
    const int nNobs = species ? (kobs / 2 + 1) : (kobs + 1);
    std::vector<size_t> o_s1(nNobs), o_s3(nNobs), o_s6(nNobs), o_gls(nNobs), o_glam(nNobs), o_gh1(nNobs), o_gh2(nNobs);
    std::vector<char> have(nNobs, 0);
    // the classes that occur
    nclH = static_cast<size_t>(kobs) + 1;
    clsidx.assign(nclH * static_cast<size_t>(kobs / 2 + 1), -1);
    mrate = 0.0; mcol = 0.0;
    for (size_t pj = 0; pj < npool; ++pj) for (size_t c = 0; c < NR; ++c) {
      const int Hp = (L - pa0[pj] - 2 * pq[pj]) + Hpc[c], Qt = pq[pj] + Qtc[c], Z = pa0[pj] + Zc[c];
      const size_t ci = static_cast<size_t>(Hp) + nclH * static_cast<size_t>(Qt);
      if (clsidx[ci] >= 0) continue;
      const int key = species ? Qt : Hp;                                        // Nobs = kobs - Qt (species) or kobs + Hp (population)
      const double Nobs = species ? static_cast<double>(kobs - Qt) : static_cast<double>(kobs + Hp);
      if (!have[key]) {
        have[key] = 1;
        o_s1[key] = newprof(); o_s3[key] = newprof(); o_s6[key] = newprof(); o_gls[key] = newprof(); o_glam[key] = newprof();
        o_gh1[key] = newprof(); o_gh2[key] = newprof();
        for (size_t p = 0; p < np; ++p) {
          const double n0 = pn0[p], n1 = pn1[p];
          const double N = Nobs + (species ? n0 + n1 : n0 + 2.0 * n1);
          const double f = std::max(0.0, 1.0 - N / K);
          const double ls = species ? ls0 : ls0 * f, lamN = species ? lam * f : lam, h11 = species ? eh11 * f : eh11;
          store[o_s1[key] + p] = n0 * ls;                   // subdivision of an unobserved 0-species                -> (n0 - 1, n1 + 1)
          store[o_s3[key] + p] = n1 * lamN;                 // completion of an unobserved 1-species                 -> (n0 + 2, n1 - 1)
          store[o_s6[key] + p] = h11 * ch2(n1);             // hybridization of two unobserved 1-species             -> (n0 + 3, n1 - 2)
          store[o_gls[key] + p] = 2.0 * ls;                 // hidden subdivision of an observed lone lineage
          store[o_glam[key] + p] = lamN;                    // completion (of a lineage with a hidden partner, or of a pending pair)
          store[o_gh1[key] + p] = h11 / 2.0 * n1;           // the hidden partner hybridizes with an unobserved 1-species
          store[o_gh2[key] + p] = h11 / 4.0;                // two hidden partners hybridize
        }
      }
      // the diagonal of the class: minus the total rate of leaving the state
      const size_t o_dg = newprof();
      const double H1 = Hp + Qt;
      const double visint = ei00 * ch2(Z) + ei01 * Z * (Hp / 2.0 + Qt) + ei11 * (ch2(Hp) / 4.0 + Hp * Qt / 2.0 + ch2(Qt));
      for (size_t p = 0; p < np; ++p) {
        const double n0 = pn0[p], n1 = pn1[p];
        const double N = Nobs + (species ? n0 + n1 : n0 + 2.0 * n1);
        const double f = std::max(0.0, 1.0 - N / K);
        const double ls = species ? ls0 : ls0 * f, lamN = species ? lam * f : lam, h11 = species ? eh11 * f : eh11;
        const double s0 = Z + n0, s1 = H1 + n1;
        const double dgv = -(ls * s0 + (mus + lamN) * s1 + mu * (s0 + s1) + eh00 * ch2(s0) + eh01 * s0 * s1 + h11 * ch2(s1) + visint);
        store[o_dg + p] = dgv;
        mrate = std::max(mrate, -dgv);
      }
      // an upper bound of the column sums of the class (see max_colsum() of the base class): the terms that leave a state add
      // up to the rate of leaving it, except for the hidden subdivision of the Z observed lone lineages (2 lambda_s against
      // lambda_s), and except for the events that have no term because they end the history (the loss of an observed
      // subpopulation, the extinction and the hybridization of an observed lineage, the introgressions between observed
      // lineages).  The bound is the value for n0 = n1 = 0 without the hybridization of two 1-species (which only lowers it).
      const double f0 = std::max(0.0, 1.0 - Nobs / K);
      const double bound = (species ? ls0 : ls0 * f0) * Z - mus / 2.0 * Hp - mus * Qt - mu * (Z + H1) - eh00 * ch2(Z) - eh01 * Z * H1 - visint;
      mcol = std::max(mcol, bound);
      clsidx[ci] = static_cast<int>(cls.size());
      cls.push_back({o_dg, o_s1[key], o_s2, o_s3[key], o_s4, o_s5, o_s6[key], o_gA, o_gls[key], o_glam[key], o_gh1[key], o_gh2[key]});
    }
    work.assign(5 * np, 0.0);
  }

  size_t size() const override { return d; }
  double max_rate() const override { return mrate; }
  double max_colsum() const override { return mcol; }

  void operator()(const std::vector<double>& x, std::vector<double>& dx, double /* t */) const override
  {
    bdr_rhs_evaluations += 1.0;
    std::fill(dx.begin(), dx.end(), 0.0);
    const double* xin = x.data();
    double* out = dx.data();
    const double* st = store.data();
    // the products of the block with the profiles of the observed lineages (used by several terms)
    double* tA = work.data(); double* tls = tA + np; double* tlam = tls + np; double* th1 = tlam + np; double* th2 = th1 + np;
    const size_t n = np;
    for (size_t pj = 0; pj < npool; ++pj) {
      const int a0 = pa0[pj], q = pq[pj], hs = L - a0 - 2 * q;
      // the pools that the pooled terms lead to (-1: outside the state space)
      const int pj_am1 = poolidx(a0 - 1, q), pj_ap1 = poolidx(a0 + 1, q), pj_ap2 = poolidx(a0 + 2, q), pj_qm1 = poolidx(a0 + 2, q - 1);
      for (size_t c = 0; c < NR; ++c) {
        const size_t base = (pj * NR + c) * n;
        const double* xb = xin + base;
        bool any = false;
        for (size_t p = 0; p < n; ++p) if (xb[p] != 0.0) { any = true; break; }
        if (!any) continue;
        const Cls& T = cls[static_cast<size_t>(clsidx[static_cast<size_t>(hs + Hpc[c]) + nclH * static_cast<size_t>(q + Qtc[c])])];
        double* yb = out + base;
        // ---- the diagonal and the unobserved species (n0, n1 change; pool and code stay)
        { const double* g = st + T.dg; for (size_t p = 0; p < n; ++p) yb[p] += g[p] * xb[p]; }
        shift_mul(segs_m1p1, st + T.s1, xb, yb);                               // subdivision
        shift_mul(segs_p1m1, st + T.s2, xb, yb);                               // loss of a subpopulation; hybridization 0 x 1
        shift_mul(segs_p2m1, st + T.s3, xb, yb);                               // completion
        shift_mul(segs_m10, st + T.s4, xb, yb);                                // extinction of a 0-species; hybridization 0 x 0
        shift_mul(segs_0m1, st + T.s5, xb, yb);                                // extinction of a 1-species
        shift_mul(segs_p3m2, st + T.s6, xb, yb);                               // hybridization 1 x 1
        const size_t c0 = cstart[c], c1 = cstart[c + 1];
        if (L == 0 && c0 == c1) continue;                                      // no observed lineage can have an event
        // ---- the products for the observed lineages
        {
          const double* gA = st + T.gA; const double* gls = st + T.gls; const double* glam = st + T.glam;
          const double* gh1 = st + T.gh1; const double* gh2 = st + T.gh2;
          for (size_t p = 0; p < n; ++p) {
            const double xs = xb[p];
            tA[p] = gA[p] * xs; tls[p] = gls[p] * xs; tlam[p] = glam[p] * xs; th1[p] = gh1[p] * xs; th2[p] = gh2[p] * xs;
          }
        }
        // ---- pooled lineages
        if (L > 0) {
          if (pj_am1 >= 0 && a0 > 0) add_fac(tls, static_cast<double>(a0), out + dbase(pj_am1, c));           // hidden subdivision
          if (pj_ap1 >= 0 && hs > 0) {
            double* y1 = out + dbase(pj_ap1, c);
            add_fac(tA, static_cast<double>(hs), y1);                                                          // loss of the hidden partner; partner x unobserved 0-species
            shift_fac(segs_p10, tlam, static_cast<double>(hs), y1);                                            // completion
            shift_fac(segs_p2m1, th1, static_cast<double>(hs), y1);                                            // partner x unobserved 1-species
          }
          if (pj_ap2 >= 0 && hs > 1) shift_fac(segs_p10, th2, hs * (hs - 1.0) / 2.0, out + dbase(pj_ap2, c)); // partner x partner (pooled)
          if (pj_qm1 >= 0 && q > 0) add_fac(tlam, static_cast<double>(q), out + dbase(pj_qm1, c));            // completion of a pending pooled pair
        }
        // ---- tracked lineages
        for (size_t t = c0; t < c1; ++t) {
          const size_t dc = cl[t].dst;
          double* yd = out + dbase(pj, dc);
          switch (cl[t].kind) {
            case 0:                                                                                      // hidden subdivision
              add_one(tls, yd);
              break;
            case 1:                                                                                      // the partner of a tracked lineage
              add_one(tA, yd);                                                                           // loss; x unobserved 0-species
              shift_one(segs_p10, tlam, yd);                                                             // completion
              shift_one(segs_p2m1, th1, yd);                                                             // x unobserved 1-species
              if (L > 0 && pj_ap1 >= 0 && hs > 0) shift_fac(segs_p10, th2, static_cast<double>(hs), out + dbase(pj_ap1, dc));   // x pooled partner
              break;
            case 2:                                                                                      // partners of two tracked lineages
              shift_one(segs_p10, th2, yd);
              break;
            default:                                                                                     // completion of a pending pair
              add_one(tlam, yd);
          }
        }
      }
    }
  }

private:
  struct CT { int kind; size_t dst; };
  struct Seg { int src, dst, len; };                     // `len` consecutive pairs from `src` go to the pairs from `dst`
  struct Cls { size_t dg, s1, s2, s3, s4, s5, s6, gA, gls, glam, gh1, gh2; };      // offsets of the profiles in `store`

  // the consecutive pairs of every row n0 that the shift (a, b) of (n0, n1) keeps inside the triangle n0 + n1 <= nmax
  std::vector<Seg> make_segs(int a, int b) const {
    std::vector<Seg> sg;
    for (int n0 = 0; n0 <= nmax; ++n0) {
      const int m0 = n0 + a;
      if (m0 < 0 || m0 > nmax) continue;
      const int lo = std::max(0, -b), hi = std::min(nmax - n0, nmax - m0 - b);
      if (hi < lo) continue;
      sg.push_back({rs[n0] + lo, rs[m0] + lo + b, hi - lo + 1});
    }
    return sg;
  }
  int poolidx(int a, int qq) const {
    if (a < 0 || qq < 0 || a + 2 * qq > L) return -1;
    return lk[static_cast<size_t>(a) + static_cast<size_t>(L + 1) * qq];
  }
  size_t dbase(size_t pj, size_t c) const { return (pj * NR + c) * np; }
  size_t dbase(int pj, size_t c) const { return (static_cast<size_t>(pj) * NR + c) * np; }
  // y[shifted pair] += coefficient[pair] * x[pair]
  static inline void shift_mul(const std::vector<Seg>& sg, const double* cf, const double* xb, double* yb) {
    for (const Seg& s : sg) {
      const double* c = cf + s.src; const double* xs = xb + s.src; double* yd = yb + s.dst;
      for (int i = 0; i < s.len; ++i) yd[i] += c[i] * xs[i];
    }
  }
  // y[shifted pair] += fac * t[pair]   and   y[shifted pair] += t[pair]
  static inline void shift_fac(const std::vector<Seg>& sg, const double* tv, double fac, double* yb) {
    for (const Seg& s : sg) {
      const double* ts = tv + s.src; double* yd = yb + s.dst;
      for (int i = 0; i < s.len; ++i) yd[i] += fac * ts[i];
    }
  }
  static inline void shift_one(const std::vector<Seg>& sg, const double* tv, double* yb) {
    for (const Seg& s : sg) {
      const double* ts = tv + s.src; double* yd = yb + s.dst;
      for (int i = 0; i < s.len; ++i) yd[i] += ts[i];
    }
  }
  // the same without a shift: the whole block
  inline void add_fac(const double* tv, double fac, double* yb) const { for (size_t p = 0; p < np; ++p) yb[p] += fac * tv[p]; }
  inline void add_one(const double* tv, double* yb) const { for (size_t p = 0; p < np; ++p) yb[p] += tv[p]; }

  int L, nmax, m, kobs;
  bool species;
  double mrate, mcol;
  size_t NR, np, npool, d, nclH;
  std::vector<int> rad; std::vector<size_t> stride;
  std::vector<int> rs, pa0, pq, lk;
  std::vector<int> Zc, Hpc, Qtc;
  std::vector<size_t> cstart; std::vector<CT> cl;
  std::vector<Seg> segs_m1p1, segs_p1m1, segs_p2m1, segs_m10, segs_0m1, segs_p3m2, segs_p10;
  std::vector<int> clsidx; std::vector<Cls> cls;
  std::vector<double> store;                             // all profiles
  mutable std::vector<double> work;                      // the products of one block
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

// The number of states, the largest rate of leaving a state and the bound of the column sums of a right-hand side (for tests).
// [[Rcpp::export]]
NumericVector BDR_rhs_info(SEXP ptr)
{
  XPtr<BDR_rhs_base> rhs(ptr);
  return NumericVector::create(_["d"] = static_cast<double>(rhs->size()), _["max_rate"] = rhs->max_rate(), _["max_colsum"] = rhs->max_colsum());
}

// The number of evaluations of a right-hand side since the last reset; reset = true sets the counter to zero (for tests and timing).
// [[Rcpp::export]]
double BDR_rhs_counter(bool reset = false)
{
  const double n = bdr_rhs_evaluations;
  if (reset) bdr_rhs_evaluations = 0.0;
  return n;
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


// ---------------------------------------------------------------------------------------------------------------
// UNIFORMIZATION (new in 1.0.16, methode = "uniformization", the default).
//
// The equation between two nodes is dx/dt = A x with a constant matrix A.  All entries of A outside the diagonal are rates
// (not negative) and the diagonal holds minus the rates of leaving a state.  Let Lambda be the largest rate of leaving a state
// and P = I + A / Lambda; P has no negative entry.  Then A = Lambda (P - I) and the solution after a time dt is
//
//     x(dt) = exp(A dt) x(0) = sum_{k = 0, 1, 2, ...} w_k P^k x(0),      w_k = exp(-Lambda dt) (Lambda dt)^k / k!
//
// (w_k is the probability of k events of a Poisson process with rate Lambda in the time dt; for a Markov chain P^k x(0) is the
// state after k of those events, hence the name).  The sum is computed term by term: v_0 = x(0), v_k = v_{k-1} + A v_{k-1} /
// Lambda, so one evaluation of the right-hand side per term.  All numbers that are added are positive or zero, so there is no
// loss of digits by cancellation, and no step size has to be found.  The number of terms is about Lambda dt plus a few times
// its square root.
//
// WHERE THE SUM STOPS.  The sum of the elements of P^k x(0) can grow by at most a factor rho = 1 + (largest column sum of A) /
// Lambda per term (see max_colsum()), and w_{j+1} / w_j = Lambda dt / (j + 1).  After term k the rest of the sum is therefore at
// most   sum(v_k) w_{k+1} rho / (1 - r),   r = Lambda dt rho / (k + 2),   once r < 1.  The sum stops when this bound is below
// eps times the sum so far: eps is the relative error of the sum of the elements of the result that is allowed (the package
// passes the relative tolerance of the integration, pars2[5]; values between 1e-16 and 1e-3 are used).  The weights are
// computed from the largest one in both directions and divided by their total, so that they are accurate for every
// Lambda dt (no exp(-Lambda dt) that underflows).  If the vectors v_k grow very large they are scaled down and the scale is
// put in the weights.
// ---------------------------------------------------------------------------------------------------------------
// [[Rcpp::export]]
NumericVector BDR_integrate_unif(SEXP ptr, NumericVector ry, double dt, double eps = 1e-16)
{
  if (!(eps >= 1e-16)) eps = 1e-16;                                   // (also for NaN)
  if (eps > 1e-3) eps = 1e-3;
  XPtr<BDR_rhs_base> rhs(ptr);
  const size_t d = rhs->size();
  if (static_cast<size_t>(ry.size()) != d) throw std::runtime_error("BDR_integrate_unif: wrong length of ry");
  const double Lam = rhs->max_rate();
  NumericVector res(d);                                               // zero
  double* acc = res.begin();
  const double* y0 = ry.begin();
  if (!(dt > 0.0) || !(Lam > 0.0)) {                                  // no time passes, or nothing can happen
    std::copy(y0, y0 + d, acc);
    return res;
  }
  if (!std::isfinite(Lam) || !std::isfinite(dt)) throw std::runtime_error("BDR_integrate_unif: a rate or the time is not finite");
  const double lt = Lam * dt;
  const double rho = 1.0 + (1.0 + 1e-9) * std::max(0.0, rhs->max_colsum()) / Lam;      // (a margin for the rounding of the bound)
  const double ltr = lt * rho;
  // the last term that can be needed (the rest of the sum is then below 1e-30 of the bound of the result)
  const double kmaxd = std::ceil(ltr + 12.0 * std::sqrt(ltr) + 60.0);
  if (kmaxd > 2.0e9) throw std::runtime_error("BDR_integrate_unif: the rates are too large for this time interval (more than 2e9 terms)");
  const size_t kmax = static_cast<size_t>(kmaxd);
  // the weights w_0 .. w_{kmax + 1}: from the largest one (k = floor(Lambda dt)) upwards and downwards, then normalized
  std::vector<double> w(kmax + 2, 0.0);
  const size_t mode = std::min(static_cast<size_t>(std::floor(lt)), kmax + 1);
  w[mode] = 1.0;
  for (size_t k = mode; k + 1 < w.size(); ++k) w[k + 1] = w[k] * lt / static_cast<double>(k + 1);
  for (size_t k = mode; k > 0; --k) w[k - 1] = w[k] * static_cast<double>(k) / lt;
  double wsum = 0.0;
  for (size_t k = 0; k < w.size(); ++k) wsum += w[k];
  for (size_t k = 0; k < w.size(); ++k) w[k] /= wsum;

  std::vector<double> v(y0, y0 + d), av(d, 0.0);
  double s = 0.0;                                                     // the sum of v_k (the vectors are not negative)
  for (size_t i = 0; i < d; ++i) s += v[i];
  if (!(s > 0.0)) {                                                   // the zero vector stays zero
    std::copy(y0, y0 + d, acc);
    return res;
  }
  double scale = 1.0;                                                 // v holds v_k / scale
  double sacc = 0.0;                                                  // the sum of the result so far
  { const double wk = w[0]; for (size_t i = 0; i < d; ++i) acc[i] = wk * v[i]; sacc = wk * s; }
  const double invLam = 1.0 / Lam;
  for (size_t k = 1; k <= kmax; ++k) {
    (*rhs)(v, av, 0.0);
    const double wk = w[k] * scale;
    double snew = 0.0;
    for (size_t i = 0; i < d; ++i) {
      const double vi = v[i] + av[i] * invLam;
      v[i] = vi; snew += vi; acc[i] += wk * vi;
    }
    s = snew; sacc += wk * s;
    if (!std::isfinite(s)) throw std::runtime_error("BDR_integrate_unif: the solution is not finite");
    if (!(s > 0.0)) break;                                            // everything has left the state space
    const double r = ltr / static_cast<double>(k + 2);
    if (r < 1.0 && s * scale * w[k + 1] * rho / (1.0 - r) <= eps * sacc) break;
    if (s > 1e150) {                                                  // keep the vectors in range
      for (size_t i = 0; i < d; ++i) v[i] *= 1e-150;
      s *= 1e-150; scale *= 1e150;
    }
    if ((k & 63) == 0) Rcpp::checkUserInterrupt();
  }
  return res;
}
