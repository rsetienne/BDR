// bdr_sim.cpp
//
// C++ version of the forward simulation of the birth-death-reticulation model (BDR 1.0.4).  It is a port of the R functions
// BDR_sim_once_R() and BDR_make_net_R() of R/bdr_sim.R (the model, the events and the observation are described there), and it must
// give the same distribution of networks.  The random numbers come from R's generator (unif_rand, exp_rand), so set.seed() works,
// but the stream is used differently from the R version: the same seed gives a different network.
//
// What makes it fast: the species that have one subpopulation (0-species) and those that have two (1-species) are kept in two lists
// with the position of every species in its list, so that a random species of a given kind is picked, added and removed in constant
// time.  The R version recomputes these sets at every event.
//
// Node types (codes) and the order of the node ids are as in the R version: ids are in the order of creation, so that from < to for
// every edge.
//
// Since 1.0.17: incomplete sampling of the extant species (sampling fraction rho, default 1).  At the present every extant species is in the
// sample with probability rho, independently of the others.  A species that is not in the sample (a "missing" species) ends in nodes of
// type "missing" (label m and the number of the species); it has no tip, so the observed network (tes) is built as if the species had gone
// extinct at the present.  The random numbers for this decision are drawn only when rho < 1, so that with rho = 1 the simulation uses the
// same random numbers as before and gives the same network for the same seed.

#include <Rcpp.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include <vector>
using namespace Rcpp;

namespace {

enum NodeType { N_ROOT = 0, N_SUBD, N_EXTINCT, N_ATTACH, N_HYB, N_INTRO, N_TIP, N_UNSAMPLED, N_MISSING, N_OTHER = 99 };
const char* const NODE_TYPES[] = {"root", "subdivision", "extinct", "attachment", "hybridization", "introgression", "tip", "unsampled", "missing"};
enum EventType { E_SUBD = 0, E_LOSS, E_SPEC, E_EXT, E_HYB, E_INTRO };
const char* const EVENT_NAMES[] = {"subdivision", "loss", "speciation", "extinction", "hybridization", "introgression"};
const char* const ORIGIN_NAMES[] = {"crown", "speciation", "hybridization"};

struct Species {
  int sub0, sub1, nsub;      // the subpopulations (lineages): sub0 only, or sub0 and sub1
  bool alive;
  double div;                // age of the subdivision of a 1-species
  int p1, p2, origin;        // parents (-1: none), origin: 0 crown, 1 speciation, 2 hybridization
  double birth, death;
};
struct RetRec { double age; int hyb; int A, B, hybrid, node; };   // a reticulation of the history (species, and the node of the full graph)

inline int pick(int n) { int i = (int)(R::unif_rand() * n); return i < n ? i : n - 1; }   // uniform in 0, ..., n - 1

class Sim {
public:
  double P[11];
  bool sdd;                     // diversity dependence on the number of species ("species") or of subpopulations ("population")
  double age;
  int soc;
  bool logev;
  double max_species = 0;       // 0: no limit; otherwise run() stops with status 3 as soon as more than this many species are alive
  double rho = 1.0;             // sampling fraction: the probability that an extant species is in the sample (1: every extant species)
  int nsampled = 0;             // number of extant species in the sample (tips) after run()
  // the graph
  std::vector<double> nage; std::vector<unsigned char> ntype; std::vector<char> lk; std::vector<int> li;
  std::vector<int> ef, et;
  std::vector<int> sub_cur;     // for every subpopulation the node where its current edge starts
  std::vector<Species> sp;
  std::vector<int> zero, one, pos; std::vector<signed char> wh;   // lists of the 0-species and 1-species; position and list of every species
  std::vector<double> ev_age; std::vector<int> ev_type, ev_s1, ev_s2;
  std::vector<RetRec> ret;
  long nevents;

  void reset() {
    nage.clear(); ntype.clear(); lk.clear(); li.clear(); ef.clear(); et.clear(); sub_cur.clear(); sp.clear();
    zero.clear(); one.clear(); pos.clear(); wh.clear(); ev_age.clear(); ev_type.clear(); ev_s1.clear(); ev_s2.clear(); ret.clear(); nevents = 0;
  }
  int new_node(double a, int type, char lkind = 0, int lid = 0) {
    nage.push_back(a); ntype.push_back((unsigned char)type); lk.push_back(lkind); li.push_back(lid);
    return (int)nage.size() - 1;
  }
  void add_edge(int f, int t) { ef.push_back(f); et.push_back(t); }
  int new_sub(int cur) { sub_cur.push_back(cur); return (int)sub_cur.size() - 1; }
  void add_zero(int s) { pos[s] = (int)zero.size(); zero.push_back(s); wh[s] = 0; }
  void add_one(int s) { pos[s] = (int)one.size(); one.push_back(s); wh[s] = 1; }
  void rem(int s) {
    std::vector<int>& L = (wh[s] == 0) ? zero : one;
    int p = pos[s], last = L.back();
    L[p] = last; pos[last] = p; L.pop_back(); wh[s] = -1;
  }
  int new_species(int sub, int p1, int p2, int origin, double birth) {
    Species s; s.sub0 = sub; s.sub1 = -1; s.nsub = 1; s.alive = true; s.div = NA_REAL; s.p1 = p1; s.p2 = p2; s.origin = origin;
    s.birth = birth; s.death = -1;
    sp.push_back(s); pos.push_back(0); wh.push_back(-1);
    int id = (int)sp.size() - 1; add_zero(id); return id;
  }
  void log_event(double a, int type, int s1, int s2 = -1) {
    if (!logev) return;
    ev_age.push_back(a); ev_type.push_back(type); ev_s1.push_back(s1); ev_s2.push_back(s2);
  }
  void end_lineage(int x, double a, int type, char lkind, int lid) { int u = new_node(a, type, lkind, lid); add_edge(sub_cur[x], u); }
  int add_attachment(int x, double a) { int u = new_node(a, N_ATTACH); add_edge(sub_cur[x], u); sub_cur[x] = u; return u; }
  int participant(int s) { return (sp[s].nsub == 2 && pick(2) == 1) ? sp[s].sub1 : sp[s].sub0; }
  // the species after its subpopulation x took part in a hybridization: a 1-species continues as a 0-species with its other
  // subpopulation, a 0-species disappears
  void after_hybridization(int s, int x, double a) {
    if (sp[s].nsub == 2) {
      if (sp[s].sub0 == x) sp[s].sub0 = sp[s].sub1;
      sp[s].sub1 = -1; sp[s].nsub = 1; sp[s].div = NA_REAL;
      rem(s); add_zero(s);
    } else {
      sp[s].alive = false; sp[s].death = a; rem(s);
    }
  }

  // One forward simulation.  Returns 0: the present was reached; 1: all species went extinct; 2: the deadline passed; 3: more than max_species species.
  int run(bool use_deadline, const std::chrono::steady_clock::time_point& deadline) {
    reset();
    int root = new_node(age, N_ROOT);
    for (int k = 0; k < soc; k++) { int x = new_sub(root); new_species(x, -1, -1, 0, age); }
    double t = 0; long cnt = 0;
    for (;;) {
      int n0 = (int)zero.size(), n1 = (int)one.size();
      if (n0 + n1 == 0) return 1;
      if (max_species > 0 && n0 + n1 > max_species) return 3;
      if ((++cnt & 4095) == 0) {
        if (use_deadline && std::chrono::steady_clock::now() > deadline) return 2;
        if ((cnt & 262143) == 0) Rcpp::checkUserInterrupt();
      }
      double N = sdd ? (double)(n0 + n1) : (double)n0 + 2.0 * n1;
      double f = std::max(0.0, 1.0 - N / P[6]);
      double ls = sdd ? P[1] : P[1] * f, lam = sdd ? P[0] * f : P[0], mu = P[2], mus = P[3];
      double eh11 = sdd ? P[4] * f : P[4], eh01 = P[7], eh00 = P[8], ei11 = P[5], ei01 = P[9], ei00 = P[10];
      double d0 = n0, d1 = n1;
      double r[10] = {ls * d0, mus * d1, lam * d1, mu * (d0 + d1),
                      eh00 * d0 * (d0 - 1) / 2, eh01 * d0 * d1, eh11 * d1 * (d1 - 1) / 2,
                      ei00 * d0 * (d0 - 1) / 2, ei01 * d0 * d1, ei11 * d1 * (d1 - 1) / 2};
      double Rtot = 0; for (int i = 0; i < 10; i++) Rtot += r[i];
      if (!(Rtot > 0)) break;
      t += R::exp_rand() / Rtot;
      if (t > age) break;
      double u = R::unif_rand() * Rtot, cum = 0; int k = 0;
      for (; k < 10; k++) { cum += r[k]; if (u < cum) break; }
      if (k == 10) { k = 9; while (k > 0 && !(r[k] > 0)) k--; }       // rounding: take the last event with a positive rate
      double a = age - t;
      nevents++;
      if (k == 0) {                                                    // subdivision of a 0-species
        int s = zero[pick(n0)], x = sp[s].sub0;
        int v = new_node(a, N_SUBD); add_edge(sub_cur[x], v);
        int y1 = new_sub(v), y2 = new_sub(v);
        sp[s].sub0 = y1; sp[s].sub1 = y2; sp[s].nsub = 2; sp[s].div = a;
        rem(s); add_one(s); log_event(a, E_SUBD, s);
      } else if (k == 1) {                                             // loss of one subpopulation of a 1-species
        int s = one[pick(n1)]; int w = pick(2);
        int x = (w == 0) ? sp[s].sub0 : sp[s].sub1, other = (w == 0) ? sp[s].sub1 : sp[s].sub0;
        end_lineage(x, a, N_EXTINCT, 'x', x + 1);
        sp[s].sub0 = other; sp[s].sub1 = -1; sp[s].nsub = 1; sp[s].div = NA_REAL;
        rem(s); add_zero(s); log_event(a, E_LOSS, s);
      } else if (k == 2) {                                             // completion of the speciation of a 1-species
        int s = one[pick(n1)]; int x0 = sp[s].sub0, x1 = sp[s].sub1; double dv = sp[s].div;
        int d = new_species(x1, s, -1, 1, dv);                         // (sp may have been reallocated: no references are kept)
        sp[s].sub0 = x0; sp[s].sub1 = -1; sp[s].nsub = 1; sp[s].div = NA_REAL;
        rem(s); add_zero(s); log_event(a, E_SPEC, s, d);
      } else if (k == 3) {                                             // extinction of a species
        int idx = pick(n0 + n1); int s = (idx < n0) ? zero[idx] : one[idx - n0];
        end_lineage(sp[s].sub0, a, N_EXTINCT, 't', s + 1);
        if (sp[s].nsub == 2) end_lineage(sp[s].sub1, a, N_EXTINCT, 't', s + 1);
        sp[s].alive = false; sp[s].death = a; rem(s); log_event(a, E_EXT, s);
      } else {                                                         // reticulations: k = 4, 5, 6 hybridization 00, 01, 11; 7, 8, 9 introgression
        bool hyb = k <= 6; int kind = (k - 4) % 3;                     // 0: two 0-species, 1: a 0-species and a 1-species, 2: two 1-species
        int A, B;
        if (kind == 0) { int i = pick(n0), j = pick(n0 - 1); if (j >= i) j++; A = zero[i]; B = zero[j]; }
        else if (kind == 2) { int i = pick(n1), j = pick(n1 - 1); if (j >= i) j++; A = one[i]; B = one[j]; }
        else { A = zero[pick(n0)]; B = one[pick(n1)]; }
        int xA = participant(A), xB = participant(B);
        if (hyb) {                                                     // both lineages end in the hybrid node
          int h = new_node(a, N_HYB); add_edge(sub_cur[xA], h); add_edge(sub_cur[xB], h);
          int y = new_sub(h); int H = new_species(y, A, B, 2, a);
          after_hybridization(A, xA, a); after_hybridization(B, xB, a);
          log_event(a, E_HYB, A, B);
          RetRec rr = {a, 1, A, B, H, h}; ret.push_back(rr);
        } else {                                                       // two attachments and an introgression node
          int uA = add_attachment(xA, a), uB = add_attachment(xB, a);
          int v = new_node(a, N_INTRO); add_edge(uA, v); add_edge(uB, v);
          log_event(a, E_INTRO, A, B);
          RetRec rr = {a, 0, A, B, -1, v}; ret.push_back(rr);
        }
      }
    }
    // the present: one tip per extant species in the sample, on a sampled subpopulation (chosen at random for a 1-species); a species that is
    // not in the sample (only when rho < 1) ends in "missing" nodes
    nsampled = 0;
    for (int s = 0; s < (int)sp.size(); s++) {
      if (!sp[s].alive) continue;
      if (rho < 1.0 && !(R::unif_rand() < rho)) {
        end_lineage(sp[s].sub0, 0, N_MISSING, 'm', s + 1);
        if (sp[s].nsub == 2) end_lineage(sp[s].sub1, 0, N_MISSING, 'm', s + 1);
        continue;
      }
      nsampled++;
      int keep = sp[s].sub0, other = -1;
      if (sp[s].nsub == 2) { if (pick(2) == 1) { keep = sp[s].sub1; other = sp[s].sub0; } else other = sp[s].sub1; }
      int u = new_node(0, N_TIP, 't', s + 1); add_edge(sub_cur[keep], u);
      if (other >= 0) { int w = new_node(0, N_UNSAMPLED, 'u', other + 1); add_edge(sub_cur[other], w); }
    }
    return 0;
  }
};

// ---------------------------------------------------------------------------------------------------------------
// Pruning of the graph to a network (port of BDR_make_net_R): optionally only the lineages with sampled descendants
// (a node is kept if it has a sampled tip below it; the branches into an introgression node do not count; an introgression node is kept
// if and only if both its parent lineages are kept), then the nodes with one parent and one child are suppressed.
// ---------------------------------------------------------------------------------------------------------------
struct NetOut {
  std::vector<int> ids;          // the old ids (0-based) of the nodes that remain, in increasing order
  std::vector<int> from, to;     // the edges in the new ids (0-based)
  std::vector<char> keep;        // for every old node: does it remain?
};

void make_net(const std::vector<unsigned char>& ntype, const std::vector<int>& ef0, const std::vector<int>& et0, bool extant_only, NetOut& out) {
  int n = (int)ntype.size(), m = (int)ef0.size();
  std::vector<char> keep(n, 1);
  std::vector<char> ekeep(m, 1);
  if (extant_only) {
    std::vector<int> ostart(n + 1, 0);
    for (int e = 0; e < m; e++) if (ntype[et0[e]] != N_INTRO) ostart[ef0[e] + 1]++;
    for (int v = 0; v < n; v++) ostart[v + 1] += ostart[v];
    std::vector<int> child(ostart[n]), fill(ostart.begin(), ostart.end() - 1);
    for (int e = 0; e < m; e++) if (ntype[et0[e]] != N_INTRO) child[fill[ef0[e]]++] = et0[e];
    std::vector<char> ok(n, 0);
    for (int v = 0; v < n; v++) ok[v] = (ntype[v] == N_TIP);
    for (int v = n - 1; v >= 0; v--) {                       // children have larger ids than their parents
      if (ok[v]) continue;
      for (int j = ostart[v]; j < ostart[v + 1]; j++) if (ok[child[j]]) { ok[v] = 1; break; }
    }
    std::vector<int> cnt(n, 0), cntok(n, 0);
    for (int e = 0; e < m; e++) if (ntype[et0[e]] == N_INTRO) { cnt[et0[e]]++; cntok[et0[e]] += ok[ef0[e]]; }
    for (int v = 0; v < n; v++) if (ntype[v] == N_INTRO) ok[v] = (cntok[v] == cnt[v]);
    keep = ok;
    for (int e = 0; e < m; e++) ekeep[e] = keep[ef0[e]] && keep[et0[e]];
  }
  std::vector<int> indeg(n, 0), outdeg(n, 0);
  for (int e = 0; e < m; e++) if (ekeep[e]) { outdeg[ef0[e]]++; indeg[et0[e]]++; }
  std::vector<char> supp(n, 0); std::vector<int> nxt(n, -1);
  for (int v = 0; v < n; v++) supp[v] = keep[v] && indeg[v] == 1 && outdeg[v] == 1;
  for (int e = 0; e < m; e++) if (ekeep[e] && supp[ef0[e]]) nxt[ef0[e]] = et0[e];
  std::vector<int> newid(n, -1); out.ids.clear();
  out.keep.assign(n, 0);
  for (int v = 0; v < n; v++) if (keep[v] && !supp[v]) { newid[v] = (int)out.ids.size(); out.ids.push_back(v); out.keep[v] = 1; }
  out.from.clear(); out.to.clear();
  for (int e = 0; e < m; e++) {
    if (!ekeep[e] || supp[ef0[e]]) continue;
    int t = et0[e]; while (supp[t]) t = nxt[t];
    out.from.push_back(newid[ef0[e]]); out.to.push_back(newid[t]);
  }
}

CharacterVector node_labels(const Sim& S, const std::vector<int>& ids) {
  CharacterVector lab(ids.size());
  for (size_t i = 0; i < ids.size(); i++) {
    int v = ids[i];
    if (S.lk[v] == 0) lab[i] = ""; else lab[i] = std::string(1, S.lk[v]) + std::to_string(S.li[v]);
  }
  return lab;
}
CharacterVector node_type_names(const Sim& S, const std::vector<int>& ids) {
  CharacterVector tp(ids.size());
  for (size_t i = 0; i < ids.size(); i++) tp[i] = NODE_TYPES[S.ntype[ids[i]]];
  return tp;
}

void set_pars(Sim& S, NumericVector pars11, double age, int soc, bool species_dd, double sampling = 1.0) {
  if (pars11.size() != 11) stop("pars11 must have 11 elements");
  if (!(sampling > 0 && sampling <= 1)) stop("the sampling fraction must be larger than 0 and at most 1");
  for (int i = 0; i < 11; i++) S.P[i] = pars11[i];
  S.age = age; S.soc = soc; S.sdd = species_dd; S.rho = sampling;
}

}  // namespace


// One simulation of the whole graph (before pruning).  Returns a list with status 0 and the graph (nodes, edges, species table, events,
// reticulations of the history), or only the status: 1 = all species went extinct, 2 = the time limit passed.  sampling: the sampling fraction
// (see the top of the file); n_extant counts all extant species, n_sampled those in the sample.
// [[Rcpp::export]]
List BDR_sim_graph_cpp(NumericVector pars11, double age, int soc, bool species_dd, double time_limit, bool log_events, double sampling = 1.0) {
  Sim S; set_pars(S, pars11, age, soc, species_dd, sampling); S.logev = log_events;
  bool use_dl = R_FINITE(time_limit);
  auto deadline = std::chrono::steady_clock::now() + std::chrono::microseconds((long long)(use_dl ? time_limit * 1e6 : 0));
  int st = S.run(use_dl, deadline);
  if (st != 0) return List::create(_["status"] = st);
  int n = (int)S.nage.size();
  std::vector<int> ids(n); for (int i = 0; i < n; i++) ids[i] = i;
  List nodes = List::create(_["age"] = NumericVector(S.nage.begin(), S.nage.end()), _["type"] = node_type_names(S, ids), _["label"] = node_labels(S, ids));
  IntegerVector ef(S.ef.size()), et(S.et.size());
  for (size_t i = 0; i < S.ef.size(); i++) { ef[i] = S.ef[i] + 1; et[i] = S.et[i] + 1; }
  int ns = (int)S.sp.size();
  IntegerVector p1(ns), p2(ns); CharacterVector orig(ns); NumericVector birth(ns), death(ns); int next = 0;
  for (int s = 0; s < ns; s++) {
    p1[s] = S.sp[s].p1 < 0 ? NA_INTEGER : S.sp[s].p1 + 1; p2[s] = S.sp[s].p2 < 0 ? NA_INTEGER : S.sp[s].p2 + 1;
    orig[s] = ORIGIN_NAMES[S.sp[s].origin]; birth[s] = S.sp[s].birth; death[s] = S.sp[s].death; if (S.sp[s].alive) next++;
  }
  List L = List::create(_["parent1"] = p1, _["parent2"] = p2, _["origin"] = orig, _["birth_age"] = birth, _["death_age"] = death);
  int ne = (int)S.ev_age.size(); IntegerVector s1(ne), s2(ne); CharacterVector evn(ne);
  for (int i = 0; i < ne; i++) { evn[i] = EVENT_NAMES[S.ev_type[i]]; s1[i] = S.ev_s1[i] + 1; s2[i] = S.ev_s2[i] < 0 ? NA_INTEGER : S.ev_s2[i] + 1; }
  List events = List::create(_["age"] = NumericVector(S.ev_age.begin(), S.ev_age.end()), _["event"] = evn, _["species1"] = s1, _["species2"] = s2);
  int nr = (int)S.ret.size(); NumericVector ra(nr); CharacterVector rt(nr); IntegerVector rA(nr), rB(nr), rH(nr), rn(nr);
  for (int i = 0; i < nr; i++) {
    const RetRec& r = S.ret[i];
    ra[i] = r.age; rt[i] = r.hyb ? "hybridization" : "introgression"; rA[i] = r.A + 1; rB[i] = r.B + 1; rH[i] = r.hybrid < 0 ? NA_INTEGER : r.hybrid + 1; rn[i] = r.node + 1;
  }
  List retic = List::create(_["age"] = ra, _["type"] = rt, _["A"] = rA, _["B"] = rB, _["hybrid"] = rH, _["node"] = rn);
  return List::create(_["status"] = 0, _["nodes"] = nodes, _["from"] = ef, _["to"] = et, _["L"] = L, _["events"] = events, _["retic"] = retic,
                      _["n_extant"] = next, _["n_sampled"] = S.nsampled, _["nevents"] = (double)S.nevents);
}

// Pruning of a graph (node types as codes: see NODE_TYPES; other types: 99; ef, et 1-based).  Returns the old ids that remain (1-based),
// the edges in the new ids (1-based) and for every old node whether it remains.
// [[Rcpp::export]]
List BDR_make_net_cpp(IntegerVector ntype, IntegerVector ef, IntegerVector et, bool extant_only) {
  int n = ntype.size(), m = ef.size();
  std::vector<unsigned char> tp(n); std::vector<int> f(m), t(m);
  for (int i = 0; i < n; i++) tp[i] = (unsigned char)ntype[i];
  for (int e = 0; e < m; e++) { f[e] = ef[e] - 1; t[e] = et[e] - 1; }
  NetOut o; make_net(tp, f, t, extant_only, o);
  IntegerVector ids(o.ids.size()), from(o.from.size()), to(o.to.size()); LogicalVector keep(n);
  for (size_t i = 0; i < o.ids.size(); i++) ids[i] = o.ids[i] + 1;
  for (size_t i = 0; i < o.from.size(); i++) { from[i] = o.from[i] + 1; to[i] = o.to[i] + 1; }
  for (int i = 0; i < n; i++) keep[i] = o.keep[i];
  return List::create(_["ids"] = ids, _["from"] = from, _["to"] = to, _["keep"] = keep);
}

// Simulate until the clade survives (soc = 2: both crown lineages have sampled descendants) and return the network of the sampled extant
// species (tes) and counts of the reticulations of the history.  Status: 0 = done, 1 = no surviving clade in maxtries attempts, 2 = time limit
// (in seconds, over all attempts), 3 = more than max_species species were alive at some moment (max_species > 0; the attempt is not repeated).
// sampling: the sampling fraction (see the top of the file); n_extant counts all extant species, n_sampled those in the sample (the tips of tes).
// [[Rcpp::export]]
List BDR_sim_tes_cpp(NumericVector pars11, double age, int soc, bool species_dd, double maxtries, double time_limit, double max_species = 0, double sampling = 1.0) {
  Sim S; set_pars(S, pars11, age, soc, species_dd, sampling); S.logev = false; S.max_species = max_species;
  bool use_dl = R_FINITE(time_limit);
  auto deadline = std::chrono::steady_clock::now() + std::chrono::microseconds((long long)(use_dl ? time_limit * 1e6 : 0));
  double tries = 0; double nev_total = 0;
  while (tries < maxtries) {
    tries++;
    int st = S.run(use_dl, deadline);
    nev_total += S.nevents;
    if (st == 2) return List::create(_["status"] = 2, _["tries"] = tries, _["nevents"] = nev_total);
    if (st == 3) return List::create(_["status"] = 3, _["tries"] = tries, _["nevents"] = nev_total);   // too many species (max_species): the network would be larger than the window of interest
    if (st == 1) continue;
    NetOut o; make_net(S.ntype, S.ef, S.et, true, o);
    if (!o.keep[0]) continue;                                    // no sampled descendants at all
    int rootdeg = 0; int rid = 0;                                // the root is node 0 of the graph and the first node of the network
    for (size_t e = 0; e < o.from.size(); e++) if (o.from[e] == rid) rootdeg++;
    if (rootdeg < soc) continue;                                 // a crown lineage left no sampled descendants
    int nh = 0, nhv = 0, ni = 0, niv = 0;
    for (size_t i = 0; i < S.ret.size(); i++) {
      bool vis = o.keep[S.ret[i].node];
      if (S.ret[i].hyb) { nh++; nhv += vis; } else { ni++; niv += vis; }
    }
    int next = (int)(S.zero.size() + S.one.size());
    List nodes = List::create(_["age"] = NumericVector(o.ids.size()), _["type"] = node_type_names(S, o.ids), _["label"] = node_labels(S, o.ids));
    NumericVector na = nodes["age"]; for (size_t i = 0; i < o.ids.size(); i++) na[i] = S.nage[o.ids[i]];
    IntegerVector from(o.from.size()), to(o.to.size());
    for (size_t i = 0; i < o.from.size(); i++) { from[i] = o.from[i] + 1; to[i] = o.to[i] + 1; }
    return List::create(_["status"] = 0, _["tries"] = tries, _["nodes"] = nodes, _["from"] = from, _["to"] = to,
                        _["n_hyb_history"] = nh, _["n_hyb_visible"] = nhv, _["n_intro_history"] = ni, _["n_intro_visible"] = niv,
                        _["n_extant"] = next, _["n_sampled"] = S.nsampled, _["nevents"] = nev_total, _["nodes_full"] = (double)S.nage.size());
  }
  return List::create(_["status"] = 1, _["tries"] = tries, _["nevents"] = nev_total);
}
