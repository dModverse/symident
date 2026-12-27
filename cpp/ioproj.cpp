// Input-output projections over GF(p): evaluation of polynomials at many points, the kernel of a
// dense matrix and the Taylor series of monomials in series (detection/ioproj.py).

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "omp_guard.h"

#include <algorithm>
#include <cstdint>
#include <map>
#include <stdexcept>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace py = pybind11;

namespace {

typedef uint64_t u64;
typedef int64_t i64;

// Reduction of x < 3 p^2 modulo p < 2^31 through a floating-point quotient, off by at most one.
struct Mod {
  u64 p;
  double ip;
  explicit Mod(u64 p_) : p(p_), ip(1.0 / (double)p_) {}
  inline u64 red(u64 x) const {
    u64 q = (u64)((double)x * ip);
    i64 r = (i64)(x - q * p);
    if (r < 0) r += (i64)p;
    if (r >= (i64)p) r -= (i64)p;
    return (u64)r;
  }
  inline u64 mul(u64 a, u64 b) const { return red(a * b); }
  inline u64 sub(u64 a, u64 b) const { return a >= b ? a - b : a + p - b; }
  u64 pow(u64 a, u64 e) const {
    u64 r = 1;
    while (e) {
      if (e & 1) r = mul(r, a);
      a = mul(a, a);
      e >>= 1;
    }
    return r;
  }
  u64 inv(u64 a) const { return pow(a, p - 2); }
};

u64 residue(i64 v, u64 p) {
  i64 r = v % (i64)p;
  return (u64)(r < 0 ? r + (i64)p : r);
}

void check_prime(double p) {
  if (!(p > 2 && p < 2147483648.0)) throw std::runtime_error("the prime must lie below 2^31");
}

// Values of K polynomials at M points: polynomial k consists of the terms off[k]..off[k+1]-1, and
// term t has the exponents exps[t, :] and the coefficient coef[t] modulo p.
py::array_t<i64> poly_eval(py::array_t<int32_t, py::array::c_style | py::array::forcecast> exps,
                           py::array_t<i64, py::array::c_style | py::array::forcecast> coef,
                           py::array_t<i64, py::array::c_style | py::array::forcecast> off,
                           py::array_t<i64, py::array::c_style | py::array::forcecast> pts, double pIn, int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  if (exps.ndim() != 2 || pts.ndim() != 2 || exps.shape(1) != pts.shape(1))
    throw std::runtime_error("exponents and points need the same number of variables");
  const int T = (int)exps.shape(0), V = (int)exps.shape(1), M = (int)pts.shape(0), K = (int)off.shape(0) - 1;
  const int32_t* E = exps.data();
  const i64* O = off.data();
  std::vector<u64> C(T);
  for (int t = 0; t < T; ++t) C[t] = residue(coef.data()[t], md.p);
  std::vector<int> top(V, 0);
  for (int t = 0; t < T; ++t)
    for (int v = 0; v < V; ++v) {
      if (E[t * V + v] < 0) throw std::runtime_error("negative exponent");
      if (E[t * V + v] > top[v]) top[v] = E[t * V + v];
    }
  std::vector<u64> X((size_t)M * V);
  for (size_t i = 0; i < X.size(); ++i) X[i] = residue(pts.data()[i], md.p);
  py::array_t<i64> out({M, K});
  i64* R = out.mutable_data();
  {
    py::gil_scoped_release rel;
    OmpGuard guard_;
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads > 0 ? threads : 1)
    for (int i = 0; i < M; ++i) {
      try {
        std::vector<std::vector<u64> > pw(V);
        for (int v = 0; v < V; ++v) {
          pw[v].resize(top[v] + 1);
          pw[v][0] = 1;
          for (int e = 1; e <= top[v]; ++e) pw[v][e] = md.mul(pw[v][e - 1], X[(size_t)i * V + v]);
        }
        for (int k = 0; k < K; ++k) {
          u64 s = 0;
          for (i64 t = O[k]; t < O[k + 1]; ++t) {
            u64 x = C[t];
            const int32_t* e = E + t * V;
            for (int v = 0; v < V && x; ++v)
              if (e[v]) x = md.mul(x, pw[v][e[v]]);
            s += x;
            if (s >= md.p) s -= md.p;
          }
          R[(size_t)i * K + k] = (i64)s;
        }
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  return out;
}

// The kernel of A over GF(p): {"rank", "pivots", "free", "basis"}, with each basis vector equal to
// 1 on one free column and 0 on the other free columns.
py::dict kernel(py::array_t<i64, py::array::c_style | py::array::forcecast> A, double pIn, int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  if (A.ndim() != 2) throw std::runtime_error("a matrix is needed");
  const int R = (int)A.shape(0), C = (int)A.shape(1);
  std::vector<u64> W((size_t)R * C);
  for (size_t i = 0; i < W.size(); ++i) W[i] = residue(A.data()[i], md.p);
  std::vector<int> piv;
  {
    py::gil_scoped_release rel;
    // row echelon form in blocks of three pivots: the pending pivots enter the rows below through the multipliers,
    // and the three updates are applied at once, with f1 a1 + f2 a2 + f3 a3 < 2^64 for entries below 2^31
    const int Bk = 3;
    std::vector<std::vector<u64> > f(Bk, std::vector<u64>(R, 0));
    std::vector<int> pc;
    int r0 = 0, np = 0;
    auto flush = [&]() {
      if (!np) return;
      const int lo = r0 + np, c0 = pc[0];
      const u64* P0 = &W[(size_t)r0 * C];
      const u64* P1 = np > 1 ? &W[(size_t)(r0 + 1) * C] : nullptr;
      const u64* P2 = np > 2 ? &W[(size_t)(r0 + 2) * C] : nullptr;
#pragma omp parallel for schedule(static) num_threads(threads > 0 ? threads : 1) if (R - lo > 64)
      for (int i = lo; i < R; ++i) {
        const u64 f0 = f[0][i], f1 = np > 1 ? f[1][i] : 0, f2 = np > 2 ? f[2][i] : 0;
        if (!f0 && !f1 && !f2) continue;
        u64* row = &W[(size_t)i * C];
        for (int j = c0; j < C; ++j) {
          u64 acc = f0 * P0[j];
          if (P1) acc += f1 * P1[j];
          if (P2) acc += f2 * P2[j];
          row[j] = md.sub(row[j], md.red(acc));
        }
      }
      for (int k = 0; k < np; ++k) std::fill(f[k].begin(), f[k].end(), 0);
      r0 += np;
      np = 0;
      pc.clear();
    };
    auto colval = [&](int i, int c) {
      u64 v = W[(size_t)i * C + c];
      for (int k = 0; k < np; ++k)
        if (f[k][i]) v = md.sub(v, md.mul(f[k][i], W[(size_t)(r0 + k) * C + c]));
      return v;
    };
    for (int c = 0; c < C && r0 + np < R; ++c) {
      int pr = -1;
      for (int i = r0 + np; i < R; ++i)
        if (colval(i, c)) {
          pr = i;
          break;
        }
      if (pr < 0) continue;
      const int at = r0 + np;
      if (pr != at) {
        for (int j = 0; j < C; ++j) std::swap(W[(size_t)pr * C + j], W[(size_t)at * C + j]);
        for (int k = 0; k < np; ++k) std::swap(f[k][pr], f[k][at]);
      }
      // the pending updates are applied to the new pivot row, which is then normalized
      u64* prow = &W[(size_t)at * C];
      for (int k = 0; k < np; ++k) {
        const u64 g = f[k][at];
        if (!g) continue;
        const u64* P = &W[(size_t)(r0 + k) * C];
        for (int j = pc[k]; j < C; ++j)
          if (P[j]) prow[j] = md.sub(prow[j], md.mul(g, P[j]));
        f[k][at] = 0;
      }
      const u64 iv = md.inv(prow[c]);
      for (int j = c; j < C; ++j) prow[j] = md.mul(prow[j], iv);
      for (int i = at + 1; i < R; ++i) f[np][i] = colval(i, c);
      pc.push_back(c);
      piv.push_back(c);
      ++np;
      if (np == Bk) flush();
    }
    flush();
  }
  const int rank = (int)piv.size();
  std::vector<char> isPiv(C, 0);
  for (int c : piv) isPiv[c] = 1;
  std::vector<int> fr;
  for (int c = 0; c < C; ++c)
    if (!isPiv[c]) fr.push_back(c);
  const int k = (int)fr.size();
  py::array_t<i64> basis({k, C});
  i64* B = basis.mutable_data();
  {
    py::gil_scoped_release rel;
    OmpGuard guard_;
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads > 0 ? threads : 1)
    for (int q = 0; q < k; ++q) {
      try {
        std::vector<u64> v(C, 0);
        v[fr[q]] = 1;
        for (int a = rank - 1; a >= 0; --a) {
          const u64* row = &W[(size_t)a * C];
          u64 s = 0;
          for (int j = piv[a] + 1; j < C; ++j)
            if (row[j] && v[j]) {
              s += md.mul(row[j], v[j]);
              if (s >= md.p) s -= md.p;
            }
          v[piv[a]] = s ? md.p - s : 0;
        }
        for (int j = 0; j < C; ++j) B[(size_t)q * C + j] = (i64)v[j];
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  py::dict out;
  out["rank"] = rank;
  out["pivots"] = py::cast(piv);
  out["free"] = py::cast(fr);
  out["basis"] = basis;
  return out;
}

// Truncated Taylor series of monomials: S contains nb series of K coefficients, mons the exponent
// vectors; row t of the result is the series of prod_v S_v^{mons[t, v]} modulo t^K.
py::array_t<i64> series_monomials(py::array_t<i64, py::array::c_style | py::array::forcecast> S,
                                  py::array_t<int32_t, py::array::c_style | py::array::forcecast> mons, double pIn,
                                  int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  const int nb = (int)S.shape(0), K = (int)S.shape(1), T = (int)mons.shape(0);
  if (mons.shape(1) != nb) throw std::runtime_error("monomials and series differ in the number of variables");
  const int32_t* E = mons.data();
  std::vector<u64> base((size_t)nb * K);
  for (size_t i = 0; i < base.size(); ++i) base[i] = residue(S.data()[i], md.p);
  std::vector<int> top(nb, 0);
  for (int t = 0; t < T; ++t)
    for (int v = 0; v < nb; ++v) {
      if (E[t * nb + v] < 0) throw std::runtime_error("negative exponent");
      top[v] = std::max(top[v], (int)E[t * nb + v]);
    }
  auto mul = [&](const u64* a, const u64* b, u64* c) {
    for (int n = 0; n < K; ++n) {
      u64 s = 0;
      for (int i = 0; i <= n; ++i) s = md.red(s + a[i] * b[n - i]);
      c[n] = s;
    }
  };
  py::array_t<i64> out({T, K});
  i64* R = out.mutable_data();
  {
    py::gil_scoped_release rel;
    // the powers of each series
    std::vector<std::vector<std::vector<u64> > > pw(nb);
    for (int v = 0; v < nb; ++v) {
      pw[v].assign(top[v] + 1, std::vector<u64>(K, 0));
      pw[v][0][0] = 1;
      for (int e = 1; e <= top[v]; ++e) mul(pw[v][e - 1].data(), &base[(size_t)v * K], pw[v][e].data());
    }
    OmpGuard guard_;
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads > 0 ? threads : 1)
    for (int t = 0; t < T; ++t) {
      try {
        std::vector<u64> acc(K, 0), tmp(K);
        acc[0] = 1;
        for (int v = 0; v < nb; ++v) {
          int e = E[t * nb + v];
          if (!e) continue;
          mul(acc.data(), pw[v][e].data(), tmp.data());
          acc.swap(tmp);
        }
        for (int n = 0; n < K; ++n) R[(size_t)t * K + n] = (i64)acc[n];
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  return out;
}

// The values of the monomials mons (T x nb exponents) at the rows of B (M x nb values) modulo p, M x T.
py::array_t<i64> mono_matrix(py::array_t<i64, py::array::c_style | py::array::forcecast> B,
                             py::array_t<int32_t, py::array::c_style | py::array::forcecast> mons, double pIn,
                             int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  const int M = (int)B.shape(0), nb = (int)B.shape(1), T = (int)mons.shape(0);
  if (mons.shape(1) != nb) throw std::runtime_error("monomials and values differ in the number of variables");
  const int32_t* E = mons.data();
  std::vector<int> top(nb, 0);
  for (int t = 0; t < T; ++t)
    for (int v = 0; v < nb; ++v) {
      if (E[t * nb + v] < 0) throw std::runtime_error("negative exponent");
      top[v] = std::max(top[v], (int)E[t * nb + v]);
    }
  std::vector<u64> X((size_t)M * nb);
  for (size_t i = 0; i < X.size(); ++i) X[i] = residue(B.data()[i], md.p);
  py::array_t<i64> out({M, T});
  i64* R = out.mutable_data();
  {
    py::gil_scoped_release rel;
    OmpGuard guard_;
#pragma omp parallel for schedule(static) num_threads(threads > 0 ? threads : 1)
    for (int i = 0; i < M; ++i) {
      try {
        std::vector<std::vector<u64> > pw(nb);
        for (int v = 0; v < nb; ++v) {
          pw[v].resize(top[v] + 1);
          pw[v][0] = 1;
          for (int e = 1; e <= top[v]; ++e) pw[v][e] = md.mul(pw[v][e - 1], X[(size_t)i * nb + v]);
        }
        for (int t = 0; t < T; ++t) {
          u64 x = 1;
          for (int v = 0; v < nb; ++v)
            if (E[t * nb + v]) x = md.mul(x, pw[v][E[t * nb + v]]);
          R[(size_t)i * T + t] = (i64)x;
        }
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  return out;
}

typedef std::vector<u64> Poly;

void trim(Poly& a) {
  while (!a.empty() && !a.back()) a.pop_back();
}

// a - q b modulo p, trimmed
Poly sub_mul(const Poly& a, const Poly& q, const Poly& b, const Mod& md) {
  Poly out(std::max(a.size(), q.empty() || b.empty() ? 0 : q.size() + b.size() - 1), 0);
  for (size_t i = 0; i < a.size(); ++i) out[i] = a[i];
  for (size_t i = 0; i < q.size(); ++i)
    if (q[i])
      for (size_t j = 0; j < b.size(); ++j) out[i + j] = md.sub(out[i + j], md.mul(q[i], b[j]));
  trim(out);
  return out;
}

// The rational function of one variable that interpolates the values c at the points ts, from the
// step of the extended Euclidean algorithm before the quotient of largest degree, at least three;
// false if no such step exists.
bool ratrec(const std::vector<u64>& ts, const std::vector<u64>& dinv, const Poly& m, std::vector<u64> c, const Mod& md,
            Poly& num, Poly& den) {
  const int n = (int)ts.size();
  for (int j = 1; j < n; ++j)
    for (int i = n - 1; i >= j; --i)
      c[i] = md.mul(md.sub(c[i], c[i - 1]), dinv[(size_t)j * n + i]);
  Poly r1(n, 0);
  for (int i = n - 1; i >= 0; --i) {
    for (int k = n - 1; k >= 1; --k) r1[k] = md.sub(r1[k - 1], md.mul(ts[i], r1[k]));
    r1[0] = (md.p - md.mul(ts[i], r1[0])) % md.p;
    r1[0] = (r1[0] + c[i]) % md.p;
  }
  trim(r1);
  if (r1.empty()) {
    num.clear();
    den.assign(1, 1);
    return true;
  }
  Poly r0 = m, s0, s1(1, 1), bn, bd;
  int gap = 2;
  bool got = false;
  while (!r1.empty()) {
    Poly q(r0.size() >= r1.size() ? r0.size() - r1.size() + 1 : 1, 0), r = r0;
    const u64 inv = md.inv(r1.back());
    for (int k = (int)r0.size() - (int)r1.size(); k >= 0; --k) {
      const u64 a = md.mul(r[k + r1.size() - 1], inv);
      q[k] = a;
      if (a)
        for (size_t j = 0; j < r1.size(); ++j) r[k + j] = md.sub(r[k + j], md.mul(a, r1[j]));
    }
    r.resize(r1.size() - 1);
    trim(q);
    trim(r);
    if ((int)q.size() - 1 > gap) {
      bn = r1;
      bd = s1;
      gap = (int)q.size() - 1;
      got = true;
    }
    Poly s2 = sub_mul(s0, q, s1, md);
    r0.swap(r1);
    r1.swap(r);
    s0.swap(s1);
    s1.swap(s2);
  }
  if (!got) return false;
  const u64 ic = md.inv(bd.back());
  for (auto& x : bn) x = md.mul(x, ic);
  for (auto& x : bd) x = md.mul(x, ic);
  num.swap(bn);
  den.swap(bd);
  return true;
}

// Per column of V (values at the points ts) the (numerator, denominator) of ratrec(), or None if ratrec() fails.
py::list ratrec_columns(py::array_t<i64, py::array::c_style | py::array::forcecast> ts_in,
                        py::array_t<i64, py::array::c_style | py::array::forcecast> V, double pIn, int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  const int n = (int)V.shape(0), C = (int)V.shape(1);
  if ((int)ts_in.shape(0) != n) throw std::runtime_error("points and values differ in number");
  std::vector<u64> ts(n);
  for (int i = 0; i < n; ++i) ts[i] = residue(ts_in.data()[i], md.p);
  Poly m(1, 1);
  for (int i = 0; i < n; ++i) {
    Poly next(m.size() + 1, 0);
    for (size_t k = 0; k < m.size(); ++k) {
      next[k + 1] = (next[k + 1] + m[k]) % md.p;
      next[k] = md.sub(next[k], md.mul(ts[i], m[k]));
    }
    m.swap(next);
  }
  // the inverses of the point differences in the divided differences
  std::vector<u64> dinv((size_t)n * n, 0);
  for (int j = 1; j < n; ++j)
    for (int i = j; i < n; ++i) dinv[(size_t)j * n + i] = md.inv(md.sub(ts[i], ts[i - j]));
  std::vector<Poly> nums(C), dens(C);
  std::vector<char> ok(C, 0);
  const i64* D = V.data();
  {
    py::gil_scoped_release rel;
    OmpGuard guard_;
#pragma omp parallel for schedule(dynamic) num_threads(threads > 0 ? threads : 1)
    for (int e = 0; e < C; ++e) {
      try {
        std::vector<u64> c(n);
        for (int i = 0; i < n; ++i) c[i] = residue(D[(size_t)i * C + e], md.p);
        ok[e] = ratrec(ts, dinv, m, c, md, nums[e], dens[e]);
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  py::list out;
  for (int e = 0; e < C; ++e) {
    if (!ok[e]) {
      out.append(py::none());
      continue;
    }
    py::list a, b;
    for (u64 x : nums[e]) a.append((i64)x);
    for (u64 x : dens[e]) b.append((i64)x);
    out.append(py::make_tuple(a, b));
  }
  return out;
}

}  // namespace

// The derivatives y_r^(j) = j! c_j, j <= m, of y_r = M_r / E_r along x_s' Q = F_s at each point modulo p,
// computed from the Taylor coefficients c_j. The polynomials F_0..F_{S-1}, Q, M_0, E_0, M_1, ... are in the
// layout of poly_eval; `states` are the state variables. A row is -1 if Q or an E vanishes at the point.
py::array_t<i64> lie_values(py::array_t<int32_t, py::array::c_style | py::array::forcecast> exps,
                            py::array_t<i64, py::array::c_style | py::array::forcecast> coef,
                            py::array_t<i64, py::array::c_style | py::array::forcecast> off,
                            py::array_t<int32_t, py::array::c_style | py::array::forcecast> states,
                            py::array_t<i64, py::array::c_style | py::array::forcecast> pts, int m, double pIn,
                            int threads) {
  check_prime(pIn);
  Mod md((u64)pIn);
  const int T = (int)exps.shape(0), V = (int)exps.shape(1), M = (int)pts.shape(0);
  const int S = (int)states.shape(0), NP = (int)off.shape(0) - 1, R = (NP - S - 1) / 2;
  if (pts.shape(1) != V || NP != S + 1 + 2 * R) throw std::runtime_error("lie_values: inconsistent layout");
  const int32_t* E = exps.data();
  const i64* O = off.data();
  for (i64 i = 0; i < (i64)T * V; ++i)
    if (E[i] < 0) throw std::runtime_error("negative exponent");
  std::vector<int> slot(V, -1);
  for (int s = 0; s < S; ++s) slot[states.data()[s]] = s;
  // the monomials in the states, each with a parent of degree lower by one, shared by all points
  std::vector<std::vector<int> > mon(1, std::vector<int>(S, 0));
  std::vector<std::pair<int, int> > parent(1, {-1, -1});
  std::vector<int> termMon(T);
  // the index of each monomial, in the order of insertion; the layout accesses no Python object
  std::map<std::vector<int>, int> index;
  index[mon[0]] = 0;
  {
    py::gil_scoped_release relLayout;
    for (int t = 0; t < T; ++t) {
      std::vector<int> e(S, 0);
      for (int v = 0; v < V; ++v)
        if (slot[v] >= 0) e[slot[v]] = E[t * V + v];
      // insert e and the chain of parents of e
      std::vector<std::vector<int> > chain;
      std::vector<int> cur = e;
      int at = -1;
      while (true) {
        auto it = index.find(cur);
        if (it != index.end()) {
          at = it->second;
          break;
        }
        chain.push_back(cur);
        int a = 0;
        while (cur[a] == 0) ++a;
        cur[a] -= 1;
      }
      for (int c = (int)chain.size() - 1; c >= 0; --c) {
        // the variable by which the monomial exceeds the parent: the first nonzero entry, as in the descent above
        int a = 0;
        while (chain[c][a] == 0) ++a;
        mon.push_back(chain[c]);
        parent.push_back({at, a});
        at = (int)mon.size() - 1;
        index[chain[c]] = at;
      }
      termMon[t] = index[e];
    }
  }
  const int NM = (int)mon.size();
  std::vector<u64> C(T);
  for (int t = 0; t < T; ++t) C[t] = residue(coef.data()[t], md.p);
  std::vector<u64> invk(m + 2, 1), fact(m + 1, 1);
  for (int k = 1; k <= m + 1; ++k) invk[k] = md.inv((u64)k);
  for (int k = 1; k <= m; ++k) fact[k] = md.mul(fact[k - 1], (u64)k);
  py::array_t<i64> out({M, R * (m + 1)});
  i64* Rout = out.mutable_data();
  {
    py::gil_scoped_release rel;
    OmpGuard guard_;
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads > 0 ? threads : 1)
    for (int i = 0; i < M; ++i) {
      try {
        const i64* P = pts.data() + (size_t)i * V;
        std::vector<u64> ct(T);
        for (int t = 0; t < T; ++t) {
          u64 x = C[t];
          for (int v = 0; v < V && x; ++v) {
            int e = E[t * V + v];
            if (e && slot[v] < 0) x = md.mul(x, md.pow(residue(P[v], md.p), (u64)e));
          }
          ct[t] = x;
        }
        std::vector<std::vector<u64> > X(S, std::vector<u64>(m + 1, 0)), D(S, std::vector<u64>(m, 0));
        std::vector<std::vector<u64> > ser(NM, std::vector<u64>(m + 1, 0));
        for (int s = 0; s < S; ++s) X[s][0] = residue(P[states.data()[s]], md.p);
        ser[0][0] = 1;
        auto monOrder = [&](int k) {
          for (int j = 1; j < NM; ++j) {
            const std::vector<u64>& a = ser[parent[j].first];
            const std::vector<u64>& b = X[parent[j].second];
            u64 s = 0;
            for (int l = 0; l <= k; ++l) s = md.red(s + md.mul(a[l], b[k - l]));
            ser[j][k] = s;
          }
        };
        auto value = [&](int poly, int k) {
          u64 s = 0;
          for (i64 t = O[poly]; t < O[poly + 1]; ++t) s = md.red(s + md.mul(ct[t], ser[termMon[t]][k]));
          return s;
        };
        bool ok = true;
        std::vector<u64> q(m + 1, 0);
        for (int k = 0; k < m && ok; ++k) {
          monOrder(k);
          q[k] = value(S, k);
          if (k == 0 && q[0] == 0) ok = false;
          if (!ok) break;
          u64 iq = md.inv(q[0]);
          for (int s = 0; s < S; ++s) {
            u64 rest = 0;
            for (int l = 1; l <= k; ++l) rest = md.red(rest + md.mul(q[l], D[s][k - l]));
            D[s][k] = md.mul(md.sub(value(s, k), rest), iq);
            X[s][k + 1] = md.mul(D[s][k], invk[k + 1]);
          }
        }
        if (ok) monOrder(m);
        for (int r = 0; r < R && ok; ++r) {
          std::vector<u64> y(m + 1, 0);
          u64 e0 = value(S + 1 + 2 * r + 1, 0);
          if (e0 == 0) {
            ok = false;
            break;
          }
          u64 ie = md.inv(e0);
          for (int k = 0; k <= m; ++k) {
            u64 rest = 0;
            for (int l = 1; l <= k; ++l) rest = md.red(rest + md.mul(value(S + 2 + 2 * r, l), y[k - l]));
            y[k] = md.mul(md.sub(value(S + 1 + 2 * r, k), rest), ie);
            Rout[(size_t)i * R * (m + 1) + r * (m + 1) + k] = (i64)md.mul(y[k], fact[k]);
          }
        }
        if (!ok)
          for (int c = 0; c < R * (m + 1); ++c) Rout[(size_t)i * R * (m + 1) + c] = -1;
      } catch (...) {
        guard_.capture();
      }
    }
    guard_.rethrow();
  }
  return out;
}

void register_ioproj(py::module_& m) {
  m.def("io_lie_values", &lie_values, py::arg("exps"), py::arg("coef"), py::arg("off"), py::arg("states"),
        py::arg("points"), py::arg("m"), py::arg("p"), py::arg("threads") = 1);
  m.def("io_poly_eval", &poly_eval, py::arg("exps"), py::arg("coef"), py::arg("off"), py::arg("points"),
        py::arg("p"), py::arg("threads") = 1);
  m.def("io_kernel", &kernel, py::arg("A"), py::arg("p"), py::arg("threads") = 1);
  m.def("io_mono_matrix", &mono_matrix, py::arg("B"), py::arg("mons"), py::arg("p"), py::arg("threads") = 1);
  m.def("io_ratrec", &ratrec_columns, py::arg("ts"), py::arg("V"), py::arg("p"), py::arg("threads") = 1);
  m.def("io_series_monomials", &series_monomials, py::arg("S"), py::arg("mons"), py::arg("p"),
        py::arg("threads") = 1);
}
