#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

// Spin-1/2, physical PBC, positive A->B singlets. Every matrix entry is
// independent. Compact samples store two permutations, not dense derivative
// vectors.
struct Chain {
  int L, M;
  std::mt19937_64 rng;
  std::vector<double> h;
  std::vector<int> p, q, ip, iq, la, lb;
  uint64_t proposed = 0, accepted = 0;
  Chain(int length, const double *matrix, uint64_t seed, int init)
      : L(length), M(length / 2), rng(seed), h(matrix, matrix + M * M), p(M),
        q(M), ip(M), iq(M), la(M), lb(M) {
    if (L < 4 || L % 2 || M > 256)
      throw std::runtime_error("even 4<=L<=512 required");
    for (double x : h)
      if (!(x > 0) || !std::isfinite(x))
        throw std::runtime_error("positive finite full AB matrix required");
    for (int a = 0; a < M; ++a)
      p[a] = q[a] = (a + (init % 2 ? M - 1 : 0)) % M;
    invert();
  }
  void invert() {
    for (int a = 0; a < M; ++a) {
      ip[p[a]] = a;
      iq[q[a]] = a;
    }
  }
  int integer(int n) { return int(rng() % uint64_t(n)); }
  double uniform() { return (rng() >> 11) * 0x1.0p-53; }
  bool same_loop(int i, int j) const {
    int a = i;
    do {
      if (a == j)
        return true;
      a = iq[p[a]];
    } while (a != i);
    return false;
  }
  double amplitude_ratio(int i, int j, bool ket) const {
    const auto &v = ket ? p : q;
    return (h[i * M + v[j]] / h[i * M + v[i]]) *
           (h[j * M + v[i]] / h[j * M + v[j]]);
  }
  void sweep() {
    for (int t = 0; t < 2 * L; ++t) {
      int i = integer(M), j;
      if (integer(10) < 8)
        j = (i + (integer(2) ? 1 : M - 1)) % M;
      else
        j = integer(M);
      if (i == j)
        continue;
      bool ket = integer(2);
      auto &v = ket ? p : q;
      auto &iv = ket ? ip : iq;
      int bi = v[i], bj = v[j];
      double ratio = amplitude_ratio(i, j, ket);
      ++proposed;
      double u = uniform();
      if (u > 2 * ratio)
        continue;
      ratio *= same_loop(i, j) ? 2. : .5;
      if (u >= ratio)
        continue;
      ++accepted;
      std::swap(v[i], v[j]);
      iv[bi] = j;
      iv[bj] = i;
    }
  }
  int label() {
    std::fill(la.begin(), la.end(), -1);
    int loops = 0;
    for (int i = 0; i < M; ++i)
      if (la[i] < 0) {
        int a = i;
        do {
          la[a] = loops;
          lb[p[a]] = loops;
          a = iq[p[a]];
        } while (a != i);
        ++loops;
      }
    return loops;
  }
  double energy() {
    label();
    int same = 0;
    for (int a = 0; a < M; ++a) {
      same += la[a] == lb[a];
      same += la[a] == lb[(a + M - 1) % M];
    }
    return -.75 * same / L;
  }
};

extern "C" {
void *rvb_full_create(int L, const double *h, uint64_t seed, int init) {
  try {
    return new Chain(L, h, seed, init);
  } catch (...) {
    return nullptr;
  }
}
void rvb_full_destroy(void *p) { delete static_cast<Chain *>(p); }
int rvb_full_sample(void *ptr, long long thermal, long long samples, int thin,
                    double *e, uint8_t *covers) {
  try {
    auto &s = *static_cast<Chain *>(ptr);
    if (thermal < 0 || samples < 1 || thin < 1)
      return 1;
    for (long long i = 0; i < thermal; ++i)
      s.sweep();
    for (long long i = 0; i < samples; ++i) {
      for (int t = 0; t < thin; ++t)
        s.sweep();
      e[i] = s.energy();
      for (int a = 0; a < s.M; ++a) {
        covers[(2 * i) * s.M + a] = s.p[a];
        covers[(2 * i + 1) * s.M + a] = s.q[a];
      }
    }
    return 0;
  } catch (...) {
    return 2;
  }
}
double rvb_full_acceptance(void *ptr) {
  auto &s = *static_cast<Chain *>(ptr);
  return s.proposed ? double(s.accepted) / s.proposed : 0.;
}
int rvb_full_cover(void *ptr, const int *p, const int *q, double *result) {
  auto &s = *static_cast<Chain *>(ptr);
  std::vector<int> a(p, p + s.M), b(q, q + s.M), c(a), d(b);
  std::sort(c.begin(), c.end());
  std::sort(d.begin(), d.end());
  for (int i = 0; i < s.M; ++i)
    if (c[i] != i || d[i] != i)
      return 1;
  s.p = a;
  s.q = b;
  s.invert();
  result[0] = s.energy();
  result[1] = s.label();
  return 0;
}
// Output: <n_p>, <n_q>, <e(n_p+n_q)>, <n_p*n_q> (diagonal only).
// Optional weights must sum to one; null means equal weights.
void rvb_full_moments(int M, long long n, const uint8_t *covers,
                      const double *e, const double *weights, double *out) {
  const int K = M * M;
  std::fill(out, out + 4 * K, 0.);
  for (long long s = 0; s < n; ++s) {
    const auto *p = covers + 2 * s * M, *q = p + M;
    double w = weights ? weights[s] : 1. / n;
    for (int a = 0; a < M; ++a) {
      int i = a * M + p[a], j = a * M + q[a];
      out[i] += w;
      out[K + j] += w;
      out[2 * K + i] += w * e[s];
      out[2 * K + j] += w * e[s];
      if (i == j)
        out[3 * K + i] += w;
    }
  }
}
// Symmetrized bra-ket cross moment applied to v; never a classical Fisher
// matrix.
void rvb_full_cross_apply(int M, long long n, const uint8_t *covers,
                          const double *weights, const double *v, double *out) {
  std::fill(out, out + M * M, 0.);
  for (long long s = 0; s < n; ++s) {
    const auto *p = covers + 2 * s * M, *q = p + M;
    double pv = 0, qv = 0;
    for (int a = 0; a < M; ++a) {
      pv += v[a * M + p[a]];
      qv += v[a * M + q[a]];
    }
    double w = .5 * (weights ? weights[s] : 1. / n);
    pv *= w;
    qv *= w;
    for (int a = 0; a < M; ++a) {
      out[a * M + p[a]] += qv;
      out[a * M + q[a]] += pv;
    }
  }
}
void rvb_full_logweights(int M, long long n, const uint8_t *covers,
                         const double *delta, double *out) {
  for (long long s = 0; s < n; ++s) {
    const auto *p = covers + 2 * s * M, *q = p + M;
    double value = 0;
    for (int a = 0; a < M; ++a)
      value += delta[a * M + p[a]] + delta[a * M + q[a]];
    out[s] = value;
  }
}
}
