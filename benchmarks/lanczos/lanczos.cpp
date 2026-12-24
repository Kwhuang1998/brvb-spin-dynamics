#define ACCELERATE_NEW_LAPACK
#ifdef __APPLE__
#include <Accelerate/Accelerate.h>
#else
extern "C" void dstev_(char *, int *, double *, double *, double *, int *, double *, int *);
#endif
#include "geometry.hpp"
#include <chrono>
#include <filesystem>
#include <thread>
#include <numeric>
#include <iostream>
#include <iomanip>
#include <cassert>
using Clock = chrono::steady_clock;
constexpr int NC = 1297879, MASK = (1 << 21) - 1;
struct GraphRow {
  u w, z, y[30];
};
struct Z {
  double x = 0, y = 0;
};
using Vec = vector<Z>;
int nt = 4;
vector<GraphRow> g(NC);
vector<u> v(NC);
double ar[128], ai[128], br[128], bi[128];
auto t0 = Clock::now();
double sec() { return chrono::duration<double>(Clock::now() - t0).count(); }
Z root(int i) {
  i = (i % 30 + 30) % 30;
  if (i == 0)
    return {1, 0};
  if (i == 15)
    return {-1, 0};
  return {cos(acos(-1.) * (i > 15 ? i - 30 : i) / 15.),
          sin(acos(-1.) * (i > 15 ? i - 30 : i) / 15.)};
}
template <class T> void readbin(const string &path, vector<T> &a) {
  ifstream f(path, ios::binary);
  if (!f) {
    cerr << "Missing " << path << ", first run the graph builder.\n";
    exit(2);
  }
  f.read((char *)a.data(), a.size() * sizeof(T));
  if (!f)
    abort();
}
template <typename F> double reduce(F func) {
  vector<thread> th;
  double ret[16] = {};
  for (int h = 0; h < nt; h++)
    th.emplace_back([&, h] {
      double sum = 0;
      for (int r = NC * h / nt; r < NC * (h + 1) / nt; r++) {
        sum += func(r);
      }
      ret[h] = sum;
    });
  for (auto &t : th)
    t.join();
  return accumulate(ret, ret + nt, 0.);
}
void set_mode(int n) {
  for (int z = 0; z < 128; z++) {
    auto p = root((n + 15) * ((z & 63) % 30));
    int sg = (n == 0 && z >= 64) ? -1 : 1, co = (z & 63) >= 30 ? -1 : 1;
    ar[z] = sg * p.x;
    ai[z] = sg * p.y;
    br[z] = -co * ai[z];
    bi[z] = co * ar[z];
  }
}
double dot(const Vec &a, const Vec &b) {
  return reduce([&](int i) { return (a[i].x * b[i].x + a[i].y * b[i].y) * g[i].w; });
}
void apply(const Vec &x, Vec &y, bool ground) {
  reduce([&](int i) {
    const auto &h = g[i];
    double a = (15. - h.z) * x[i].x, b = (15. - h.z) * x[i].y;
    if (ground) {
      for (u j = 0; j < h.z; j++) {
        u y = h.y[j];
        a += ar[y >> 21] * x[y & MASK].x;
      }
    } else {
      for (u j = 0; j < h.z; j++) {
        u y = h.y[j];
        u tag = y >> 21;
        auto w = x[y & MASK];
        a += ar[tag] * w.x + br[tag] * w.y;
        b += ai[tag] * w.x + bi[tag] * w.y;
      }
    }
    y[i] = {.5 * a, .5 * b};
    return 0.;
  });
}
double step(Vec &p, Vec &x, Vec &y, double a, double b) {
  double norm = reduce([&](int i) {
    y[i].x -= a * x[i].x + b * p[i].x;
    y[i].y -= a * x[i].y + b * p[i].y;
    return g[i].w * (y[i].x * y[i].x + y[i].y * y[i].y);
  });
  double t = sqrt(norm);
  if (t < 1e-14 || !isfinite(t))
    abort();
  double inv = 1 / t;
  reduce([&](int i) {
    y[i].x *= inv;
    y[i].y *= inv;
    return 0.;
  });
  swap(p, x);
  swap(x, y);
  return t;
}
Vec ground() {
  set_mode(0);
  Vec x(NC), p(NC), y(NC), gs(NC);
  int i0 = lower_bound(v.begin(), v.end(), 0x15555555) - v.begin();
  if (i0 >= NC || v[i0] != 0x15555555 || g[i0].w != 2)
    abort();
  x[i0].x = 1. / sqrt(2.);
  vector<double> a, b, vec;
  double em = 0.;
  for (int i = 0; i < 130; i++) {
    apply(x, y, true);
    double al = dot(x, y);
    a.push_back(al);
    b.push_back(step(p, x, y, al, i ? b[i - 1] : 0.));
    if (i >= 30 && i % 3 == 0) {
      int n = i + 1, info = 0;
      vector<double> d = a, e = b, tmp(2 * n);
      vec.resize(n * n);
      char job = 'V';
      dstev_(&job, &n, d.data(), e.data(), vec.data(), &n, tmp.data(), &info);
      if (info)
        abort();
      em = d[0];
      double res = abs(vec[i]) * b.back();
      if (i % 12 == 0 || res < 1e-12) {
        printf("ED GS step %d E=%.14g res=%.3g elapsed %.2fs\n", i + 1, em, res, sec());
        fflush(stdout);
      }
      if (res < 1e-12)
        break;
    }
  }
  if (a.size() >= 130)
    abort();
  fill(x.begin(), x.end(), Z{});
  fill(p.begin(), p.end(), Z{});
  x[i0].x = 1. / sqrt(2.);
  for (size_t i = 0; i < a.size(); i++) {
    reduce([&](int j) {
      gs[j].x += vec[i] * x[j].x;
      return 0.;
    });
    if (i + 1 < a.size()) {
      apply(x, y, true);
      step(p, x, y, a[i], i ? b[i - 1] : 0.);
    }
  }
  double norm = sqrt(dot(gs, gs));
  for (auto &z : gs)
    z.x /= norm;
  apply(gs, y, true);
  double E = dot(gs, y);
  double err = sqrt(reduce([&](int i) {
    double t = y[i].x - E * gs[i].x;
    return g[i].w * t * t;
  }));
  printf("GS E=%.15g E/L=%.15g residual=%.3g elapsed %.2fs\n", E, E / 30, err, sec());
  fflush(stdout);
  if (err > 1e-9 || abs(E - em) > 1e-10)
    abort();
  ofstream o("bank/ground.bin", ios::binary);
  o.write((char *)gs.data(), gs.size() * sizeof(Z));
  o.close();
  if (!o)
    abort();
  ofstream meta("matrices/ed_gs.txt");
  meta << setprecision(17) << E << " " << err << " " << a.size() << "\n";
  return gs;
}
int main(int argc, char **argv) {
  if (argc < 4) {
    cerr << "usage: lanczos THREADS STEPS n [n ...] (odd n=3..15)\n";
    return 2;
  }
  for (int arg = 3; arg < argc; arg++) {
    int n = atoi(argv[arg]);
    if (n < 3 || n > 15 || n % 2 == 0)
      return 2;
  }
  filesystem::create_directories("matrices");
  nt = atoi(argv[1]);
  int iters = atoi(argv[2]);
  if (iters < 1 || iters > 4096)
    return 2;
  if (nt < 1 || nt > 16)
    return 2;
  readbin("bank/rep.bin", v);
  readbin("bank/rows.bin", g);
  // An ED comparison must never report success from a previous executable's files.
  Vec gs = ground();
  double E;
  ifstream file("matrices/ed_gs.txt");
  file >> E;
  if (!file)
    abort();
  for (int arg = 3; arg < argc; arg++) {
    int n = atoi(argv[arg]);
    set_mode(n);
    string path = "matrices/ed_" + to_string(n) + "_" + to_string(iters) + ".txt";
    Vec x(NC), p(NC), y(NC);
    Z phases[30];
    for (int i = 0; i < 30; i++)
      phases[i] = root(n * i);
    for (int r = 0; r < NC; r++) {
      Z z;
      for (u h = v[r]; h; h &= h - 1) {
        auto a = phases[countr_zero(h)];
        z.x += a.x;
        z.y += a.y;
      }
      x[r] = {z.x * gs[r].x / sqrt(30.), z.y * gs[r].x / sqrt(30.)};
    }
    double s = dot(x, x);
    for (auto &z : x) {
      z.x /= sqrt(s);
      z.y /= sqrt(s);
    }
    ofstream out(path + ".tmp");
    out << setprecision(17);
    out << s << " " << E << "\n";
    double beta = 0;
    for (int i = 0; i < iters; i++) {
      apply(x, y, false);
      double alpha = dot(x, y);
      if (!i) {
        double err = s * (alpha - E) + 2 * E / (3 * 30) * (1 - root(n).x);
        printf("ED n=%d Szz=%.12g fsum_err=%.3g elapsed %.2fs\n", n, s, err, sec());
        fflush(stdout);
        if (abs(err) > 1e-9)
          abort();
      }
      beta = step(p, x, y, alpha, beta);
      out << alpha - E << " " << beta << "\n";
    }
    out.close();
    if (!out)
      abort();
    filesystem::rename(path + ".tmp", path);
    printf("ED n=%d completed %d steps elapsed %.2fs\n", n, iters, sec());
    fflush(stdout);
  }
  return 0;
}
