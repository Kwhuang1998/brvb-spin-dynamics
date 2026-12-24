#include "geometry.hpp"
#include <chrono>
#include <numeric>
#include <cassert>
#include <thread>
#include <atomic>
#include <filesystem>
constexpr int NS = 155117520;
constexpr int MASK = (1 << 21) - 1;
int c[31][17];
u low[32768], high[32768][16];
void comb() {
  for (int i = 0; i < 31; i++) {
    c[i][0] = 1;
    for (int j = 1; j <= min(16, i); j++)
      c[i][j] = c[i - 1][j - 1] + c[i - 1][j];
  }
  for (u t = 0; t < 32768; t++) {
    int k = 0;
    for (u r = t; r; r &= r - 1)
      low[t] += c[countr_zero(r)][++k];
    for (int l = 0; l <= 15 - k; l++) {
      int a = l;
      for (u r = t; r; r &= r - 1)
        high[t][l] += c[15 + countr_zero(r)][++a];
    }
  }
}
inline u indexof(u x) { return low[x & 32767] + high[x >> 15][popcount(x & 32767)]; }
struct GraphRow {
  u w, z, y[30];
};
int main() {
  comb();
  auto v = reps();
  vector<u> idx(NS, ~0u);
  vector<GraphRow> g(v.size());
  auto t0 = chrono::steady_clock::now();
  auto time = [&] {
    return chrono::duration<double>(chrono::steady_clock::now() - t0).count();
  };
  for (unsigned i = 0; i < v.size(); i++) {
    u x = v[i], count = 0;
    for (int r = 0; r <= 1; r++)
      for (int t = 0; t < 30; t++) {
        u z = rot(r ? refl(x) : x, t);
        count += z == x || FULL - z == x;
        u k = indexof(z);
        u code = i | ((t + 30 * r) << 21);
        idx[k] = code;
        idx[NS - 1 - k] = code | (1u << 27);
      }
    g[i].w = 120 / count;
  }
  long sum = 0;
  for (auto &h : g)
    sum += h.w;
  if (sum != NS || find(idx.begin(), idx.end(), ~0u) != idx.end())
    abort();
  printf("mapped all %ld configurations sec %.3f\n", sum, time());
  fflush(stdout);
  for (u i = 0; i < v.size(); i++) {
    auto &h = g[i];
    u x = v[i];
    h.z = 0;
    for (u b = x ^ rot(x, 1); b; b &= b - 1) {
      u p = b & -b;
      u z = x ^ p ^ rot(p, 29);
      u code = idx[indexof(z)];
      u y = v[code & MASK];
      u a = (code >> 21) & 63;
      y = rot(a >= 30 ? refl(y) : y, a % 30);
      if (code >> 27)
        y ^= FULL;
      if (z != y)
        abort();
      h.y[h.z++] = code;
    }
  }
  long flips = 0, raw = 0;
  for (auto &h : g) {
    flips += h.z * h.w;
    raw += h.z;
  }
  if (flips != 30L * 2 * c[28][14])
    abort();
  // Both arrays are needed for an independent calculation.
  filesystem::create_directories("bank");
  ofstream rb("bank/rep.bin", ios::binary);
  rb.write(reinterpret_cast<const char *>(v.data()), sizeof(u) * v.size());
  rb.close();
  if (!rb)
    abort();
  static_assert(sizeof(GraphRow) == 128);
  ofstream file("bank/rows.bin", ios::binary);
  file.write((char *)g.data(), 128 * g.size());
  file.close();
  if (!file)
    abort();
  printf("validated representatives=%zu edges=%ld with multiplicities=%ld sec %.3f\n",
         v.size(), raw, flips, time());
}
