#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <vector>
#include <cstdio>
#include <cmath>
#include <string>
#include <cstdlib>
using namespace std;
using u = uint32_t;
constexpr u FULL = (1u << 30) - 1;

inline u rot(u x, int s) { return ((x << s) & FULL) | (x >> (30 - s)); }
inline u refl(u x) {
  // Mirror the 30-bit ring about site zero, with no compiler-specific intrinsics.
  u y = x & 1u;
  for (int j = 1; j < 30; ++j)
    y |= ((x >> j) & 1u) << (30 - j);
  return y;
}
inline bool rep(u x) {
  if (x > FULL / 2)
    return false;
  u t = x;
  for (int i = 1; i < 30; i++) {
    t = rot(t, 1);
    if (t < x || FULL - t < x)
      return false;
  }
  t = refl(x);
  for (int i = 0; i < 30; i++) {
    if (t < x || FULL - t < x)
      return false;
    t = rot(t, 1);
  }
  return true;
}
inline vector<u> reps() {
  vector<u> out;
  out.reserve(1300000);
  for (u x = (1u << 15) - 1; x < (1u << 29);) {
    if (rep(x))
      out.push_back(x);
    u lo = x & -x, y = x + lo;
    x = y | ((x ^ y) >> (2 + countr_zero(lo)));
  }
  if (out.size() != 1297879) {
    fprintf(stderr, "bad reps %zu\n", out.size());
    abort();
  }
  return out;
}
