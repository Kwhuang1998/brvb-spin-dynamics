#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <thread>
#include <vector>
// Loop projector on a periodic bipartite L by L lattice. Two fixed columnar
// singlet endpoints. Each half has m=L^2 p powers of sum_b (1/4 - S_i.S_j).
// Diagonal operators sample all antiparallel edges. Equal-time quantities are
// measured on the overlap of the two propagated VB states, not spin snapshots.
#ifndef LENGTH
#define LENGTH 24
#endif
constexpr int L = LENGTH, N = L * L;
static_assert(L >= 4 && L % 2 == 0, "use an even lattice of side at least 4");
struct P {
  std::mt19937_64 gen;
  uint64_t bits = 0;
  int left = 0;
  bool bit() {
    if (!left) {
      bits = gen();
      left = 64;
    }
    bool b = bits & 1;
    bits >>= 1;
    --left;
    return b;
  }
  int pick(int n) { return uint64_t(uint32_t(gen())) * n >> 32; }
  const int m, nt, bot, top;
  std::vector<int> op, ln;
  std::array<int, 2 * N> ends;
  std::array<int, N> spin, work, last, bra, ket, tmp, idx;
  std::array<int64_t, 4 * N> acc;
  P(int power, uint64_t seed)
      : gen(seed), m(N * power), nt(2 * m), bot(4 * nt), top(bot + N), op(nt), ln(top + N) {
    for (int i = 0; i < N; i++) {
      int x = i % L, y = i / L;
      ends[2 * i] = y * L + (x + 1) % L;
      ends[2 * i + 1] = (i + L) % N;
      spin[i] = (x + y) & 1;
      idx[i] = y * 2 * L + x;
    }
    for (int &v : op)
      v = pick(2 * N) * 2;
    acc.fill(0);
  }
  inline void join(int i, int j) {
    ln[i] = j;
    ln[j] = i;
  }
  void sweep() {
    work = spin;
    for (int i = 0; i < N; i++)
      last[i] = bot + i;
    for (int t = 0; t < nt; t++) {
      int b = op[t] / 2;
      if (op[t] & 1) {
        assert(work[b / 2] != work[ends[b]]);
        work[b / 2] ^= 1;
        work[ends[b]] ^= 1;
      } else {
        do
          b = pick(2 * N);
        while (work[b / 2] == work[ends[b]]);
        op[t] = 2 * b;
      }
      int i = b / 2, j = ends[b], h = t * 4;
      join(last[i], h);
      join(last[j], h + 1);
      last[i] = h + 2;
      last[j] = h + 3;
    }
    for (int i = 0; i < N; i++) {
      assert(work[i] != work[i ^ 1]);
      join(last[i], top + i);
    }
    for (int a = 0; a < top + N; a += 2) {
      if (ln[a] < 0)
        continue;
      int v = a;
      bool f = bit();
      do {
        int u = v & ~1;
        if (f) {
          if (u < bot)
            op[u / 4] ^= 1;
          else if (u < top) {
            spin[u - bot] ^= 1;
            spin[u - bot + 1] ^= 1;
          }
        }
        int z = ln[v ^ 1];
        assert(z >= 0);
        ln[u] = ln[u + 1] = -1;
        v = z;
      } while (v != a);
    }
  }
  inline void proj(std::array<int, N> &pair, int b) {
    int i = b / 2, j = ends[b], a = pair[i], c = pair[j];
    pair[a] = c;
    pair[c] = a;
    pair[i] = j;
    pair[j] = i;
  }
  void measure() {
    for (int i = 0; i < N; i++)
      bra[i] = ket[i] = i ^ 1;
    for (int t = 0; t < m; t++) {
      proj(ket, op[t] / 2);
      proj(bra, op[nt - 1 - t] / 2);
    }
    for (int i = 0; i < N; i++) {
      if (ket[i] < 0)
        continue;
      int k = i, n = 0;
      do {
        int j = ket[k];
        assert(j >= 0);
        tmp[n++] = idx[k];
        tmp[n++] = idx[j];
        ket[k] = ket[j] = -1;
        k = bra[j];
      } while (k != i);
      // count all ordered same-loop pairs by displacement before wrapping.
      for (int a = 0; a < n; a++) {
        auto ptr = acc.data() + 2 * N - tmp[a];
        for (int b = 0; b < n; b++)
          ptr[tmp[b]]++;
      }
    }
  }
  void dump(FILE *f) {
    int64_t arr[N] = {};
    for (int y = 1 - L; y < L; y++)
      for (int x = 1 - L; x < L; x++)
        arr[((y + L) % L) * L + (x + L) % L] += acc[2 * N + y * 2 * L + x];
    if (fwrite(arr, sizeof(int64_t), N, f) != N || fflush(f) != 0)
      std::abort();
    acc.fill(0);
  }
};
int main(int argc, char **argv) {
  if (argc != 8) {
    fprintf(stderr,
            "usage: projector power chains warmup blocks block_size output_prefix seed\n");
    return 2;
  }
  int power = atoi(argv[1]), chains = atoi(argv[2]), warm = atoi(argv[3]),
      blocks = atoi(argv[4]), bs = atoi(argv[5]);
  std::string prefix = argv[6];
  if (power < 1 || power > 1000 || chains < 1 || chains > 256 || warm < 0 || blocks < 1 ||
      bs < 1)
    return 2;
  auto start = std::chrono::steady_clock::now();
  std::vector<std::thread> v;
  for (int id = 0; id < chains; id++)
    v.emplace_back([=] {
      P sim(power, atoll(argv[7]) + id * 174179ull);
      FILE *f = fopen((prefix + "_" + std::to_string(id) + ".bin").c_str(), "wb");
      if (!f) {
        perror("opening output");
        std::abort();
      }
      for (int k = 0; k < warm; k++)
        sim.sweep();
      for (int ib = 0; ib < blocks; ib++) {
        for (int i = 0; i < bs; i++) {
          sim.sweep();
          sim.measure();
        }
        sim.dump(f);
        if (id == 0 && (ib == 0 || ib % 20 == 19 || ib + 1 == blocks))
          fprintf(stderr, "%s %d/%d  time %.2f sec\n", prefix.c_str(), ib + 1, blocks,
                  std::chrono::duration<double>(std::chrono::steady_clock::now() - start)
                      .count());
      }
      fclose(f);
    });
  for (auto &t : v)
    t.join();
}
