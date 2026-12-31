#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <map>
#include <vector>
using namespace std;
using P = vector<int>;
int main() {
  vector<int> C, I(256, 4096);
  for (int a = 0; a < 8; ++a) {
    int c = 0;
    for (unsigned x = 0; x < 8; ++x)
      c |= (popcount(x & a) % 2) << x;
    I[c] = C.size();
    C.push_back(c);
    I[255 - c] = C.size();
    C.push_back(255 - c);
  }
  auto norm = [&](int i) {
    return popcount(unsigned(C[i >> 8])) / 4 +
           popcount(unsigned(i & 255 & ~C[i >> 8]));
  };
  vector<P> G;
  for (int g = 0; g < 4; ++g) {
    P A(4096);
    for (int v = 0; v < 4096; ++v) {
      int c = C[v >> 8], b = v & 255;
      if (!g)
        A[v] = v ^ (c & 1);
      else {
        int d = 0, j = 0;
        for (int k = 0; k < 8; ++k) {
          int z = g == 1   ? (k ^ 1)
                  : g == 2 ? (((k << 1) | (k >> 2)) & 7)
                           : (k ^ ((k & 1) << 1));
          d |= (c >> k & 1) << z;
          j |= (b >> k & 1) << z;
        }
        A[v] = (I[d] << 8) + j;
      }
      assert(A[v] < 4096 && norm(A[v]) == norm(v));
    }
    G.push_back(A);
  }
  vector<uint16_t> T(4096 * 4096);
  P rep, num;
  for (int v = 0; v < 4096 * 4096; ++v)
    if (!T[v]) {
      P Q{v};
      rep.push_back(v);
      T[v] = rep.size();
      for (int i = 0; i < int(Q.size()); ++i) {
        int u = Q[i];
        for (auto &g : G) {
          int w = (g[u >> 12] << 12) + g[u & 4095];
          if (!T[w]) {
            T[w] = T[v];
            Q.push_back(w);
          }
        }
      }
      num.push_back(Q.size());
    }
  int n = rep.size();
  printf("%d ordered triple orbits\n", n);
  P X(n), Y(n), Z(n);
  int z = 0;
  vector<P> S;
  for (int v : rep) {
    int a = v >> 12, b = v & 4095;
    X[z] = norm(a);
    Y[z] = norm(b);
    Z[z] = norm(a ^ b);
    P p;
    for (int j : {v, b * 4096 + a, (a ^ b) * 4096 + b, b * 4096 + (a ^ b),
                  a * 4096 + (a ^ b), (a ^ b) * 4096 + a})
      p.push_back(T[j] - 1);
    S.push_back(p);
    z++;
  }
  int m = 0, k = 0;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= i; ++j) {
      if (X[i] + X[j] < 4 || Y[i] + Y[j] < 4 || Z[i] + Z[j] < 4)
        continue;
      m++;
      bool good = true;
      for (int t = 1; t < 6; t++) {
        int a = S[i][t], b = S[j][t];
        if (a < b)
          swap(a, b);
        if (a < i || (a == i && b < j))
          good = false;
      }
      k += good;
    }
  printf("%d %d unordered legal triple variables\n", m, k);
  auto f = fopen("star.dat", "wb");
  fwrite(&n, 4, 1, f);
  for (auto &A : {C, num, rep})
    fwrite(A.data(), 4, A.size(), f);
  for (auto &A : S)
    fwrite(A.data(), 4, A.size(), f);
  fwrite(T.data(), 2, T.size(), f);
  fclose(f);
}
