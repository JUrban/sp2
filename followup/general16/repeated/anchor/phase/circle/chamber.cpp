// Explore covering the large part of the E8 chamber with opposite-step tests.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
using namespace std;
struct Point {
  double h[8], s[120];
  double norm;
};
int R[120][8], C[256][120], N[256];
int nc = 0;
long long visits = 0, stops = 0, used[257] = {};
double goal = 0.68, failed = 0;
int maxdepth = 28;
void init(Point &x) {
  x.norm = 0;
  for (double t : x.h)
    x.norm += t * t;
  for (int i = 0; i < 120; i++) {
    double t = 0;
    for (int j = 0; j < 8; j++)
      t += x.h[j] * R[i][j] / 2.;
    x.s[i] = min(abs(t), 1 - abs(t));
  }
}
bool test(double *m, int j, int k) {
  double p[120];
  int n = N[j];
  for (int i = 0; i < n; i++)
    p[i] = m[C[j][i]];
  sort(p, p + n);
  for (int i = 0; 2 * i < k; i++)
    if (p[n - k + i] + p[n - 1 - i] < .5 - 1e-10)
      return false;
  return true;
}
void solve(Point *V[], int d) {
  visits++;
  double mx = 0;
  for (int i = 0; i < 9; i++)
    mx = max(mx, V[i]->norm);
  if (mx <= goal * goal + 1e-12) {
    used[256]++;
    return;
  }
  double m[120];
  for (int j = 0; j < 120; j++)
    m[j] = V[0]->s[j];
  for (int i = 1; i < 9; i++)
    for (int j = 0; j < 120; j++)
      m[j] = min(m[j], V[i]->s[j]);
  for (int j = 0; j < nc; j++)
    if (test(m, j, j ? 54 : 81)) {
      used[j]++;
      return;
    }
  if (d == maxdepth) {
    stops++;
    if (sqrt(mx) > failed + 1e-8) {
      failed = sqrt(mx);
      if (stops < 5000)
        fprintf(stderr, "uncovered at %.7f after %lld\n", failed, visits);
    }
    return;
  }
  double v = -1;
  int a = 0, b = 1;
  for (int i = 0; i < 9; i++)
    for (int j = 0; j < i; j++) {
      double w = 0;
      for (int t = 0; t < 8; t++) {
        double z = V[i]->h[t] - V[j]->h[t];
        w += z * z;
      }
      if (w > v) {
        v = w;
        a = i;
        b = j;
      }
    }
  Point X;
  Point *A = V[a], *B = V[b];
  for (int i = 0; i < 8; i++)
    X.h[i] = (A->h[i] + B->h[i]) / 2;
  init(X);
  V[a] = &X;
  solve(V, d + 1);
  V[a] = A;
  V[b] = &X;
  solve(V, d + 1);
  V[b] = B;
}
int main(int argc, char **argv) {
  if (argc > 1)
    maxdepth = atoi(argv[1]);
  if (argc > 2)
    goal = atof(argv[2]);
  Point W[9], *V[9];
  for (auto &r : R)
    for (auto &u : r)
      cin >> u;
  for (int j = 0; j < 9; j++) {
    V[j] = &W[j];
    for (double &t : W[j].h)
      cin >> t;
    init(W[j]);
  }
  cin >> nc;
  if (argc > 3)
    nc = min(nc, atoi(argv[3]));
  for (int j = 0; j < nc; j++) {
    cin >> N[j];
    for (int i = 0; i < N[j]; i++)
      cin >> C[j][i];
  }
  solve(V, 0);
  printf("cut %.4f depth %d tests %d visits %lld uncovered %lld max %.8f\n",
         goal, maxdepth, nc, visits, stops, failed);
  for (int j = 0; j < 257; j++)
    if (used[j])
      printf("%d %lld\n", j, used[j]);
}
