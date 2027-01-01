#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
struct Arc {
  int node, prev, k, m;
  double weight;
};
extern "C" double evaluate(int n, int r, int end, int na, const Arc *arcs,
                           int nnz, const Arc *coeff, const double *x,
                           double *grad, double penalty) {
  vector<double> Y(2 * n), dY(2 * n);
  double c[16][33], dc[16][33];
  for (int k = 0; k < 16; k++) {
    grad[k] = 0.;
    c[k][0] = 1;
    dc[k][0] = 0;
    c[k][1] = x[k];
    dc[k][1] = 1;
    for (int m = 2; m <= r; m++) {
      c[k][m] = 2 * x[k] * c[k][m - 1] - c[k][m - 2];
      dc[k][m] = 2 * (c[k][m - 1] + x[k] * dc[k][m - 1]) - dc[k][m - 2];
    }
  }
  for (int k = 0; k < 2; k++) {
    Y[k * n] = 1;
    for (int s = 0; s < na; s++) {
      auto a = arcs[s];
      Y[k * n + a.node] += a.weight * Y[k * n + a.prev] * c[k * 8 + a.k][a.m];
    }
  }
  double v = 0;
  for (int s = 0; s < nnz; s++) {
    auto a = coeff[s];
    v += a.weight * Y[a.node] * Y[n + a.prev];
    dY[a.node] += a.weight * Y[n + a.prev];
    dY[n + a.prev] += a.weight * Y[a.node];
  }
  for (int k = 0; k < 2; k++) {
    for (int s = na - 1; s >= 0; s--) {
      auto a = arcs[s];
      double d = a.weight * dY[k * n + a.node];
      dY[k * n + a.prev] += d * c[k * 8 + a.k][a.m];
      grad[k * 8 + a.k] += d * Y[k * n + a.prev] * dc[k * 8 + a.k][a.m];
    }
    if (penalty != 0) {
      double z = 0;
      for (int j = 8 * k; j < 8 * k + 8; j++)
        z += c[j][2] * c[j][2];
      if (z < 1.6) {
        v -= penalty * z;
        for (int j = 8 * k; j < 8 * k + 8; j++)
          grad[j] -= penalty * 2 * c[j][2] * dc[j][2];
      } else {
        v -= penalty * .25 * (8 - z);
        for (int j = 8 * k; j < 8 * k + 8; j++)
          grad[j] += penalty * .5 * c[j][2] * dc[j][2];
      }
    }
  }
  return v;
}
