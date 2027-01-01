// Floating point evaluation only. The coefficients in turn.py include
// normalization to an orthonormal basis at equal frames.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <vector>
using namespace std;
using Z = complex<double>;
using Field = vector<Z>;
using Layer = vector<Field>;
constexpr int B = 48;

extern "C" int spin(int top, int M, int n, const double *X, const double *coeff,
                    const int *pair, const double *w, double *out) {
  Layer a(top + 2), b(top + 2), c(top + 2);
  Z S[4][B];
  for (int v = 0; v < n; v += B) {
    int end = min(n - v, B);
    for (int k = 0; k < end; k++) {
      double x = X[v + k], y = X[n + v + k], z = X[2 * n + v + k],
             u = X[3 * n + v + k];
      S[0][k] = Z(.5 * (x + u), .5 * (y - z));
      S[1][k] = Z(.5 * (x - u), -.5 * (y + z));
      S[2][k] = conj(S[1][k]);
      S[3][k] = conj(S[0][k]);
    }
    const double *r = coeff;
    double *dest = out;
    b[0].assign(B, Z(1.));
    for (int d = 1; d <= top; d++) {
      for (int m = 0; m <= d / 2; m++) {
        int h = d - 2 * m + 1, step = (h == 1), q = m - step,
            H = h + 2 * step - 1;
        int width = h / 2 + ((h % 2) && !(m % 2));
        Field &L = c[m];
        L.resize(h * h * B);
        for (int i = 0; i < h; i++) {
          int t = i + step;
          for (int j = 0; j < h; j++) {
            int f = j + step;
            auto p = L.data() + (i * h + j) * B;
            fill(p, p + end, Z(0));
            for (int k = 0; k < 2; k++)
              for (int l = 0; l < 2; l++) {
                double u = r[4 * i + k] * r[4 * j + l];
                if (u == 0)
                  continue;
                int index = ((t - k) * H + f - l) * B;
                auto base = b[q].data() + index;
                auto cross = S[2 * k + l];
                for (int s = 0; s < end; s++)
                  p[s] += base[s] * cross[s] * u;
              }
            double u = r[4 * i + 2] * r[4 * j + 2];
            if (u != 0) {
              auto base = a[q].data() + ((t - 1) * (H - 1) + f - 1) * B;
              for (int s = 0; s < end; s++)
                p[s] -= base[s] * u;
            }
            u = r[4 * i + 3] * r[4 * j + 3];
            if (u != 0) {
              auto base = a[q - 1].data() + (t * (H + 1) + f) * B;
              for (int s = 0; s < end; s++)
                p[s] -= base[s] * u;
            }
          }
        }
        if (width) {
          for (int i = 0; i < width; i++)
            for (int j = 0; j < width; j++) {
              auto p = L.data() + (i * h + j) * B;
              auto p2 = L.data() + (i * h + h - 1 - j) * B;
              double z = ((2 * i + 1 == h) ? sqrt(.5) : 1.) *
                         ((2 * j + 1 == h) ? sqrt(.5) : 1.);
              double sign = (m % 2) ? -1. : 1.;
              for (int s = 0; s < end; s++) {
                int k = v + s;
                const int pos = M ? pair[k] : k;
                dest[(pos * width + i) * width + j] +=
                    z * (p[s].real() + sign * p2[s].real()) * (M ? w[k] : 1.);
              }
            }
          dest += (M ? M * M : n) * width * width;
        }
        r += 4 * h;
      }
      a.swap(b);
      b.swap(c);
    }
  }
  return 0;
}
