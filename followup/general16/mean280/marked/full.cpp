// Independent continuous check at degree 26.
// Combine the three edge polynomials with the tensor before subdivision.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <source_location>
#include <omp.h>
using namespace std;
using Long = __int128;
using Small = int64_t;
using Grid = vector<Long>;
constexpr int M = 13, N = 2 * M, W = N + 1;
constexpr int count3 = W * W * W;
constexpr Small unit = Small(1) << 34;
constexpr Long limit = Long(1) << 92;
constexpr Long one = Long(1);
void require(bool b, source_location l = source_location::current()) {
  if (!b)
    throw runtime_error("invalid full-degree test at " + to_string(l.line()));
}
int read_index() {
  int a;
  require(bool(cin >> a));
  return a;
}
Long read_long() {
  string s;
  require(bool(cin >> s));
  Long y = 0;
  for (char c : s.substr(s[0] == '-')) {
    require('0' <= c && c <= '9');
    y = y * 10 + c - '0';
    require(y < limit);
  }
  return s[0] == '-' ? -y : y;
}
Long upper(Long p, Long q) { return p / q + (p % q > 0); }
Small lower(Long p, Long q) { return p / q - (p % q < 0); }
struct Price {
  Long a, b;
  int pos;
};
vector<Price> pts;
int load(int level = 0) {
  require(level <= 27);
  int split = read_index();
  require(split == 0 || split == 1);
  int k = int(pts.size());
  pts.push_back({read_long(), read_long(), -1});
  if (split) {
    load(level + 1);
    int right = load(level + 1);
    pts[k].pos = right;
  }
  return k;
}
struct Interval {
  // Actual t interval is [l/q,r/q] in units 1/unit.
  Long l, r, q;
  int at;
  Long start, finish;
  int width;
  int type;
  void branch(bool high) {
    Long middle = (l + r) / 2;
    require(middle * 2 == l + r);
    if (high)
      l = middle;
    else
      r = middle;
    if (pts[at].pos == -1) {
      Long z = upper(start + finish, 2);
      if (high)
        start = z;
      else
        finish = z;
    } else {
      at = high ? pts[at].pos : at + 1;
      start = pts[at].a;
      finish = pts[at].b;
    }
    --width;
  }
};
using Rect = array<Interval, 3>;
int bin[W][W];
Grid lift(Grid src) {
  // Elevate one axis from degree 13 to degree 26 by Vandermonde convolution.
  int n = M + 1;
  for (int dir = 0; dir < 3; dir++) {
    int block = src.size() / n;
    Grid dst(block * W);
    for (int p = 0; p < block; p++)
      for (int i = 0; i < W; i++) {
        Long val = 0;
        for (int j = max(0, i - M); j <= min(M, i); j++)
          val += src[j * block + p] * bin[M][j] * bin[M][i - j];
        dst[p * W + i] = upper(val, bin[N][i]);
      }
    src = move(dst);
  }
  return src;
}

struct State {
  Rect ranges;
  Grid data;
  int choice() const {
    int pos = -1;
    for (int j = 0; j < 3; j++) {
      auto &u = ranges[j];
      if (u.l == u.r || u.width <= 0)
        continue;
      if (pos < 0 || ranges[pos].width - 8 * ranges[pos].type < u.width - 8 * u.type)
        pos = j;
    }
    return pos;
  }
  bool sorted() const {
    for (int j = 0; j < 2; j++)
      if (ranges[j].type == ranges[j + 1].type && ranges[j].l > ranges[j + 1].r)
        return false;
    return true;
  }
  void halve(int pos, State &low, State &high) const {
    low.ranges = high.ranges = ranges;
    low.ranges[pos].branch(false);
    high.ranges[pos].branch(true);
    low.data.resize(count3);
    high.data.resize(count3);
    int step = pos == 0 ? W * W : pos == 1 ? W : 1;
    for (int s = 0; s < count3; s += step * W)
      for (int j = s; j < s + step; j++) {
        Long v[W];
        for (int k = 0; k < W; k++)
          v[k] = data[j + k * step];
        // Binomial sums without intermediate rounding.
        for (int m = 0; m < W; m++) {
          Long a = (one << m) - 1;
          low.data[j + m * step] = (v[0] + a) >> m;
          high.data[j + (N - m) * step] = (v[N - m] + a) >> m;
          for (int r = 0; r < N - m; r++)
            v[r] += v[r + 1];
        }
      }
  }
  bool pass() const {
    Long value[3][W];
    for (int j = 0; j < 3; j++) {
      const auto &h = ranges[j];
      for (int i = 0; i < W; i++)
        value[j][i] = upper((N - i) * h.start + i * h.finish, N);
    }
    for (int i = 0; i < W; i++)
      for (int j = 0; j < W; j++) {
        Long y = value[0][i] + value[1][j];
        for (int k = 0; k < W; k++) {
          if (data[(i * W + j) * W + k] + y + value[2][k] > 0)
            goto test;
        }
      }
    return true;
  test:
    // Replace -x^2 by its tangent at the rounded midpoint in every direction.
    // The resulting Gram upper bound is multi-affine. Evaluate it at the
    // control points, with 12/unit added for endpoint errors.
    Long X[3][W], cost[3][W];
    Long d = Long(N) * unit;
    Long beta = 4 * d * d * (d + 12 * N);
    for (int j = 0; j < 3; j++) {
      const auto &h = ranges[j];
      Long x = lower(h.l, h.q), y = lower(h.r, h.q);
      for (int i = 0; i < W; i++) {
        X[j][i] = (N - i) * x + i * y;
        cost[j][i] = (4 * X[j][i] * (x + y) - N * (x + y) * (x + y)) * N * d;
      }
    }
    bool possible = false;
    for (int i : {0, N})
      for (int j : {0, N})
        for (int k : {0, N})
          possible |=
              beta - cost[0][i] - cost[1][j] - cost[2][k] + 8 * X[0][i] * X[1][j] * X[2][k] >= 0;
    if (!possible)
      return true;
    Long num = 0, den = 1;
    for (int pass = 0; pass < 2; pass++)
      for (int i = 0; i < W; i++)
        for (int j = 0; j < W; j++) {
          Long y = value[0][i] + value[1][j];
          Long base = beta - cost[0][i] - cost[1][j], direction = 8 * X[0][i] * X[1][j];
          for (int k = 0; k < W; k++) {
            Long v = data[(i * W + j) * W + k] + y + value[2][k];
            if (!pass && v <= 0)
              continue;
            Long g = upper(base + direction * X[2][k] - cost[2][k], one << 64);
            require(-(one << 61) < g && g < (one << 61));
            if (v > (one << 63))
              return false;
            if (!pass) {
              if (g >= 0)
                return false;
              if (num * (-g) < den * v) {
                num = v;
                den = -g;
              }
            } else if (max(v, -(one << 63)) * den + g * num > 0)
              return false;
          }
        }
    return true;
  }
};
vector<State> tasks;
void seed(State &s, int left) {
  if (!s.sorted())
    return;
  int k = s.choice();
  if (left == 0 || k < 0) {
    tasks.push_back(move(s));
    return;
  }
  State a, b;
  s.halve(k, a, b);
  seed(a, left - 1);
  seed(b, left - 1);
}
long long walk(const State &s) {
  if (!s.sorted())
    return 0;
  if (s.pass())
    return 1;
  int k = s.choice();
  if (k < 0) {
    for (auto x : s.ranges)
      cerr << double(x.l) / double(x.q) / unit << " (" << double(x.start) / 17592186044416. << ") ";
    cerr << " T " << double(s.data[0]) / 17592186044416. << endl;
  }
  require(k >= 0);
  State a, b;
  s.halve(k, a, b);
  return 1 + walk(a) + walk(b);
}
int main() {
  for (int i = 0; i < W; i++) {
    bin[i][0] = bin[i][i] = 1;
    for (int j = 1; j < i; j++)
      bin[i][j] = bin[i - 1][j] + bin[i - 1][j - 1];
  }
  require(read_index() == M);
  Long a = read_index(), b = read_index(), c = read_index(), d = read_index();
  require(0 < a && a <= b && 0 < c && c <= d && a * d <= b * c && b <= 100000 && d <= 100000);
  array<Interval, 4> sides;
  Long pair[4][W];
  for (int i = 0; i < 4; i++) {
    for (auto &z : pair[i])
      z = read_long();
    int n = read_index();
    int root = load();
    require(n > 0 && root + n == int(pts.size()));
    sides[i] = {i < 2 ? -b * d * unit : a * d * unit,
                i < 2 ? a * d * unit : b * c * unit,
                b * d,
                root,
                pts[root].a,
                pts[root].b,
                34,
                i / 2};
  }
  for (int marks = 0; marks <= 3; marks++) {
    State s;
    int idx[3];
    for (int k = 0; k < 3; k++) {
      bool flag = k + marks >= 3;
      idx[k] = flag * 2 + (marks - flag == 2);
      s.ranges[k] = sides[idx[k]];
    }
    Grid src((M + 1) * (M + 1) * (M + 1));
    for (auto &x : src)
      x = read_long();
    s.data = lift(move(src));
    for (int i = 0; i < W; i++)
      for (int j = 0; j < W; j++)
        for (int k = 0; k < W; k++)
          s.data[(i * W + j) * W + k] += pair[idx[0]][i] + pair[idx[1]][j] + pair[idx[2]][k];
    tasks.clear();
    seed(s, 8);
    require(!tasks.empty());
    long long pieces = 0;
#pragma omp parallel for reduction(+ : pieces) schedule(dynamic, 1)
    for (int t = 0; t < int(tasks.size()); t++)
      pieces += walk(tasks[t]);
    cout << "full degree " << N << " marked " << marks << " tasks " << tasks.size() << " boxes "
         << pieces << endl;
  }
  string x;
  require(!(cin >> x));
  cout << "VERIFIED" << endl;
}
