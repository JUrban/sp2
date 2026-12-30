#include <algorithm>
#include <array>
#include <atomic>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
#include <omp.h>
using namespace std;
using Z = __int128;
using I = int64_t;
constexpr I U = I(1) << 35;
constexpr int MAXD = 16;
constexpr int levels = 99;
constexpr Z lim = Z(1) << 92;
using Line = array<Z, 2 * MAXD + 1>;
using Tensor = vector<Z>;
int d;
I a, b, c, f;
atomic<unsigned long long> used{}, planes{}, failures{};
atomic<bool> stop{false};
void check(bool x) {
  if (!x) {
    cerr << "internal failure\n";
    abort();
  }
}
Z up(Z a, Z b) { return a / b + (a % b > 0); }
Z down(Z a, Z b) { return a / b - (a % b < 0); }
Z half(Z a) { return (a + 1) >> 1; }
I integer() {
  I x;
  check(bool(cin >> x));
  return x;
}
Z big() {
  string s;
  check(bool(cin >> s));
  Z x = 0;
  for (int j = s.at(0) == '-'; j < int(s.size()); j++) {
    check(s[j] >= '0' && s[j] <= '9');
    x = 10 * x + s[j] - '0';
    check(x < lim);
  }
  return s[0] == '-' ? -x : x;
}
struct Node {
  Z l, r;
  int left = -1, right = -1;
};
struct Tree {
  Line main{};
  vector<Node> nodes;
  int read(int depth = 0) {
    check(depth <= 30);
    I e = integer();
    check(e == 0 || e == 1);
    int j = nodes.size();
    nodes.push_back(Node{big(), big()});
    if (e) {
      int p = read(depth + 1), q = read(depth + 1);
      nodes[j].left = p;
      nodes[j].right = q;
    }
    return j;
  }
};
array<Tree, 4> tree;

struct Axis {
  I l = 0, r = U;
  int marked, kind, index = 0;
  Z low, high;
  Line main{};
  void bind() {
    const auto &h = tree[kind].nodes[index];
    low = h.l;
    high = h.r;
  }
  I param(I t) const {
    if (!marked)
      return -U + down(Z(a + b) * t, b);
    return down(Z(a) * f * (U - t) + Z(c) * b * t, Z(f) * b);
  }
  pair<I, I> range() const { return {param(l), param(r)}; }
  bool fixed() const { return marked && a * f == b * c; }
  void halves(Axis &x, Axis &y) const {
    check(l < r && (l + r) % 2 == 0);
    x = y = *this;
    x.r = y.l = (l + r) / 2;
    const auto &node = tree[kind].nodes[index];
    if (node.left < 0) {
      x.high = y.low = half(low + high);
    } else {
      x.index = node.left;
      y.index = node.right;
      x.bind();
      y.bind();
    }
    Line v = main;
    for (int i = 0; i <= 2 * d; i++) {
      int h = 2 * d - i;
      x.main[i] = v[0];
      y.main[h] = v[h];
      for (int j = 0; j < h; j++)
        v[j] = half(v[j] + v[j + 1]);
    }
  }
  Line upper() const {
    Z C = 0;
    for (int i = 1; i < 2 * d; i++)
      C = max(C, 2 * main[i] - main[i - 1] - main[i + 1]);
    Line w{};
    for (int i = 0; i <= d; i++) {
      w[i] = main[2 * i] + up(C * i * (d - i), d - 1) + up(low * (d - i) + high * i, d);
    }
    return w;
  }
};
struct Box {
  array<Axis, 3> side;
  int depth = 0;
  bool possible() const {
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        if (i < j && side[i].marked == side[j].marked && side[i].l > side[j].r)
          return false;
    array<pair<I, I>, 3> m;
    Z top = Z(U) * U;
    for (int i = 0; i < 3; i++) {
      auto [l, r] = side[i].range();
      r = min(U, r + 1);
      m[i] = {l, r};
      if (l > 0)
        top -= Z(l) * l;
      else if (r < 0)
        top -= Z(r) * r;
    }
    Z val = -Z(U) * U * U;
    for (I x : {m[0].first, m[0].second})
      for (I y : {m[1].first, m[1].second})
        for (I z : {m[2].first, m[2].second})
          val = max(val, Z(x) * y * z);
    return top * U + 2 * val >= 0;
  }
  int choose() const {
    int q = -1;
    I best = 0;
    for (int i = 0; i < 3; i++) {
      const Axis &a = side[i];
      I width = a.r - a.l;
      if (width <= 1 || a.fixed())
        continue;
      if (a.marked == 0)
        width *= 512;
      if (width > best) {
        best = width;
        q = i;
      }
    }
    return q;
  }
  void halves(int axis, Box &x, Box &y) const {
    x.depth = y.depth = depth + 1;
    x.side = y.side = side;
    side[axis].halves(x.side[axis], y.side[axis]);
  }
  bool dominates(const Tensor &t) const {
    array<Line, 3> w;
    for (int i = 0; i < 3; i++)
      w[i] = side[i].upper();
    int idx = 0;
    for (int i = 0; i <= d; i++)
      for (int j = 0; j <= d; j++) {
        Z u = w[0][i] + w[1][j];
        for (int k = 0; k <= d; k++)
          if (t[idx++] + u + w[2][k] > 0)
            goto gram;
      }
    return true;
  gram:
    Z X[3][MAXD + 1], S[3][MAXD + 1];
    const Z D = Z(d) * U;
    for (int i = 0; i < 3; i++) {
      auto [h, j] = side[i].range();
      for (int k = 0; k <= d; k++) {
        X[i][k] = Z(d - k) * h + Z(k) * j;
        S[i][k] = (Z(h) * h * (d - k) * (d - k - 1) + Z(j) * j * k * (k - 1) +
                   2 * Z(j) * h * k * (d - k)) *
                  D * d;
      }
    }
    Z num = 0, den = 1, hn = 0, hd = 0;
    const Z delta = (d - 1) * D * D * (D + 12 * d);
    const Z maxval = Z(1) << 64;
    idx = 0;
    for (int i = 0; i <= d; i++)
      for (int j = 0; j <= d; j++) {
        Z u = w[0][i] + w[1][j];
        Z p = delta - S[0][i] - S[1][j], q = 2 * (d - 1) * X[0][i] * X[1][j];
        for (int k = 0; k <= d; k++) {
          Z g = up(p + q * X[2][k] - S[2][k], Z(1) << 64);
          Z v = max(-maxval, t[idx++] + u + w[2][k]);
          if (v > 0) {
            if (g >= 0 || v > maxval)
              return false;
            if (num * (-g) < den * v) {
              num = v;
              den = -g;
            }
          } else if (g > 0 && (hd == 0 || hn * g > -v * hd)) {
            hn = -v;
            hd = g;
          }
          if (hd > 0 && hn * den < num * hd)
            return false;
        }
      }
    ++planes;
    return true;
  }
};
void split(const Tensor &t, Tensor &x, Tensor &y, int axis) {
  int n = d + 1, z = n * n * n;
  int h = axis == 0 ? n * n : axis == 1 ? n : 1;
  x.resize(t.size());
  y.resize(t.size());
  for (int p = 0; p < z; p += h * n)
    for (int i = p; i < p + h; i++) {
      Z a[MAXD + 1];
      for (int j = 0; j < n; j++)
        a[j] = t[j * h + i];
      for (int j = 0; j < n; j++) {
        int k = d - j;
        x[i + j * h] = a[0];
        y[i + k * h] = a[k];
        for (int s = 0; s < k; s++)
          a[s] = half(a[s] + a[s + 1]);
      }
    }
}
bool visit(const Tensor &t, const Box &b) {
  if (stop)
    return false;
  if (!b.possible())
    return true;
  auto ctr = ++used;
  if (ctr % 200000 == 0 && getenv("REPORT")) {
    cerr << "progress " << ctr << " level " << b.depth << " plane " << planes << endl;
  }
  if (b.dominates(t))
    return true;
  int axis = b.choose();
  if (axis < 0 || b.depth >= levels || (getenv("COLLECT") && b.depth >= atoi(getenv("COLLECT")))) {
    ++failures;
#pragma omp critical
    {
      cerr.precision(17);
      cerr << "unresolved box " << b.depth;
      for (auto &s : b.side)
        cerr << " " << s.marked << "@" << double(s.param((s.l + s.r) / 2)) / U;
      cerr << endl;
    }
    if (getenv("COLLECT"))
      return true;
    stop = true;
    return false;
  }
  static thread_local array<Tensor, levels> left, right;
  Tensor &p = left[b.depth], &q = right[b.depth];
  split(t, p, q, axis);
  Box u{}, v{};
  b.halves(axis, u, v);
  return visit(p, u) && visit(q, v);
}
struct Job {
  Tensor array;
  Box box;
};
vector<Job> jobs;
void initial(Tensor &t, const Box &b) {
  if (!b.possible())
    return;
  int axis = b.choose();
  if (axis < 0 || b.depth == 9) {
    jobs.push_back(Job{move(t), b});
    return;
  }
  Tensor p, q;
  Box u{}, v{};
  b.halves(axis, u, v);
  split(t, p, q, axis);
  initial(p, u);
  initial(q, v);
}
int main() {
  d = integer();
  check(d >= 6 && d <= MAXD);
  a = integer();
  b = integer();
  c = integer();
  f = integer();
  check(0 < a && a <= b && b <= 100000 && 0 < c && c <= f && f <= 100000 && a * f <= b * c);
  for (auto &v : tree) {
    for (int i = 0; i <= 2 * d; i++)
      v.main[i] = big();
    I n = integer();
    check(n > 0 && n < 1000000);
    v.read();
    check(I(v.nodes.size()) == n);
  }
  for (int i = 0; i <= 3; i++) {
    Box h{};
    for (int k = 0; k < 3; k++) {
      Axis &r = h.side[k];
      r.marked = (k >= 3 - i);
      int both = (i - r.marked == 2);
      r.kind = 2 * r.marked + both;
      r.main = tree[r.kind].main;
      r.bind();
    }
    Tensor t((d + 1) * (d + 1) * (d + 1));
    for (auto &x : t)
      x = big();
    jobs.clear();
    initial(t, h);
    check(!jobs.empty());
    int passed = 0;
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : passed)
    for (int j = 0; j < int(jobs.size()); j++)
      if (visit(jobs[j].array, jobs[j].box))
        ++passed;
    cout << "marked " << i << " tasks " << jobs.size() << " boxes " << used << " Gram " << planes
         << endl;
    check(!stop && passed == int(jobs.size()) && (failures == 0 || getenv("COLLECT")));
  }
  string z;
  check(!(cin >> z));
  if (getenv("COLLECT"))
    return 2;
  cout << "PASS" << endl;
}
