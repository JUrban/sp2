// Check the additional row for a signed pair on two different positions.
#define CHARGED
#include "check.cpp"
int weight(int i) {
  int t = R[i][1] + R[i][2];
  return t == -2 ? 2 : (abs(t) == 1);
}
constexpr int start = 259;
// Generate symmetries fixing start and preserving the weights. Membership
// of every transformed vector, orthogonality and weights are checked.
vector<Perm> symmetries() {
  vector<Perm> sym;
  auto add = [&](Vec p, Vec sign) {
    need(set<int>(p.begin(), p.end()).size() == 16);
    Perm g;
    for (int i = 0; i < N; i++) {
      Vec y{};
      for (int j = 0; j < 16; j++) {
        need(abs(sign[j]) == 1 && 0 <= p[j] && p[j] < 16);
        y[j] = sign[j] * R[i][p[j]];
      }
      g[i] = idx.at(y);
      need(weight(g[i]) == weight(i));
    }
    need(g[start] == start);
    sym.push_back(g);
  };
  for (int s : {1, 2})
    for (int a : {4, 7, 8, 11, 12, 15})
      for (int b : {4, 7, 8, 11, 12, 15})
        if (a != b && (a ^ b) != 3) {
          Vec p{}, sign{};
          int x = 0;
          for (int j = 0; j < 16; j++) {
            p[j] = (j & 1 ? s : 0) ^ (j & 2 ? 3 ^ s : 0) ^ (j & 4 ? a : 0) ^ (j & 8 ? b : 0);
            sign[j] = (R[start][j] == R[start][p[j]]) ? 1 : -1;
            if (sign[j] < 0)
              x ^= j;
          }
          if (x)
            sign[x] *= -1;
          add(p, sign);
        }
  for (int mask = 1; mask < 128; mask++) {
    Vec p{}, sign{};
    int k = 0, x = 0;
    for (int j = 0; j < 16; j++) {
      p[j] = j;
      sign[j] = 1;
      if (j && !R[start][j] && (mask >> k++ & 1)) {
        sign[j] = -1;
        x ^= j;
      }
    }
    need(k == 7);
    if (!x)
      add(p, sign);
  }
  return sym;
}
int main() {
  initialize();
  need(weight(start) == 2);
  auto g = symmetries();
  vector<bool> left(N);
  for (int i = 0; i < N; i++)
    left[i] = weight(i) > 0 && prod[start][i] <= 0;
  for (int first : {9, 8, 1, 40, 41, 285, 301, 381, 795}) {
    need(left[first]);
    vector<int> candidates;
    for (int j = 0; j < N; j++)
      if (left[j] && prod[first][j] <= 0)
        candidates.push_back(j);
    // Exclude extensions before deleting any vertex from this orbit.
    cout << "Second vector " << first;
    Search{}.exclude(candidates, 17 - weight(start) - weight(first), true);
    vector<int> q{first};
    left[first] = false;
    for (size_t t = 0; t < q.size(); t++)
      for (auto &h : g) {
        int i = h[q[t]];
        if (left[i]) {
          left[i] = false;
          q.push_back(i);
        }
      }
    cout << "Orbit size " << q.size() << endl;
  }
  need(count(left.begin(), left.end(), true) == 0);
  cout << "PASS. At most sixteen including one extra per double negative." << endl;
}
