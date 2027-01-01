// Rounded integer Schur complements. Updates are made with signed
// 128-bit temporaries, including the division and diagonal allowance.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using I = int64_t;
using wide = __int128;
int main() {
  ios::sync_with_stdio(false);
  cin.tie(nullptr);
  int n, p, q, count = 0;
  I least = INT64_MAX;
  while (true) {
    cin >> p;
    assert(cin);
    if (p < 0)
      break;
    cin >> q >> n;
    assert(cin && q >= 0 && q <= p && n > 0 && n <= 1024);
    vector<I> A(n * n);
    auto at = [&](int i, int j) -> I & { return A[i * n + j]; };
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++)
        cin >> at(i, j);
    assert(cin);
    for (int i = 0; i < n; i++) {
      const I d = at(i, i);
      if (d <= 0) {
        cerr << "bad pivot " << p << ' ' << q << ' ' << n << ' ' << i << ' '
             << d << '\n';
        return 1;
      }
      least = min(least, d);
      for (int j = i + 1; j < n; j++) {
        wide a = -wide(at(j, i));
        for (int k = i + 1; k <= j; k++) {
          // Round towards zero, error < 1 on each entry.
          wide v = wide(at(j, k)) + (a * at(k, i)) / d;
          if (k == j)
            v -= n - i - 1;
          assert(v >= INT64_MIN && v <= INT64_MAX);
          at(j, k) = I(v);
        }
      }
    }
    count++;
    if (p % 20 == 0 && !q)
      cout << "through first part " << p << " second part 0, least pivot "
           << least << endl;
  }
  cout << "matrices " << count << " least pivot " << least << endl;
  return 0;
}
