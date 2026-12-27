// Integer bound for the squared covering distance in D16+ and E8 + E8.
// Count ordered tuples by sweeping bins in increasing order. Output one
// histogram per block size and parity pair. See check.py for combination.
#include <cassert>
#include <iostream>
#include <vector>

using Count = __uint128_t;
using std::vector;
constexpr int B = 64;
constexpr int dim = 16;
constexpr int side = (dim + 3) * B + 1;
constexpr int sq(int x) { return x * x; }
constexpr int cost(int x) { return (x + B - 1) / B; }
int choose[dim + 1][dim + 1] = {};

void decimal(Count v) {
    if (v >= 10) decimal(v / 10);
    std::cout << int(v % 10);
}

void block(int n, int p, int q) {
    vector<vector<Count>> d(n + 1);
    for (int j = 0; j <= n; ++j) {
        d[j].resize(((j + 3) * B + 1) * side);
    }
    d[0][0] = 1;
    for (int i = 0; i < B; ++i) {
        // Descending j prevents using this bin again.
        for (int j = n - 1; j >= 0; --j) {
            int dx[dim + 1], dy[dim + 1];
            for (int c = 1; c <= n - j; ++c) {
                int x = c * sq(i + 1);
                int y = c * sq(B - i);
                // Replace a single extreme coordinate when parity is odd.
                if (p && j + c == n) x += sq(2 * B - i) - sq(i + 1);
                if (q && j == 0) y += sq(B + 1 + i) - sq(B - i);
                dx[c] = cost(x);
                dy[c] = cost(y);
            }
            // No correction yet to the integer cost before j reaches n.
            for (int a = 0; a <= j * B; ++a) {
                for (int b = 0; b <= (j + 3 * q) * B; ++b) {
                    const Count w = d[j][a * side + b];
                    if (!w) continue;
                    for (int c = 1; c <= n - j; ++c) {
                        int index = (a + dx[c]) * side + b + dy[c];
                        d[j + c][index] += w * choose[j + c][c];
                    }
                }
            }
        }
    }
    vector<Count> h(side);
    for (int a = 0; a <= (n + 3) * B; ++a) {
        for (int b = 0; b <= (n + 3) * B; ++b) {
            h[std::min(a,b)] += d[n][a * side + b];
        }
    }
    std::cout << n << ' ' << p << ' ' << q;
    Count sum = 0;
    for (Count w : h) {
        sum += w;
        std::cout << ' ';
        decimal(w);
    }
    assert(sum == (Count(1) << (6 * n)));
    std::cout << '\n';
}

int main() {
    for (int j = 0; j <= dim; ++j) {
        choose[j][0] = 1;
        for (int c = 1; c <= j; ++c)
            choose[j][c] = choose[j-1][c] + choose[j-1][c-1];
    }
    for (int n : {8, 16})
        for (int p : {0, 1})
            for (int q : {0, 1}) block(n, p, q);
}
