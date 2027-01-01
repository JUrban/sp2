// Check the normalized shift classes by enumerating every offset of norm <= 6.
// Coordinates in the enumeration are twice the coordinates in the paper.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif

using namespace std;
using Vec = array<int8_t, 16>;
using Row = array<int, 5>;
constexpr int nwords = 1 << 16;
array<int, nwords> canonical;
array<bool, nwords> hamming;
vector<int> affine;

int bit(int x, int i) { return x >> i & 1; }

void init() {
    for (int u = 0; u < 32; u++) {
        int f = 0;
        for (int i = 0; i < 16; i++)
            f |= ((popcount(unsigned(i & u)) + (u >> 4)) % 2) << i;
        affine.push_back(f);
    }
    for (int w = 0; w < nwords; w++) {
        int a = w;
        bool ok = true;
        for (int f : affine) {
            a = min(a, f ^ w);
            if (popcount(unsigned(w & f)) & 1)
                ok = false;
        }
        canonical[w] = a;
        hamming[w] = ok;
    }
}

struct Class {
    int count[4]{};
    vector<Vec> U;
};

int support;
map<pair<int, int>, Class> pool;

void enumerate(Vec &t, int i, int norm, int sum, int word) {
    if (i == 16) {
        if (norm % 8)
            return;
        assert(sum % 2 == 0);
        auto &c = pool[{canonical[word], (sum / 2 + 40) % 4}];
        c.count[norm / 8]++;
        if (norm)
            c.U.push_back(t);
        return;
    }
    int a = bit(support, i);
    int rest = popcount(unsigned(support >> (i + 1)));
    for (int x = a - 4; x <= 4; x += 2) {
        if (norm + x * x + rest > 24)
            continue;
        t[i] = x;
        int b = ((x - a) / 2 + 4) % 2;
        enumerate(t, i + 1, norm + x * x, sum + x, word + (b << i));
    }
}

// Verify that the differences give all 32 parities of L, and that
// the differences 2(e_i+-e_j) available with both signs connect all axes.
void generate(const vector<Vec> &U) {
    int signs[16][16]{};
    set<int> parities{0};
    for (size_t u = 0; u < U.size(); u++) {
        int mask = 0;
        for (int i = 0; i < 16; i++)
            mask |= (((U[u][i] - U[0][i]) / 2 + 4) % 2) << i;
        if (!parities.contains(mask)) {
            auto old = parities;
            for (int w : old)
                parities.insert(w ^ mask);
        }
        for (size_t v = 0; v < u; v++) {
            int i = -1, j = -1;
            for (int k = 0; k < 16; k++) {
                int d = U[u][k] - U[v][k];
                if (!d)
                    continue;
                if (abs(d) != 4 || j >= 0) {
                    i = -1;
                    break;
                }
                if (i < 0)
                    i = k;
                else
                    j = k;
            }
            if (i >= 0 && j >= 0)
                signs[i][j] |= (U[u][i] - U[v][i] == U[u][j] - U[v][j]) ? 1 : 2;
        }
    }
    assert(parities == set<int>(affine.begin(), affine.end()));
    int active = 1;
    for (int k = 0; k < 16; k++)
        for (int i = 0; i < 16; i++)
            for (int j = i + 1; j < 16; j++)
                if (signs[i][j] == 3 && (bit(active, i) || bit(active, j)))
                    active |= (1 << i) + (1 << j);
    assert(active == 65535);
}

#ifndef AS_LIBRARY
int main() {
    init();
    map<Row, long long> totals;
    for (int w : {0, 8, 16}) {
        int ways = w == 8 ? 30 : 1;
        support = (1 << w) - 1;
        pool.clear();
        // Detect a missing class even if its minimum exceeds six.
        for (int v = 0; v < nwords; v++)
            if (canonical[v] == v && popcount(unsigned(v & ~support)) % 2 == 0)
                for (int s = 0; s < 4; s++)
                    if ((s & 1) == int(popcount(unsigned(v)) % 2))
                        pool[{v, s}];
        auto expected = pool.size();
        Vec t{};
        enumerate(t, 0, 0, 0, 0);
        assert(expected == pool.size());
        cout << "mask size " << w << " classes " << pool.size() << " multiplicity " << ways
             << "\n";
        for (auto &[key, c] : pool) {
            auto [v, s] = key;
            auto [z, small, a, b] = c.count;
            bool dual = w != 8 && hamming[v];
            int order = z ? 1 : ((s & 1) ? 4 : 2);
            totals[{order, z, small, a, b}] += order == 4 ? 135 * ways : ways;
            if (z || small)
                continue;
            if (dual && a) {
                assert(a == 32 && !b);
                for (auto &x : c.U)
                    for (auto &y : c.U) {
                        int d = inner_product(x.begin(), x.end(), y.begin(), 0);
                        assert(d == 0 || abs(d) == 16);
                    }
            } else {
                if (dual)
                    assert(a == 0 && b == 512);
                else
                    assert(a == 16 && b == 256);
                generate(c.U);
            }
        }
    }
    cout << "order N0 N2 N4 N6 classes\n";
    for (auto &[k, c] : totals) {
        for (int i : k)
            cout << i << " ";
        cout << c << "\n";
    }
    cout << "PASS counts and generation\n";
}
#endif
