// Cover all sets of eight distinct labels by the one-shell selection
// lemma or send their binary descriptions to windows.py.
// Integer operations only. Compile as C++20 with assertions.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#include <set>
#include <vector>
using namespace std;
using Points = array<int, 8>;
int parity(unsigned x) { return popcount(x) & 1; }

// Representatives under permutations of the fixed affine basis.
vector<Points> frames(int r) {
    vector<Points> list;
    Points t{};
    for (int i = 1; i <= r; i++)
        t[i] = 1 << (i - 1);
    auto visit = [&](auto &visit, int j, int lo) -> void {
        if (j < 8) {
            for (int x = lo; x < (1 << r); x++)
                if (popcount(unsigned(x)) >= 2) {
                    t[j] = x;
                    visit(visit, j + 1, x + 1);
                }
            return;
        }
        Points p = t;
        if (r < 7)
            do {
                Points u = t;
                for (int i = r + 1; i < 8; i++) {
                    u[i] = p[0];
                    for (int k = 1; k <= r; k++)
                        if (t[i] & t[k])
                            u[i] ^= p[k] ^ p[0];
                }
                for (int i = r + 1; i < 8; i++)
                    for (int j = i + 1; j < 8; j++)
                        if (u[i] > u[j])
                            swap(u[i], u[j]);
                if (u < t)
                    return;
            } while (next_permutation(p.begin(), p.begin() + r + 1));
        list.push_back(t);
    };
    visit(visit, r + 1, 0);
    return list;
}
void scan(int r, Points t) {
    int n = 1 << r;
    // Pattern i=0,...,7 marks t[i]. Pattern 8 has no mark.
    // On the affine basis the normalized pure quadratic b vanishes.
    array<int, 9> lin{};
    lin[0] = n - 1;
    for (int i = 1; i <= r; i++)
        lin[i] = t[i];
    array<set<int>, 8> avoid;
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++)
            for (int k = 0; k < j; k++)
                if (j != i && k != i)
                    avoid[i].insert(t[i] ^ t[j] ^ t[k]);
    long long tried = 0, sent = 0;
    for (int p = 0; p < (1 << (r * (r - 1) / 2)); p++) {
        int beta[8] = {};
        int pos = 0;
        for (int i = 0; i < r; i++)
            for (int j = i + 1; j < r; j++, pos++)
                if ((p >> pos) & 1) {
                    beta[i] |= 1 << j;
                    beta[j] |= 1 << i;
                }
        int b[128] = {}, polar[128] = {}, sum[128] = {1};
        for (int x = 1; x < n; x++) {
            int y = x & (x - 1), i = countr_zero(unsigned(x));
            b[x] = b[y] ^ parity(beta[i] & y);
            polar[x] = polar[y] ^ beta[i];
            sum[x] = 1 - 2 * b[x];
        }
        // sum[L] becomes the Walsh sum of b + L.
        for (int d = 1; d < n; d *= 2)
            for (int start = 0; start < n; start += 2 * d)
                for (int x = start; x < start + d; x++) {
                    int a = sum[x], f = sum[x + d];
                    sum[x] = a + f;
                    sum[x + d] = a - f;
                }
        if (any_of(sum, sum + n, [](int s) { return s > 16 || s < -16; }))
            continue;
        int total[9] = {};
        for (int i = 0; i < 9; i++) {
            int L = lin[i], c = (i == 0);
            bool compatible = true;
            for (int j = r + 1; j < 8; j++)
                if ((b[t[j]] ^ parity(L & t[j]) ^ c) != (i == j))
                    compatible = false;
            if (compatible) {
                int num = 128 + 8 * (c ? -sum[L] : sum[L]);
                assert(num >= 0 && num % n == 0);
                total[i] = num / n;
            }
        }
        // Use the target quadratic b+l. An internal forbidden location z
        // matches pattern i only if l=polar[z]+lin[i] and q(z)=c.
        // Store the number of such locations for each l.
        array<array<int, 128>, 8> hit;
        if (total[8] == 0)
            for (int i = 0; i < 8; i++)
                if (total[i]) {
                    fill_n(hit[i].begin(), n, 0);
                    for (int z : avoid[i]) {
                        int l = polar[z] ^ lin[i];
                        if ((b[z] ^ parity(l & z)) == (i == 0))
                            hit[i][l]++;
                    }
                }
        for (int l = 0; l < n; l++) {
            if (sum[l] == -16)
                continue; // z=0 realizes the restriction itself
            tried++;
            if (total[8])
                continue;
            bool need = true;
            for (int i = 0; i < 8; i++)
                if (total[i]) {
                    assert(hit[i][l] <= total[i]);
                    if (hit[i][l] < total[i]) {
                        need = false;
                        break;
                    }
                }
            if (need) {
                sent++;
                cout << r << ' ' << p << ' ' << l;
                for (int x : t)
                    cout << ' ' << x;
                cout << '\n';
            }
        }
    }
    cerr << "rank " << r << ", extras";
    for (int i = r + 1; i < 8; i++)
        cerr << ' ' << t[i];
    cerr << ", tested " << tried << ", residual " << sent << '\n';
}
int main() {
    for (int r = 3; r <= 7; r++)
        for (auto t : frames(r))
            scan(r, t);
    assert(cout.good());
}
