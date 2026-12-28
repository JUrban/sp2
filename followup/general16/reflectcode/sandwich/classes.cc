// Compare extended perfect codes up to coordinate permutations and translations.
// Only differences of signatures are used. Collisions cause extra work or failure.
// Unsigned operations in signatures use arithmetic modulo 2^64.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
using u = uint64_t;
const int n = 1 << 16;
u mix(u x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}
vector<int> pairs;
array<vector<array<int, 2>>, n> partitions;
struct Code {
    vector<int> C, kernel, roots;
    vector<int64_t> A;
    vector<char> B;
    Code(vector<int> words) : C(words), A(n), B(n) {
        assert(C.size() == 2048);
        for (int x : C) {
            assert(x >= 0 && x < n && !B[x]);
            B[x] = 1;
            A[x] = 1;
        }
        assert(B[0]);
        for (int i = 0; i < 2; ++i) {
            for (int h = 1; h < n; h *= 2)
                for (int j = 0; j < n; j += 2 * h)
                    for (int k = j; k < j + h; ++k) {
                        int64_t a = A[k], b = A[k + h];
                        A[k] = a + b;
                        A[k + h] = a - b;
                    }
            if (!i)
                for (auto &x : A)
                    x *= x;
        }
        for (auto &x : A) {
            assert(!(x % n));
            x /= n;
        }
        vector<char> marked(n);
        for (int x : C)
            if (A[x] == 2048)
                kernel.push_back(x);
        for (int x : C)
            if (!marked[x]) {
                roots.push_back(x);
                for (int d : kernel)
                    marked[x ^ d] = 1;
            }
        assert(roots.size() * kernel.size() == 2048);
    }
    u global() const {
        u g = 0;
        for (int i = 0; i < n; ++i)
            g += mix(31 * A[i] + __builtin_popcount(i));
        return g;
    }
    u rooted(int r, int i = 0) const {
        vector<int> L;
        for (int x : C)
            if (__builtin_popcount(x ^ r) == 4)
                L.push_back(x ^ r);
        assert(L.size() == 140);
        array<u, 1 << 16> P, Q;
        for (int p : pairs)
            P[p] = 1 + __builtin_popcount(p & i);
        for (int l = 0; l < 4; ++l) {
            for (int p : pairs)
                Q[p] = mix(P[p]);
            for (int x : L) {
                u v = mix(A[x]);
                for (auto [p, q] : partitions[x]) {
                    Q[p] += mix(v + P[q]);
                    Q[q] += mix(v + P[p]);
                }
            }
            for (int p : pairs)
                P[p] = Q[p];
        }
        u z = 0;
        for (int p : pairs)
            z += mix(P[p]);
        return z;
    }
};
int main() {
    for (int i = 0; i < n; ++i) {
        if (__builtin_popcount(i) == 2)
            pairs.push_back(i);
        if (__builtin_popcount(i) == 4) {

            for (int p : pairs)
                if ((p & i) == p && p < (i ^ p))
                    partitions[i].push_back({p, i ^ p});
            assert(partitions[i].size() == 3);
        }
    }
    vector<Code> all;
    map<u, vector<int>> M;
    string s;
    while (getline(cin, s)) {
        int x;
        vector<int> C;
        stringstream ss(s);
        while (ss >> hex >> x)
            C.push_back(x);
        int i = all.size();
        all.emplace_back(C);
        M[all.back().global()].push_back(i);
    }
    cout << "Codes " << all.size() << "\nAfter global invariants " << M.size() << endl;
    int residual = 0, sig = 0;
    for (auto &[h, V] : M) {
        map<u, vector<int>> R;
        for (int i : V) {
            auto &a = all[i];
            u v = 0;
            if (V.size() > 1)
                for (int y : a.roots)
                    v += mix(a.rooted(y));
            R[v].push_back(i);
        }
        sig += R.size();
        for (auto &[z, W] : R)
            if (W.size() > 1) {
                assert(W.size() == 2);
                // Compare the first rooted at zero against every possible root of the second.
                auto test = [&](int i, int r) {
                    u w = 0;
                    for (int p : pairs)
                        w += mix(all[i].rooted(r, p));
                    return w;
                };
                u s0 = test(W[0], 0);
                for (int r : all[W[1]].roots)
                    assert(s0 != test(W[1], r));
                cout << "Distinguished lines " << W[0] + 1 << " and " << W[1] + 1
                     << " by marking pairs\n";
                ++residual;
            }
    }
    cout << "After unmarked neighborhoods " << sig << "\nAfter marking " << sig + residual
         << '\n';
    assert(sig + residual == 2165 && all.size() == 2165);
    cout << "All 2165 representatives are inequivalent.\n";
}
