// A second check on all 5983 punctured codes, using Walsh transforms only.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
using namespace std;
constexpr int N = 1 << 15;
using vec = vector<int>;
using fvec = array<int64_t, N>;
void walsh(fvec &A) {
    for (int h = 1; h < N; h *= 2)
        for (int j = 0; j < N; j += 2 * h)
            for (int k = j; k < j + h; ++k) {
                int64_t a = A[k], b = A[k + h];
                A[k] = a + b;
                A[k + h] = a - b;
            }
}

bool dfs(vec &D, const vec &V, int pos) {
    int n = D.size();
    if (n == 16)
        return true;
    for (int j = pos; j < (int)V.size(); ++j) {
        int a = V[j];
        bool ok = true;
        for (int x : D)
            if (__builtin_popcount(x ^ a) != 8) {
                ok = false;
                break;
            }
        if (!ok)
            continue;
        for (int l = 0; l < n; ++l)
            D.push_back(D[l] ^ a);
        if (dfs(D, V, j + 1))
            return true;
        D.resize(n);
    }
    return false;
}
void one(vec C) {
    fvec A = {};
    for (int x : C) {
        assert(0 <= x && x < N && A[x] == 0);
        A[x] = 1;
    }
    assert(C.size() == 2048 && A[0]);
    walsh(A);
    vec D, U{0};
    array<bool, N> seen = {};
    seen[0] = true;
    for (int i = 0; i < N; ++i) {
        if (!A[i])
            continue;
        assert(i == 0 || __builtin_popcount(i) == 8);
        if (A[i] == 2048)
            D.push_back(i);
        if (!seen[i]) {
            int k = U.size();
            for (int j = 0; j < k; ++j) {
                int y = U[j] ^ i;
                U.push_back(y);
                seen[y] = true;
            }
        }
    }
    vec V;
    for (int x : U)
        if (__builtin_popcount(x) == 8)
            V.push_back(x);
    sort(V.begin(), V.end());
    assert(dfs(D, V, 0));
    // Check the final inclusions directly in the Walsh coordinates.
    assert(D.size() == 16 && D[0] == 0);
    array<bool, N> in = {};
    for (int i : D) {
        assert(seen[i] && !in[i] && (i == 0 || __builtin_popcount(i) == 8));
        in[i] = true;
    }
    for (int i : D)
        for (int j : D)
            assert(in[i ^ j]);
    for (int i = 0; i < N; ++i)
        if (A[i] == 2048)
            assert(in[i]);
}
int main() {
    string line;
    int i = 0;
    while (getline(cin, line)) {
        stringstream in(line);
        int x;
        vec C;
        while (in >> hex >> x)
            C.push_back(x);
        ++i;
        one(C);
    }
    assert(i == 5983);
    cout << "All " << i << " length-15 codes passed the Walsh test.\n";
}
