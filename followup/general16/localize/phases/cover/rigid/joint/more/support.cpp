// Check the Walsh support trichotomy in every allowed low fiber.
// C++20 with assertions. OpenMP is optional.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <utility>
#include <vector>
#ifdef NDEBUG
#error Enable assertions
#endif
using namespace std;
constexpr int N = 3872, P = 257;
using V = array<int, 16>;
V A[16], K[N];
int roots[16], inv[P];
constexpr int R = 1;
int shift[R][16][N];
unsigned char phases[R][2][256][N];
set<int> lows[2];
int parity(int t) { return popcount(unsigned(t)) & 1; }

void read_basis() {
    ifstream b("basis");
    // Check membership and covolume of the rows, in doubled coordinates.
    int det = 1;
    for (int i = 0; i < 16; i++) {
        V &p = A[i];
        for (int j = 0; j < 16; j++) {
            b >> p[j];
            assert(b && abs(p[j]) <= 4);
            if (j > i)
                assert(p[j] == 0);
        }
        assert(p[i] > 0);
        det *= p[i];
        int k = p[0] & 1, h = 0;
        for (int j = 0; j < 4; j++)
            h |= ((p[1 << j] ^ k) & 1) << j;
        int sum = 0;
        for (int j = 0; j < 16; j++) {
            int v = p[j] - (k ^ parity(h & j));
            assert(v % 2 == 0);
            sum += v / 2;
        }
        assert(sum % 2 == 0);
    }
    assert(det == 4096);
}
int code(V v) {
    // Coordinates in G, reduced modulo 2.
    int c = 0;
    for (int i = 15; i >= 0; i--) {
        assert(v[i] % A[i][i] == 0);
        int t = v[i] / A[i][i];
        c |= (t & 1) << i;
        for (int j = 0; j <= i; j++)
            v[j] -= t * A[i][j];
    }
    assert(v == V{});
    return c;
}
void frame(V v, int s) {
    assert(s == 1 || s == 16);
    auto &L = lows[s == 16];
    auto C = L;
    int r = code(v);
    for (int x : C)
        L.insert(x ^ r);
}
void geometry() {
    for (auto &L : lows)
        L.insert(0);
    vector<V> masks[256];
    for (int i = 0; i < 16; i++)
        for (int e : {-2, 2}) {
            V v{};
            v[i] = e;
            masks[i].push_back(v);
            for (int d : {-2, 2}) {
                v[i ^ 1] = d;
                frame(v, 1);
            }
        }
    for (int h = 1; h <= 15; h++)
        for (int b : {0, 1})
            for (int z = 0; z < 256; z++) {
                V v{};
                int n = 0, c = 0;
                for (int j = 0; j < 16; j++)
                    if (parity(j & h) == b) {
                        v[j] = (z >> n++) & 1 ? -1 : 1;
                        if (v[j] < 0)
                            c ^= j;
                    }
                assert(n == 8);
                int t = (h << 4) ^ c;
                if (parity(z))
                    masks[t].push_back(v);
                else if (t == 16)
                    frame(v, 16);
            }
    int k = 0;
    for (int t = 0; t < 256; t++) {
        assert(masks[t].size() == (t < 16 ? 2 : 16));
        for (auto &v : masks[t])
            K[k++] = v;
    }
    assert(k == N);
    for (auto &L : lows) {
        assert(L.size() == 32);
        L.erase(0);
    }
}

void init() {

    read_basis();
    geometry();
    roots[0] = 1;
    for (int k = 1; k < 16; k++)
        roots[k] = roots[k - 1] * 2 % P;
    assert(roots[8] == P - 1 && roots[15] * 2 % P == 1);
    for (int i = 1; i < P; i++)
        for (int j = 1; j < P; j++)
            if (i * j % P == 1)
                inv[i] = j;
    for (int r = 0; r < R; r++) {
        for (int i = 0; i < 16; i++) {
            V b = A[i];

            for (int j = 0; j < N; j++) {
                int s = 0;
                for (int k = 0; k < 16; k++)
                    s += b[k] * K[j][k];
                assert(s % 2 == 0);
                shift[r][i][j] = s & 15;
            }
        }
        for (int a = 0; a < 2; a++)
            for (int h = 1; h < 256; h++) {
                int i = countr_zero((unsigned)h);
                for (int j = 0; j < N; j++)
                    phases[r][a][h][j] =
                        (phases[r][a][h & (h - 1)][j] + 2 * shift[r][8 * a + i][j]) & 15;
            }
    }
}
void calc2(int b, const unsigned char *l, int hi, int *v) {
    auto &p = phases[b][0][hi & 255], &q = phases[b][1][hi >> 8];
    int j = 0;
    for (int r = 0; r < 256; r++) {
        int s = 0;
        for (int n = r < 16 ? 2 : 16; n--; j++)
            s += roots[(p[j] + q[j] + l[j]) & 15];
        v[r] = s * (r < 16 ? 8 : 1) % P;
    }
}
void lowbits(int r, int low, unsigned char *l) {
    for (int j = 0; j < N; j++) {
        int s = 0;
        for (int i = 0; i < 16; i++)
            if (low >> i & 1)
                s += shift[r][i][j];
        l[j] = s & 15;
    }
}
#include <map>

using Mask = array<unsigned short, 16>;
Mask get(int *v) {
    for (int i = 1; i < 256; i *= 2)
        for (int j = 0; j < 256; j++)
            if (!(j & i)) {
                int a = v[j], b = v[j + i];
                v[j] = a + b;
                v[j + i] = a - b;
            }
    Mask y{};
    for (int u = 0; u < 256; u++)
        if (v[u] % P != 0)
            y[u % 16] |= (1 << (u / 16));
    return y;
}

int main() {
    init();
    for (int h : {0, 1}) {
        vector<int> L(lows[h].begin(), lows[h].end());
        vector<map<string, int>> counts(31);
#pragma omp parallel for schedule(dynamic)
        for (int a = 0; a < 31; a++) {
            int low = L[a];
            unsigned char l[N];
            lowbits(0, low, l);
            for (int hi = 0; hi < 65536; hi++) {
                int v[256];
                calc2(0, l, hi, v);
                auto m = get(v);
                string s;
                if (any_of(m.begin(), m.end(), [](auto u) { return popcount(u) >= 14; }))
                    s = "fiber";
                else {
                    for (int i = 0; i < 256; i++)
                        v[i] = (v[i] % P != 0);
                    get(v);
                    int w = v[0];
                    int sum = 0;
                    int d = 0;
                    for (int i = 1; i < 256; i++)
                        if (abs(v[i]) > abs(v[d]) || d == 0)
                            d = i;
                    for (int f = 1; f < 16; f++) {
                        int b = 0;
                        for (int j = 0; j < 16; j++)
                            b = max(b, abs(v[f * 16 + j]));
                        sum += b;
                    }
                    if (sum < w)
                        s = "diag" + to_string(w) + "." + to_string(sum);
                    else {
                        assert(w == 144 && abs(v[d]) == 112 && d >= 16 &&
                               !parity((d >> 4) & d));
                        for (int i = 1; i < 256; i++)
                            if (i != d)
                                assert(abs(v[i]) < 16);
                        s = "pairs";
                    }
                }
                counts[a][s]++;
            }
        }
        map<string, int> cnt;
        for (auto &c : counts)
            for (auto &[s, k] : c)
                cnt[s] += k;
        for (auto &[s, k] : cnt)
            cout << h << " " << s << " " << k << endl;
    }
}
