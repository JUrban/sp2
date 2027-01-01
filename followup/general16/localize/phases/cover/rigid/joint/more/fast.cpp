// Midpoint rank test. C++20 with assertions, optional OpenMP.
// Read the generated normalized cases. Rebuild all geometric data.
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
using Row = array<int, 9>;
V A[16], K[N];
int roots[16], inv[P];
constexpr int R = 72;
V perm[R];
int shift[R][16][N];
unsigned char phases[R][2][256][N];
struct Item {
    Row T;
    vector<int> rows;
};
vector<Item> jobs[2][R];
set<int> lows[2];
int parity(int t) { return popcount(unsigned(t)) & 1; }

// One orthogonal involution for each binary plane direction.
// perm lists the coordinates after a linear reindexing.
void build() {
    int r = 1;
    for (int u = 1; u < 16; u++)
        for (int w = u + 1; w < 16; w++)
            if (w < (u ^ w)) {
                V &p = perm[r++];
                p[1] = u;
                p[2] = w;
                p[3] = u ^ w;
                for (int k : {4, 8}) {
                    int i = 1;
                    while (find(p.begin(), p.begin() + k, i) != p.begin() + k)
                        i++;
                    for (int j = 0; j < k; j++)
                        p[k + j] = p[j] ^ i;
                }
            }
    assert(r == 36);
}
V turn(int r, V v) {
    if (!r)
        return v;
    if (r == 71) {
        V y{};
        for (int i = 0; i < 16; i++) {
            for (int j = 0; j < 16; j++)
                y[i] += parity(i & j) ? -v[j] : v[j];
            assert(y[i] % 4 == 0);
            y[i] /= 4;
        }
        return y;
    }
    auto &p = perm[r > 35 ? r - 35 : r];
    if (r > 35)
        for (int j = 0; j < 4; j++)
            v[p[j]] *= -1;
    V a{};
    for (int b : {0, 4, 8, 12})
        for (int i = 0; i < 4; i++) {
            int s = 0;
            for (int j = 0; j < 4; j++)
                s += parity(i & j) ? -v[p[b + j]] : v[p[b + j]];
            assert(s % 2 == 0);
            a[p[b + i]] = s / 2;
        }
    return a;
}
int label(V p) {
    int h = 0, k = p[0] & 1;
    for (int j = 0; j < 4; j++)
        h |= ((p[1 << j] ^ k) & 1) << j;
    int c = 0, sum = 0;
    for (int j = 0; j < 16; j++) {
        int v = p[j] - (k ^ parity(h & j));
        assert(v % 2 == 0);
        sum += v / 2;
        if ((v / 2) & 1)
            c ^= j;
    }
    assert(sum % 2 == 0);
    return 16 * h + c;
}
int transform(int r, int t) {
    V v{};
    for (int i = 0; i < 16; i++)
        v[i] = parity(i & (t >> 4));
    v[t & 15] += 2;
    v[0] += 2;
    assert(label(v) == t);
    return label(turn(r, v));
}
void read_jobs() {
    ifstream inp("jobs");
    assert(inp);
    string line;
    while (getline(inp, line)) {
        istringstream f(line);
        int t;
        Item q;
        f >> t;
        assert(t == 1 || t == 16);
        set<int> labels;
        for (int &x : q.T) {
            f >> x;
            assert(f && x >= 0 && x < 256 && labels.insert(x).second);
        }
        string extra;
        assert(!(f >> extra));
        Row original = q.T;
        for (int r = 0; r < R; r++) {
            q.rows.clear();
            for (int j = 0; j < 9; j++)
                q.T[j] = transform(r, original[j]);
            // Try the valid translations in a deterministic scrambled order.
            for (int i = 0; i < 256; i++) {
                int u = (71 * i) % 256;
                bool good = true;
                for (int x : q.T)
                    for (int y : q.T)
                        if ((x ^ y) < 16 && parity(((u ^ x) >> 4) & (x ^ y)))
                            good = false;
                if (good)
                    q.rows.push_back(u);
            }
            if (!r)
                assert(q.rows.size() >= 16);
            jobs[t == 16][r].push_back(q);
        }
    }
    assert(!jobs[0][0].empty() && !jobs[1][0].empty());
}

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
    build();
    read_jobs();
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
            V b = turn(r, A[i]);
            assert(turn(r, b) == A[i]);
            label(b);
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
struct Matrix {
    int r = 0;
    int a[9][9]{};
    void add(int v[9]) {
        for (int j = 0; j < 9; j++) {
            int h = v[j] % P;
            if (h < 0)
                h += P;
            if (!h)
                continue;
            if (!a[j][j]) {
                r++;
                a[j][j] = 1;
                for (int k = j + 1; k < 9; k++)
                    a[j][k] = v[k] * inv[h] % P;
                return;
            }
            for (int k = j + 1; k < 9; k++)
                v[k] -= a[j][k] * h;
        }
    }
};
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
bool full(const int *v, const Item &t, Matrix &M) {
    for (int u : t.rows) {
        int b[9];
        for (int j = 0; j < 9; j++)
            b[j] = v[u ^ t.T[j]];
        M.add(b);
        if (M.r == 9)
            return true;
    }
    return false;
}

vector<V> frame_roots[256];
struct Active {
    int mask;
    vector<int> F;
};
vector<vector<Active>> cases[2];
void prepare() {
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < i; j++)
            for (int x : {2, -2})
                for (int y : {2, -2}) {
                    V v{};
                    v[i] = x;
                    v[j] = y;
                    frame_roots[i ^ j].push_back(v);
                }
    for (int h = 1; h <= 15; h++)
        for (int b : {0, 1})
            for (int z = 0; z < 256; z++)
                if (!parity(z)) {
                    V v{};
                    int n = 0;
                    for (int j = 0; j < 16; j++)
                        if (parity(j & h) == b)
                            v[j] = ((z >> n++) & 1) ? -1 : 1;
                    frame_roots[label(v)].push_back(v);
                }
    ifstream f("forced");
    for (int h : {0, 1})
        for (auto &job : jobs[h][0]) {
            int s, t, n;
            f >> s;
            assert(s == (h ? 16 : 1));
            for (int x : job.T) {
                f >> t;
                assert(t == x);
            }
            f >> n;
            assert(f && n > 0);
            vector<Active> U(n);
            for (auto &a : U) {
                int m;
                f >> a.mask >> m;
                assert(f && m > 0 && a.mask > 0 && a.mask < 512);
                for (int i = 0; i < m; i++) {
                    f >> t;
                    assert(f && t > 0 && t < 256 && frame_roots[t].size() == 32);
                    a.F.push_back(t);
                }
            }
            cases[h].push_back(U);
        }
    string more;
    assert(!(f >> more));
}
bool active_ok(int low, int hi, int h, int id, const Matrix &M) {
    V g{};
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 16; j++)
            g[j] += A[i][j] * (((low >> i) & 1) + 2 * ((hi >> i) & 1));
    int status[256]{};
    for (auto &a : cases[h][id]) {
        bool skip = false;
        for (int t : a.F) {
            if (!status[t]) {
                status[t] = 1;
                for (auto &v : frame_roots[t]) {
                    int s = 0;
                    for (int j = 0; j < 16; j++)
                        s += v[j] * g[j];
                    if (s % 8 != 0) {
                        status[t] = -1;
                        break;
                    }
                }
            }
            if (status[t] < 0) {
                skip = true;
                break;
            }
        }
        if (skip)
            continue;
        Matrix W = M;
        for (int j = 0; j < 9; j++)
            if (!((a.mask >> j) & 1)) {
                int v[9]{};
                v[j] = 1;
                W.add(v);
            }
        if (W.r != 9)
            return false;
    }
    return true;
}
#ifndef FINISH_ONLY
int main() {
    init();
    prepare();
    for (int h : {0, 1}) {
        vector<int> L(lows[h].begin(), lows[h].end());
        long long missing = 0, extra = 0, consult = 0;
        vector<int> fail(jobs[h][0].size());
#pragma omp parallel for schedule(dynamic) reduction(+ : missing, extra, consult)
        for (int a = 0; a < 31; a++) {
            int low = L[a];
            unsigned char l[R][N];
            for (int r = 0; r < R; r++)
                lowbits(r, low, l[r]);
            for (int hi = 0; hi < 65536; hi++) {
                int cache[R][256];
                bool seen[R]{};
                int v[256];
                calc2(0, l[0], hi, v);
                int id = 0;
                for (const auto &t : jobs[h][0]) {
                    Matrix mat;
                    if (!full(v, t, mat)) {
                        extra++;
                        for (int r = 1; r < R; r++) {
                            auto &t2 = jobs[h][r][id];
                            if (t2.rows.empty())
                                continue;
                            int *v2 = cache[r];
                            if (!seen[r]) {
                                calc2(r, l[r], hi, v2);
                                seen[r] = true;
                            }
                            if (full(v2, t2, mat))
                                break;
                        }
                        if (mat.r != 9)
                            consult++;
                        if (mat.r != 9 && !active_ok(low, hi, h, id, mat)) {
#pragma omp atomic
                            fail[id]++;
                            missing++;
                        }
                    }
                    id++;
                }
            }
        }
        cout << "frame " << (h ? 16 : 1) << " jobs " << jobs[h][0].size() << " frequencies "
             << (L.size() * 65536) << " matrices " << (L.size() * 65536 * jobs[h][0].size())
             << " rotated " << extra << " consulted " << consult << " deficient " << missing
             << endl;
        for (size_t i = 0; i < fail.size(); i++)
            if (fail[i])
                cout << "unresolved " << h << " " << i << " " << fail[i] << endl;
    }
}
#endif
