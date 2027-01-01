#define FINISH_ONLY
#include "fast.cpp"
int q(int t) { return parity((t >> 4) & t); }
int product2(V a, V b) {
    int s = 0;
    for (int i = 0; i < 16; i++)
        s += a[i] * b[i];
    return s;
}
vector<V> shell(int c) {
    assert(q(c));
    int h = c >> 4;
    vector<V> out;
    for (int k : {0, 1})
        for (int z = 0; z < 256; z++)
            if (parity(z)) {
                V v{};
                int n = 0, j = c & 15;
                for (int i = 0; i < 16; i++)
                    if (parity(i & h) == k) {
                        v[i] = (z >> n++) & 1 ? -1 : 1;
                        if (v[i] < 0)
                            j ^= i;
                    }
                assert(n == 8 && v[j] == 0);
                for (int sign : {2, -2}) {
                    v[j] = sign;
                    assert(label(v) == c);
                    out.push_back(v);
                }
            }
    assert(out.size() == 512);
    return out;
}
bool finish(int low, int hi, int h, int id, Matrix M) {
    V g{};
    for (int i = 0; i < 16; i++)
        for (int j = 0; j < 16; j++)
            g[j] += A[i][j] * (((low >> i) & 1) + 2 * ((hi >> i) & 1));
    auto T = jobs[h][0][id].T;
    for (int z = 0; z < 256; z++) {
        if (find(T.begin(), T.end(), z) != T.end())
            continue;
        int mark = -1, n = 0;
        for (int t : T)
            if (q(z ^ t)) {
                mark = t;
                n++;
            }
        if (n != 1)
            continue;
        bool bad = false;
        for (int t : T)
            for (int u : T)
                if (t != mark && u != mark && u != t && z == (mark ^ t ^ u))
                    bad = true;
        if (bad)
            continue;
        for (auto &v : shell(z ^ mark)) {
            int row[9]{};
            int phase = product2(g, v);
            for (int i = 0; i < 9; i++) {
                int t = T[i];
                if (t == mark)
                    row[i] = 16 * roots[(-phase) & 15];
                else if (!q(t ^ mark)) {
                    int found = 0;
                    for (auto &p : frame_roots[t ^ mark])
                        if (product2(p, v) == 6) {
                            row[i] = 16 * roots[(product2(g, p) - phase) & 15];
                            found++;
                        }
                    assert(found == 1);
                } else {
                    for (auto &a : frame_roots[t ^ z]) {
                        row[i] +=
                            (abs(product2(v, a)) == 4 ? 3 : -1) * roots[product2(g, a) & 15];
                    }
                }
                row[i] %= P;
            }
            M.add(row);
            if (M.r == 9)
                return true;
        }
    }
    return active_ok(low, hi, h, id, M);
}
int main(int argc, char **argv) {
    init();
    prepare();
    for (int k = 1; k < argc; k += 2) {
        int h = atoi(argv[k]);
        int id = atoi(argv[k + 1]);
        assert(h >= 0 && h < 2 && id >= 0 && id < int(jobs[h][0].size()));
        vector<int> L(lows[h].begin(), lows[h].end());
        int failures = 0, needed = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : failures, needed)
        for (int i = 0; i < 31; i++) {
            int low = L[i];
            unsigned char l[R][N];
            for (int r = 0; r < R; r++)
                lowbits(r, low, l[r]);
            for (int hi = 0; hi < 65536; hi++) {
                Matrix M;
                for (int r = 0; r < R; r++) {
                    auto &t = jobs[h][r][id];
                    if (t.rows.empty())
                        continue;
                    int v[256];
                    calc2(r, l[r], hi, v);
                    if (full(v, t, M))
                        break;
                }
                if (M.r != 9 && !active_ok(low, hi, h, id, M)) {
                    needed++;
                    if (!finish(low, hi, h, id, M))
                        failures++;
                }
            }
        }
        cout << "job " << h << " " << id << " marked " << needed << " remaining " << failures
             << endl;
    }
}
