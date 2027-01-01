// Separate verification for eleven phases. No input files.
// Use seven-element subsets maximizing the number of odd edges.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
void test(bool b) {
    if (!b)
        throw logic_error("audit failure");
}
int dot(int a, int b) { return popcount(unsigned(a & b)) % 2; }
int q(int x) { return dot(x / 16, x % 16); }
using Tuple = vector<int>;
using Key = array<unsigned long long, 3>;
// Give all even dependency bits and all pair parities in this order.
Key record(const Tuple &T) {
    Key k{};
    int n = T.size();
    for (int i = 1; i < n; i++)
        for (int j = 0; j < i; j++)
            k[2] = (k[2] << 1) | q(T[i] ^ T[j]);
    int v[128]{};
    for (int s = 1; s < (1 << n); s++) {
        v[s] = v[s & (s - 1)] ^ T[countr_zero(unsigned(s))];
        if (v[s] == 0 && !(popcount(unsigned(s)) % 2))
            k[s / 64] |= 1ull << (s % 64);
    }
    return k;
}
vector<Tuple> build() {
    vector<Tuple> pool{{0}};
    for (int n = 2; n <= 7; n++) {
        map<Key, Tuple> reps;
        for (auto T : pool)
            for (int y = 1; y < 256; y++)
                if (find(T.begin(), T.end(), y) == T.end()) {
                    Tuple U = T;
                    U.push_back(y);
                    // Vertex sorting only limits permutations. Equal keys
                    // always have an explicit bijection preserving all data.
                    map<int, Tuple> colors;
                    for (int x : U) {
                        int c = 0;
                        for (int z : U)
                            c += q(x ^ z);
                        colors[c].push_back(x);
                    }
                    Key best{~0ull, ~0ull, ~0ull};
                    Tuple seq;
                    auto visit = [&](auto &visit, auto it) -> void {
                        if (it == colors.end())
                            best = min(best, record(seq));
                        else {
                            auto part = it->second;
                            sort(part.begin(), part.end());
                            do {
                                seq.insert(seq.end(), part.begin(), part.end());
                                visit(visit, next(it));
                                seq.resize(seq.size() - part.size());
                            } while (next_permutation(part.begin(), part.end()));
                        }
                    };
                    visit(visit, colors.begin());
                    reps.emplace(best, U);
                }
        pool.clear();
        for (auto &[k, U] : reps)
            pool.push_back(U);
        cerr << "size " << n << " reps " << pool.size() << "\n";
    }
    return pool;
}
using Allow = array<uint64_t, 34>;
Allow table[256][256];
int serial = 0;
void register_plane(Tuple basis) {
    test(basis.size() == 4);
    int d[16]{};
    for (int i = 1; i < 16; i++) {
        d[i] = d[i & (i - 1)] ^ basis[countr_zero(unsigned(i))];
        test(!q(d[i]) && d[i]);
    }
    for (int z = 0; z < 16; z++) {
        int spot = (serial * 853) % 2160;
        int j = spot / 64;
        uint64_t bit = 1ull << (spot % 64);
        serial++;
        for (int u = 0; u < 256; u++)
            for (int i = 1; i < 16; i++) {
                int v = u ^ d[i];
                if ((q(u) ^ q(v)) != dot(z, i))
                    table[u][v][j] ^= bit;
            }
    }
}
void placements() {
    for (auto &row : table)
        for (auto &cell : row) {
            cell.fill(~0ull);
            cell.back() = (1ull << 48) - 1;
        }
    register_plane({1, 2, 4, 8});
    for (int a = 1; a < 16; a++)
        for (int b = a + 1; b < 16; b++)
            if (b < (a ^ b)) {
                Tuple ann;
                for (int i = 1; i < 16; i++)
                    if (!dot(a, i) && !dot(b, i))
                        ann.push_back(i);
                test(ann.size() == 3);
                for (int c = 0; c < 2; c++) {
                    int x = 0, y = 0;
                    while (dot(a, x) || dot(b, x) != c)
                        x++;
                    while (dot(b, y) || dot(a, y) != c)
                        y++;
                    test(x < 16 && y < 16);
                    register_plane({16 * a + x, 16 * b + y, ann[0], ann[1]});
                }
            }
    for (int mask = 0; mask < 64; mask++) {
        Tuple basis{16, 32, 64, 128};
        int pos = 0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < i; j++)
                if (mask >> (pos++) & 1) {
                    basis[i] |= 1 << j;
                    basis[j] |= 1 << i;
                }
        register_plane(basis);
    }
    test(serial == 2160);
}
uint64_t check(Tuple base) {
    int d[7]{};
    Allow common = table[0][0];
    for (int i = 0; i < 7; i++)
        for (int j = 0; j < 7; j++) {
            d[i] += q(base[i] ^ base[j]);
            const auto &p = table[base[i]][base[j]];
            for (int l = 0; l < 34; l++)
                common[l] &= p[l];
        }
    Tuple list;
    Allow with[256];
    for (int x = 0; x < 256; x++)
        if (find(base.begin(), base.end(), x) == base.end()) {
            int h = 0;
            for (int y : base)
                h += q(x ^ y);
            bool accept = true;
            for (int i = 0; i < 7; i++)
                if (h - q(x ^ base[i]) > d[i])
                    accept = false;
            if (!accept)
                continue;
            list.push_back(x);
            with[x] = common;
            for (int y : base)
                for (int l = 0; l < 34; l++)
                    with[x][l] &= table[x][y][l];
        }
    uint64_t count = 0;
    for (int i = 0; i < int(list.size()); i++)
        for (int j = 0; j < i; j++) {
            int a = list[i], b = list[j];
            Allow pair;
            for (int l = 0; l < 34; l++)
                pair[l] = with[a][l] & with[b][l] & table[a][b][l];
            for (int k = 0; k < j; k++) {
                int c = list[k];
                Allow triple;
                for (int l = 0; l < 34; l++)
                    triple[l] = pair[l] & with[c][l] & table[a][c][l] & table[b][c][l];
                for (int h = 0; h < k; h++) {
                    int u = list[h], l = 0;
                    for (; l < 34; l++)
                        if (triple[l] & with[u][l] & table[a][u][l] & table[b][u][l] &
                            table[c][u][l])
                            break;
                    test(l < 34);
                    ++count;
                }
            }
        }
    return count;
}
int main() {
    placements();
    auto pool = build();
    uint64_t total = 0;
#pragma omp parallel for reduction(+ : total) schedule(dynamic)
    for (int i = 0; i < int(pool.size()); i++) {
        auto T = pool[i];
        total += check(T);
        for (int &x : T)
            if ((x & 17) == 1 || (x & 17) == 16)
                x ^= 17;
        total += check(T);
    }
    cout << "oriented bases " << pool.size() * 2 << " four-point extensions " << total
         << endl;
}
