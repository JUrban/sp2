// Seek more than 16 signed hyperplanes with pairwise nonpositive
// products and no complementary supports. Random search only.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <iostream>
#include <random>
#include <vector>
using namespace std;
struct W {
    unsigned h, n;
};
int main(int argc, char **argv) {
    int S = atoi(argv[1]);
    mt19937 rnd(S);
    int rounds = atoi(argv[2]), mode = atoi(argv[3]);
    vector<W> V;
    vector<int> F(16);
    int count = atoi(argv[4]);
    for (int f = 1; f <= count; f++) {
        unsigned H = 0;
        for (int i = 0; i < 16; i++)
            H |= 1u << (popcount(unsigned(f & i)) % 2 ? i : 0);
        H ^= 1;
        int flip = rnd() & 1;
        if (mode == 0 || mode == 1)
            flip = mode;
        for (int b = 0; b < 2; b++)
            if (mode >= 3 || flip == b) {
                unsigned h = b ? H : 65535 ^ H;
                assert(popcount(h) == 8);
                for (unsigned n = h; n; n = (n - 1) & h)
                    if (popcount(n) % 2 == 1)
                        V.push_back({h, n});
            }
    }
    int N = V.size();
    vector<vector<uint8_t>> bad(N, vector<uint8_t>(N));
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            unsigned h = V[i].h & V[j].h;
            bad[i][j] = (h == 0 || popcount(h) > 2 * popcount(h & (V[i].n ^ V[j].n)));
        }
    vector<int> sol, trial, ties;
    vector<int> order(N);
    iota(order.begin(), order.end(), 0);
    int best = 0;
    for (int z = 0; z < rounds; z++) {
        trial = sol;
        int remove = z % 1337 == 0 ? sol.size() : 1 + rnd() % max(2, int(sol.size() / 3));
        shuffle(trial.begin(), trial.end(), rnd);
        if (int(trial.size()) > remove)
            trial.resize(trial.size() - remove);
        else
            trial.clear();
        // Greedy extend with random candidates
        int k = 0;
        for (int i : order) {
            bool ok = 1;
            for (int j : trial)
                if (bad[i][j]) {
                    ok = 0;
                    break;
                }
            if (ok)
                ties.push_back(i);
        }
        while (!ties.empty()) {
            int j = ties[rnd() % ties.size()];
            trial.push_back(j);
            k = 0;
            for (int i : ties)
                if (!bad[i][j])
                    ties[k++] = i;
            ties.resize(k);
        }
        if (trial.size() >= sol.size() || z % 1337 == 0 || rnd() % 40 == 0)
            sol = trial;
        if (int(trial.size()) > best) {
            best = trial.size();
            cerr << S << " iter " << z << " best " << best << '\n';
            if (best >= 17) {
                cout << best << '\n';
                for (int i : trial)
                    cout << V[i].h << ' ' << V[i].n << '\n';
                return 0;
            }
        }
    }
}
