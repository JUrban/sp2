// A 17-clique test for the signed four-subsets. Compile with GCC.
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

constexpr int n = 896;
using Mask = std::bitset<n>;
using Word = std::array<int, 16>;

void check(bool ok) {
    if (!ok) {
        std::cerr << "check failed\n";
        std::exit(1);
    }
}

std::vector<Word> words;
Mask adj[n];
std::uint64_t nodes;

// Return true if the vertices in P include a clique of size need.
bool contains(Mask P, int need) {
    ++nodes;
    if (need <= 0) return true;
    if (int(P.count()) < need) return false;
    if (need == 1) return P.any();
    // List P by consecutive independent sets.
    Mask left = P;
    int count = 0, colors = 0;
    int order[n], bound[n];
    while (left.any()) {
        ++colors;
        Mask available = left;
        for (int i = available._Find_first(); i < n; i = available._Find_next(i)) {
            order[count] = i;
            bound[count] = colors;
            ++count;
            left.reset(i);
            available &= ~adj[i];
        }
    }
    // A clique is enumerated by its last vertex in this list.
    while (count > 0) {
        --count;
        if (bound[count] < need) return false;
        int i = order[count];
        P.reset(i);
        if (contains(P & adj[i], need-1)) return true;
    }
    return false;
}

int product(int i, int j) {
    int t = 0;
    for (int k = 2; k < 16; ++k) t += words[i][k] * words[j][k];
    return t;
}

int main() {
    // The four basis labels 2, 4, 8, 15 add to p=1.
    for (int a = 2; a < 16; ++a)
    for (int b = a+1; b < 16; ++b)
    for (int c = b+1; c < 16; ++c) {
        int d = 1 ^ a ^ b ^ c;
        if (d <= c) continue;
        for (int s = 0; s < 16; ++s) {
            Word w{};
            int j = 0;
            for (int i : {a,b,c,d}) w[i] = 1 - 2*((s >> j++) & 1);
            words.push_back(w);
        }
    }
    check(words.size() == n);
    std::cout << n << " vertices\n";
    for (int i = 0; i < n; ++i) {
        int x = 0;
        for (int j = 2; j < 16; ++j) if (words[i][j]) x ^= j;
        check(x == 1 && product(i,i) == 4);
        for (int j = 0; j < n; ++j) adj[i][j] = product(i,j) <= 0;
    }
    auto vertex = [](std::initializer_list<int> data) {
        Word w{};
        for (int a : data) w[std::abs(a)] = (a < 0 ? -1 : 1);
        for (int i = 0; i < n; ++i) if (words[i] == w) return i;
        std::exit(1);
    };
    int x = vertex({2,4,8,15});
    int cases[] = {
        vertex({-2,-4,-8,-15}), vertex({-2,-4,-8,15}),
        vertex({-2,-4,14,9}), vertex({-2,-4,10,13})
    };
    for (int y : cases) {
        const int t = product(x,y);
        check(adj[x][y] && (t == -4 || t == -2));
        nodes = 0;
        Mask common = adj[x] & adj[y];
        check(!contains(common, 15));
        std::cout << "pair " << x << " " << y << " product " << t
                  << " candidates " << common.count() << " nodes " << nodes << '\n';
        if (t == -4)
            for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                if (product(i,j) == -4) adj[i].reset(j);
    }
    std::cout << "all four cases excluded\n";
}
