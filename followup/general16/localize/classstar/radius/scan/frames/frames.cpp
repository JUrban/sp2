// Exact finite check for the one-frame extension in array16.tex.
// C++20 with assertions. No input files or numerical solver.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for this proof.
#endif
using namespace std;
using Mask = uint32_t;
using List = vector<int>;
using Coords = array<int, 16>;
using Perm = array<int, 32>;
constexpr Mask bit(int i) { return Mask(1) << i; }
constexpr int first(Mask m) { return countr_zero(m); }
constexpr int axis(int i) { return i % 16; }
constexpr int opposite(int i) { return i ^ 16; }
constexpr Mask reverse_signs(Mask a) { return rotl(a, 16); }
constexpr int value(Mask a, int i) { return int(a >> i & 1) - int(a >> opposite(i) & 1); }
constexpr int crossing(int x, int s) {
    return ((popcount(unsigned(x & s & 15)) + (x >> 4) + (s >> 4)) & 1) ? -1 : 1;
}
int dot(const Coords &a, const Coords &b) {
    return inner_product(a.begin(), a.end(), b.begin(), 0);
}

// The row side and column side of the positive degree-two graph.
// At each of the 16 entries, helpers lists all possibly rescuing rows.
struct Form {
    Mask rows, columns;
    array<int, 16> cell;
    array<Mask, 16> helpers;
    Form(Mask a, Mask b) : rows(a), columns(b) {
        int k = 0;
        for (Mask r = a; r; r &= r - 1) {
            int x = first(r);
            Mask incident = 0;
            for (Mask h = b; h; h &= h - 1)
                if (crossing(x, first(h)) < 0)
                    incident |= bit(first(h));
            assert(popcount(incident) == 2);
            for (Mask h = incident; h; h &= h - 1) {
                int s = first(h), t = first(incident ^ bit(s));
                Mask help = 0;
                for (int j = 0; j < 32; j++)
                    if (!(a & bit(j)) && j != opposite(x) && crossing(j, s) > 0 &&
                        crossing(j, t) > 0)
                        help |= bit(j);
                cell[k] = 32 * x + s;
                helpers[k] = help;
                ++k;
            }
        }
        assert(k == 16);
    }
};
vector<Form> forms;
unordered_map<Mask, int> index_of;
void enumerate(int i, int left, Mask a) {
    if (!left) {
        Mask b = 0;
        for (int s = 0; s < 32; s++) {
            int h = 0;
            for (Mask r = a; r; r &= r - 1)
                h += crossing(first(r), s);
            if (h == 4)
                b |= bit(s);
            else if (h != -4 && h != 0)
                return;
        }
        assert(popcount(b) == 8);
        assert(index_of.emplace(a, int(forms.size())).second);
        forms.emplace_back(a, b);
        return;
    }
    if (16 - i < left)
        return;
    enumerate(i + 1, left, a);
    enumerate(i + 1, left - 1, a | bit(i));
    enumerate(i + 1, left - 1, a | bit(opposite(i)));
}
bool compatible(int i, int j) {
    Mask a = forms[i].rows, b = forms[j].rows;
    return popcount(a & b) - popcount(a & reverse_signs(b)) <= 4;
}

// Generate permutations and check the whole signed incidence matrix.
// Only witnessed transports matter. The exact group order is immaterial.
Perm identity_perm;
Perm inverse(const Perm &p) {
    Perm b;
    for (int i = 0; i < 32; i++)
        b[p[i]] = i;
    return b;
}
Perm compose(const Perm &a, const Perm &b) {
    Perm c;
    for (int i = 0; i < 32; i++)
        c[i] = a[b[i]];
    return c;
}
Mask image(const Perm &p, Mask a) {
    Mask b = 0;
    for (; a; a &= a - 1)
        b |= bit(p[first(a)]);
    return b;
}
void check_permutation(const Perm &p) {
    set<int> axes;
    for (int i = 0; i < 32; i++) {
        assert(p[i] >= 0 && p[i] < 32 && p[opposite(i)] == opposite(p[i]));
        axes.insert(p[i]);
    }
    assert(axes.size() == 32);
}
vector<Perm> generators() {
    vector<Perm> group;
    for (int j = 0; j < 8; j++) {
        Perm p = identity_perm;
        for (int i = 0; i < 32; i++) {
            if (j < 4)
                p[i] = i ^ (1 << j);
            if (j == 4)
                p[i] = i ^ (2 * (i & 1));
            if (j == 5)
                p[i] = (i & 16) | ((i << 1) & 15) | ((i & 15) >> 3);
            if (j == 6)
                p[i] = opposite(i);
            if (j == 7)
                p[i] = i ^ (16 * (i & 1));
        }
        check_permutation(p);
        Perm q;
        for (int s = 0; s < 32; s++) {
            int t = 0;
            for (; t < 32; t++) {
                int i = 0;
                while (i < 32 && crossing(i, s) == crossing(p[i], t))
                    ++i;
                if (i == 32)
                    break;
            }
            assert(t < 32);
            q[s] = t;
        }
        check_permutation(q);
        for (int s = 0; s < 16; s++)
            for (int t = 0; t < 16; t++)
                assert(axis(q[s ^ t]) == (axis(q[s]) ^ axis(q[t]) ^ axis(q[0])));
        group.push_back(p);
    }
    return group;
}
List orbit_of;
struct Orbit {
    int pivot;
    set<Perm> sym;
};
vector<Orbit> reduce_forms() {
    iota(identity_perm.begin(), identity_perm.end(), 0);
    auto gen = generators();
    vector<Orbit> out;
    orbit_of.assign(forms.size(), -1);
    vector<Perm> path(forms.size());
    for (int p = 0; p < int(forms.size()); p++)
        if (orbit_of[p] < 0) {
            Orbit o{p, {}};
            orbit_of[p] = p;
            path[p] = identity_perm;
            List queue = {p};
            for (size_t j = 0; j < queue.size(); j++)
                for (auto &a : gen) {
                    int i = queue[j];
                    int k = index_of.at(image(a, forms[i].rows));
                    Perm h = compose(a, path[i]);
                    if (orbit_of[k] < 0) {
                        queue.push_back(k);
                        orbit_of[k] = p;
                        path[k] = h;
                    } else {
                        assert(orbit_of[k] == p);
                        o.sym.insert(compose(inverse(path[k]), h));
                    }
                }
            for (const auto &g : o.sym)
                assert(image(g, forms[p].rows) == forms[p].rows);
            assert(o.sym.count(identity_perm));
            cout << "orbit " << p << " size " << queue.size() << " transports "
                 << o.sym.size() << endl;
            out.push_back(move(o));
        }
    return out;
}

// Enumerate necessary possibilities for an ordinary contact at cell y.
// z = contact - y. Each Coords is the list of products of z with the
// columns oriented against x, in axis order. If required>=0 then impose
// the lemma giving a product -2 with that exceptional contact.
Mask positive_rows[32];
struct Candidates {
    int x, s, oriented[16];
    Mask available[16];
    Candidates(Mask P, int y) : x(y / 32), s(y % 32) {
        assert(crossing(x, s) < 0 && (P & bit(x)));
        for (int i = 0; i < 16; i++) {
            oriented[i] = crossing(x, i) < 0 ? i : opposite(i);
            available[i] =
                P & ~bit(opposite(x)) & positive_rows[oriented[i]] & positive_rows[s];
        }
    }
    bool allowed(const Coords &z, const List &H) const {
        for (int j : H) {
            const Form &f = forms[j];
            int twice = 2 * (value(f.rows, x) + value(f.columns, s));
            for (int i = 0; i < 16; i++)
                if (z[i])
                    twice += z[i] * value(f.columns, oriented[i]);
            if (twice > 4)
                return false;
        }
        return true;
    }
    // Iterate over the three positive terms. Their binary sum fixes the negative index.
    template <class Add> void visit(const List &H, Add add, int required = -1) const {
        Mask choices = 65535 ^ bit(axis(s));
        if (required < 0) {
            for (Mask h = choices; h; h &= h - 1) {
                int i = first(h);
                Coords u = {};
                u[i] = 2;
                if (allowed(u, H))
                    add(i, u);
            }
        } else {
            Mask V = forms[required].columns;
            assert(value(V, s) == 1);
            for (int i = 0; i < 16; i++)
                if (value(V, oriented[i]) != -1)
                    choices &= ~bit(i);
            assert(popcount(choices) == 6);
        }
        for (Mask r = choices; r; r &= r - 1)
            for (Mask h = r & (r - 1); h; h &= h - 1)
                for (Mask k = h & (h - 1); k; k &= k - 1) {
                    int a = first(r), b = first(h), c = first(k), t = a ^ b ^ c;
                    if (t == axis(s) ||
                        !(available[a] & available[b] & available[c] & available[t]))
                        continue;
                    if (required >= 0 && value(forms[required].columns, oriented[t]) != 1)
                        continue;
                    Coords z = {};
                    z[t] = -1;
                    z[a] = z[b] = z[c] = 1;
                    if (allowed(z, H))
                        add(t, z);
                }
    }
    // Return twice the products of y+z with the positively signed column axes.
    Coords contact(const Coords &z) const {
        Coords q;
        for (int i = 0; i < 16; i++)
            q[i] = crossing(x, i) + 2 * (oriented[i] < 16 ? 1 : -1) * z[i] +
                   4 * value(bit(s), i);
        assert(dot(q, q) == 32);
        return q;
    }
};

// Search a single cell, grouping the unit and the possible negative terms
// at each axis. A group can give a unit, a four-term vector, both, or neither.
uint64_t local_nodes = 0;
struct BasisSearch {
    array<vector<Coords>, 16> groups;
    vector<Coords> chosen;
    int price(const Coords &z) const {
        int n = 0;
        for (auto &k : chosen) {
            int g = dot(k, z);
            if (g > 0)
                return 100;
            n -= g;
        }
        return n;
    }
    bool fill(Mask slots, int target, int budget) {
        if (target == 0)
            return true;
        if (!slots || popcount(slots) + budget / 2 < target)
            return false;
        local_nodes++;
        int i = first(slots);
        for (Mask k = slots; k; k &= k - 1)
            if (groups[first(k)].size() < groups[i].size())
                i = first(k);
        slots ^= bit(i);
        const auto &group = groups[i];
        for (auto &v : group) {
            int h = price(v);
            if (h > budget)
                continue;
            chosen.push_back(v);
            if (fill(slots, target - 1, budget - h))
                return true;
            if (v[i] == -1 && target >= 2 && group.front()[i] == 2) {
                int extra = price(group.front());
                if (extra + h <= budget) {
                    chosen.push_back(group.front());
                    if (fill(slots, target - 2, budget - h - extra))
                        return true;
                    chosen.pop_back();
                }
            }
            chosen.pop_back();
        }
        return fill(slots, target, budget);
    }
    bool exists(Mask P, int y, const List &H, int target) {
        assert(target >= 11 && target <= 14);
        Candidates(P, y).visit(H, [&](int i, const Coords &z) { groups[i].push_back(z); });
        return fill(65535 ^ bit(axis(y)), target, 2 * (14 - target));
    }
};

// Check one specified subset of exceptional contacts, handling any
// additional losses by the tests of Sections 6 and 7.
using Cells = bitset<1024>;
uint64_t queries = 0, simple = 0, extra = 0, conflicts = 0;
int caps[15] = {};
bool subset_ok(Mask P, const List &H) {
    ++queries;
    int need = 2 * int(H.size()) - 1;
    Cells take;
    for (int k : H)
        for (int i = 0; i < 16; i++)
            if (!(P & forms[k].helpers[i]))
                take[forms[k].cell[i]] = true;
    if (int(take.count()) >= need) {
        simple++;
        return true;
    }

    vector<pair<int, Coords>> forced;
    for (int j : H)
        for (int y : forms[j].cell)
            if (!take[y]) {
                Candidates c(P, y);
                int count = 0;
                Coords q;
                c.visit(
                    H,
                    [&](int, const Coords &z) {
                        count++;
                        q = z;
                    },
                    j);
                if (!count)
                    take[y] = true;
                else if (count == 1)
                    forced.emplace_back(y, c.contact(q));
            }
    if (int(take.count()) >= need) {
        extra++;
        return true;
    }
    Cells used = take;
    int gain = 0;
    for (auto &[y, a] : forced)
        if (!used[y])
            for (auto &[w, b] : forced)
                if (!used[w]) {
                    int h = dot(a, b);
                    if (h > 16 && h < 32) {
                        gain++;
                        used[y] = used[w] = true;
                        break;
                    }
                }
    int now = int(take.count()) + gain;
    if (now >= need) {
        conflicts++;
        return true;
    }

    // Refine only cells already counted, so these savings are disjoint from gain.
    for (int y = 0; y < 1024; y++)
        if (take[y]) {
            int c = 0;
            for (int j : H)
                for (int t : forms[j].cell)
                    if (t == y)
                        ++c;
            if (c < 2)
                continue;
            for (int k = 14; k >= 13; k--) {
                if (c < 16 - k || BasisSearch().exists(P, y, H, k))
                    break;
                caps[k]++;
                if (++now >= need)
                    return true;
            }
        }
    // A same-column exchange costs at least three losses at each end.
    // Count only the basic losses elsewhere in this last, separate test.
    for (int y = 0; y < 1024; y++)
        if (take[y]) {
            int elsewhere = int(take.count()) - 1;
            bool alone = true;
            for (int t = y % 32; t < 1024; t += 32)
                if (t != y && take[t])
                    alone = false;
            if (!alone || elsewhere + 6 < need)
                continue;
            int k = 16 + elsewhere - need;
            if (k >= 11 && k <= 14 && !BasisSearch().exists(P, y, H, k)) {
                caps[k]++;
                return true;
            }
        }
    cerr << "failed " << hex << P << dec << " at";
    for (int i : H)
        cerr << " " << i;
    cerr << endl;
    return false;
}

// Permit one request to go to a dummy cell by parity. We may also
// reserve a cell for two forms which cannot be present together.
constexpr int dummy = 1024;
struct Check {
    int pivot;
    Mask P;
    int owner[1025];
    int seen[1025] = {};
    int stamp = 0;
    int request[84000] = {};
    Cells reserved;
    uint64_t branches = 0, matched = 0, terminal = 0, maxpool = 0;
    set<List> already;
    bool eligible(int j, int y) const {
        if (y == dummy)
            return true;
        auto &f = forms[j];
        for (int e = 0; e < 16; e++)
            if (f.cell[e] == y)
                return !(f.helpers[e] & P);
        return false;
    }
    bool push(int j) {
        auto &f = forms[j];
        for (int e = 0; e <= 16; e++)
            if (e == 16 || !(P & f.helpers[e])) {
                int t = e == 16 ? dummy : f.cell[e];
                if ((t != dummy && reserved[t]) || seen[t] == stamp)
                    continue;
                seen[t] = stamp;
                if (owner[t] < 0 || push(owner[t])) {
                    owner[t] = j;
                    return true;
                }
            }
        return false;
    }
    // Success returns the empty list. On failure, return a guide for branching.
    List try_match(const List &V) {
        reserved.reset();
        for (int i : V)
            request[i] = 2;
        for (;;) {
            fill(begin(owner), end(owner), -1);
            List blocked;
            for (int j : V) {
                for (int t = 0; t < request[j]; t++) {
                    ++stamp;
                    if (!push(j)) {
                        blocked = {j};
                        for (int y = 0; y <= dummy; y++)
                            if (seen[y] == stamp) {
                                assert(owner[y] >= 0);
                                blocked.push_back(owner[y]);
                            }
                        sort(blocked.begin(), blocked.end());
                        blocked.erase(unique(blocked.begin(), blocked.end()), blocked.end());
                        break;
                    }
                }
                if (!blocked.empty())
                    break;
            }
            if (blocked.empty()) {
                // Check the final assignment in addition to constructing it.
                for (int y = 0; y <= dummy; y++)
                    if (owner[y] >= 0) {
                        int j = owner[y];
                        assert(eligible(j, y) && (y == dummy || !reserved[y]));
                        request[j]--;
                    }
                for (int j : V)
                    assert(request[j] == 0);
                return {};
            }
            int cell = -1, a = -1, b = -1, best = 10000;
            for (int y = 0; y < dummy; y++)
                if (seen[y] == stamp) {
                    List here;
                    for (int j : blocked)
                        if (eligible(j, y))
                            here.push_back(j);
                    for (int x : here)
                        for (int j : here)
                            if (x < j && !compatible(x, j) && int(here.size()) < best) {
                                best = int(here.size());
                                a = x;
                                b = j;
                                cell = y;
                            }
                }
            if (cell < 0)
                return blocked;
            assert(!reserved[cell] && request[a] > 0 && request[b] > 0);
            assert(a != b && !compatible(a, b) && eligible(a, cell) && eligible(b, cell));
            reserved[cell] = true;
            request[a]--;
            request[b]--;
        }
    }
    void branch(const List &V) {
        branches++;
        auto blocked = try_match(V);
        if (blocked.empty()) {
            matched++;
            return;
        }
        int split = -1, best = 0;
        auto choose = [&](const List &part) {
            for (int j : part) {
                int g = 0;
                for (int k : V)
                    g += j != k && !compatible(j, k);
                if (g > best) {
                    split = j;
                    best = g;
                }
            }
        };
        choose(blocked);
        if (split < 0)
            choose(V);
        if (split >= 0) {
            List without, with;
            for (int j : V) {
                if (j != split)
                    without.push_back(j);
                if (j == split || compatible(j, split))
                    with.push_back(j);
            }
            assert(without.size() < V.size() && with.size() < V.size());
            branch(without);
            branch(with);
            return;
        }
        terminal++;
        assert(V.size() <= 20);
        auto it = find(V.begin(), V.end(), pivot);
        assert(it != V.end());
        for (Mask a = 0; a < bit(int(V.size())); a++)
            if (a & bit(int(it - V.begin()))) {
                List H;
                for (Mask m = a; m; m &= m - 1)
                    H.push_back(V[first(m)]);
                if (already.insert(H).second)
                    assert(subset_ok(P, H));
            }
    }
};

// Index candidates by the subset of the 24 unused signed rows needed
// in addition to the pivot. Exactly seven of these rows are added.
struct Sweep {
    const Orbit &orbit;
    Check test;
    Mask fixed;
    int place[32] = {}, index[24] = {};
    vector<int> head, next_index;
    vector<bool> seen;
    uint64_t cases = 0, raw = 0;
    explicit Sweep(const Orbit &o)
        : orbit(o), fixed(forms[o.pivot].rows), head(bit(24), -1),
          next_index(forms.size(), -1), seen(bit(24), false) {
        test.pivot = o.pivot;
        int i = 0;
        for (int j = 0; j < 32; j++)
            if (!(fixed & bit(j))) {
                place[j] = i;
                index[i++] = j;
            }
        assert(i == 24);
        for (int j = 0; j < int(forms.size()); j++) {
            if (orbit_of[j] > o.pivot || (j != o.pivot && !compatible(o.pivot, j)))
                continue;
            Mask x = compress(forms[j].rows & ~fixed);
            next_index[j] = head[x];
            head[x] = j;
        }
    }
    Mask compress(Mask a) const {
        assert(!(a & fixed));
        Mask b = 0;
        for (; a; a &= a - 1)
            b |= bit(place[first(a)]);
        return b;
    }
    Mask expand(Mask x) const {
        Mask a = 0;
        for (; x; x &= x - 1)
            a |= bit(index[first(x)]);
        return a;
    }
    void board(Mask x) {
        raw++;
        if (seen[x])
            return;
        cases++;
        Mask a = expand(x);
        assert(compress(a) == x && popcount(a) == 7);
        for (auto &p : orbit.sym)
            seen[compress(image(p, a))] = true;
        assert(seen[x]);
        test.P = fixed | a;
        test.already.clear();
        List pool;
        for (Mask h = x;; h = (h - 1) & x) {
            for (int j = head[h]; j >= 0; j = next_index[j])
                pool.push_back(j);
            if (!h)
                break;
        }
        test.maxpool = max<uint64_t>(test.maxpool, pool.size());
        test.branch(pool);
    }
    void generate(int size, Mask x, int top) {
        if (!size) {
            board(x);
            return;
        }
        for (int i = size - 1; i < top; i++)
            generate(size - 1, x | bit(i), i);
    }
    void run() {
        generate(7, 0, 24);
        assert(raw == 346104 && count(seen.begin(), seen.end(), true) == 346104);
        cout << "pivot " << orbit.pivot << " covered " << raw << " tested " << cases
             << " largest pool " << test.maxpool << " branches " << test.branches
             << " matches " << test.matched << " direct " << test.terminal << endl;
    }
};
int main() {
    for (int s = 0; s < 32; s++)
        for (int x = 0; x < 32; x++)
            if (crossing(x, s) > 0)
                positive_rows[s] |= bit(x);
    enumerate(0, 8, 0);
    assert(forms.size() == 84000);
    auto orbits = reduce_forms();
    for (auto &o : orbits)
        Sweep(o).run();
    cout << "direct sets " << queries << " basic " << simple << " replacement " << extra
         << " conflicting " << conflicts << endl;
    cout << "cells at 14 13 12 11";
    for (int i = 14; i >= 11; i--)
        cout << " " << caps[i];
    cout << " local nodes " << local_nodes << endl;
    cout << "PASS" << endl;
}
