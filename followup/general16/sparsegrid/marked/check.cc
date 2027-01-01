// Extra nonnegative terms for the four-shell test in the reciprocal grid.
// Run in this directory with five/ and mean/ adjacent.
#define FIVE_LIBRARY
#include "../five/check.cc"

int main() {
    make_shell();
    ifstream trees("../mean/trees.txt"), cells("../five/cells.txt"), data("certificate.txt"),
        marks("multipliers.txt");
    Classes a(trees);
    Identities id(a);
    Grid g(cells);
    Test t(g, a, id, cells);
    // All coordinates are doubled. The extra rows need no orbit sizes.
    auto product = [&](int x, int y) {
        return inner_product(g.points[x].begin(), g.points[x].end(), g.points[y].begin(), 0);
    };
    int p = g.origin[2];
    check(product(p, p) == 16, "contact");
    for (int j : {15, 17}) {
        int k = -1;
        Z z;
        check(bool(marks >> k >> z) && k == j && z >= 0, "mark multiplier");
        int w = g.rep[offset[2] + j];
        check(product(w, w) == 16 && product(w, p) == 8, "mark geometry");
        auto add = [&](int x, int m) { t.term(t.triples + g.label(w, x), m * z); };
        add(w, 24);
        add(p, -24);
        int count = 0;
        for (int q = g.origin[2]; q < g.origin[4]; ++q)
            if (product(q, p) == 12) {
                check(product(q, q) == 16 && product(q, w) % 2 == 0, "cap geometry");
                add(q, -product(q, w) / 2);
                ++count;
            }
        check(count == 960, "cap size");
        cout << "Mark " << j << " cap " << count << " multiplier " << z << endl;
    }
    t.verify(data);
    Z upper = t.weight[0];
    for (int i = 1; i < (int)t.weight.size(); ++i)
        if (t.root(i) != t.root(t.zero) && t.weight[i] > 0)
            upper += t.weight[i];
    check(256000000 * t.vacancy < 1029653 * (t.vacancy - upper), "stronger target");
    cout << "PASS. The relative density is below 1.029653." << endl;
}
