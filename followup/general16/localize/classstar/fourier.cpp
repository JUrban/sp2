#define AS_LIBRARY
#include "../rotated/conflict.cpp"

int main() {
    init();
    vector<Vec> shell[4];
    map<Row, int> cases;
    Vec z{};
    for (int h : {0, 65535}) {
        support = h;
        pool.clear();
        enumerate(z, 0, 0, 0, 0);
        for (auto &[key, c] : pool)
            if (hamming[key.first]) {
                for (auto &y : c.U) {
                    int n = inner_product(y.begin(), y.end(), y.begin(), 0);
                    assert(n == 16 || n == 24);
                    shell[n / 8].push_back(y);
                }
            }
    }
    assert(shell[2].size() == 4320 && shell[3].size() == 61440);
    int h, v, s, m;
    while (cin >> h >> v >> s >> m) {
        Vec t{};
        for (int i = 0; i < 16; i++)
            t[i] = bit(h, i) + 2 * bit(v, i);
        int sh = accumulate(t.begin(), t.end(), 0);
        int q = (2 * s - sh + 256) % 8;
        assert(q % 4 == 0);
        t[0] += q;
        int a[4]{};
        for (int j : {2, 3}) {
            int b = 0;
            for (auto &y : shell[j]) {
                int d = inner_product(t.begin(), t.end(), y.begin(), 0);
                assert(d % 2 == 0);
                a[j] += int(d % 8 == 0) - int(d % 4 == 0 && d % 8);
                b += int((d - 2) % 8 == 0) - int((d + 2) % 8 == 0);
            }
            assert(b == 0);
        }
        cout << h << " " << v << " " << s << " " << m << " F2 " << a[2] << " F3 " << a[3]
             << " total " << (512 + 16 * a[2] + a[3]) << "\n";
    }
}
