// Independent integer Fourier transform on G / 2L.
// Compile with c++ -O3 -std=c++20 check.cc -o check and run ./check
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <vector>

using Point = std::array<int, 16>; // Twice the physical coordinates.
using Basis = std::array<Point, 16>;
constexpr int n = 1 << 24;
constexpr int scale = 1 << 16;

void check(bool condition) {
    if (!condition) std::abort();
}

struct Gaussian {
    std::int64_t re = 0, im = 0;
    Gaussian operator+(Gaussian z) const { return {re + z.re, im + z.im}; }
    Gaussian operator-(Gaussian z) const { return {re - z.re, im - z.im}; }
    Gaussian times_i() const { return {-im, re}; }
};

Basis generators() {
    Basis a{};
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < 16; ++i) a[j][i] = (i >> j) & 1;
        a[4+j][0] = a[4+j][1 << j] = 2;
    }
    a[8].fill(1);
    a[9][0] = 4;
    int m = 10;
    for (int j = 0; j < 4; ++j) {
        for (int k = j+1; k < 4; ++k) {
            for (int i = 0; i < 16; ++i)
                a[m][i] = 2 * a[j][i] * a[k][i];
            ++m;
        }
    }
    check(m == 16);
    return a;
}

// The first 8 digits encode i^(2 y.g), the last 8 encode (-1)^(y.g).
int index(const Point &y) {
    static const Basis a = generators();
    int q = 0;
    for (int j = 0; j < 16; ++j) {
        int b = 0;
        for (int i = 0; i < 16; ++i) b += y[i] * a[j][i];
        b = (b % 8 + 8) % 8;
        if (j < 8) {
            check(b % 2 == 0);
            q |= (b/2) << (2*j);
        } else {
            check(b % 4 == 0);
            q |= (b/4) << (8+j);
        }
    }
    return q;
}

bool odd(int q) {
    return std::popcount(unsigned(q & (q >> 8) & 0x55)) % 2;
}

void transform(std::vector<Gaussian>& f) {
    for (int r = 1; r < (1<<16); r *= 4) {
        for (int h = 0; h < n; h += 4*r) {
            for (int j = h; j < h+r; ++j) {
                Gaussian a=f[j], b=f[j+r], c=f[j+2*r], d=f[j+3*r];
                f[j]     = (a+c)+(b+d);
                f[j+r]   = (a-c)+(b-d).times_i();
                f[j+2*r] = (a+c)-(b+d);
                f[j+3*r] = (a-c)-(b-d).times_i();
            }
        }
    }
    for (int r = 1<<16; r < n; r *= 2) {
        for (int h = 0; h < n; h += 2*r) {
            for (int j = h; j < h+r; ++j) {
                Gaussian a=f[j], b=f[j+r];
                f[j]=a+b;
                f[j+r]=a-b;
            }
        }
    }
}

int main() {
    std::vector<Gaussian> f(n);
    int parity_count = 0;
    for (int j = 0; j < n; ++j) {
        if (odd(j)) {
            f[j].re = -1;
            ++parity_count;
        }
    }
    check(parity_count == 120 * scale);
    f[0].re = scale;
    int roots = 0, outer = 0;
    auto insert = [&](Point y) {
        int t = 0;
        for (int u : y) t += u*u;
        int j = index(y);
        if (t == 8) {
            check(f[j].re == 0);
            f[j].re += scale/32;
            ++roots;
        } else {
            check(t == 12 && f[j].re == -1);
            f[j].re += scale/256;
            ++outer;
        }
    };
    for (int i = 0; i < 16; ++i) for (int j = 0; j < i; ++j)
        for (int a : {-2,2}) for (int b : {-2,2}) {
            Point y{};
            y[i] = a;
            y[j] = b;
            insert(y);
        }
    for (unsigned a = 1; a < 16; ++a) for (int b : {0,1}) {
        for (unsigned z = 0; z < 256; ++z) {
            Point y{};
            int j = 0;
            for (unsigned i = 0; i < 16; ++i)
                if (std::popcount(i & a) % 2 == b)
                    y[i] = 1 - 2*int((z >> (j++)) & 1);
            check(j == 8);
            if (std::popcount(z) % 2 == 0) insert(y);
            else for (int i = 0; i < 16; ++i) if (!y[i]) {
                y[i] = 2; insert(y);
                y[i] = -2; insert(y);
                y[i] = 0;
            }
        }
    }
    check(roots == 4320 && outer == 61440);
    std::cout << "Shells " << roots << " " << outer << " odd " << parity_count << "\n";
    transform(f);
    check(f[0].re == 256 * scale);
    std::map<std::int64_t, int> histogram;
    for (const auto& y : f) {
        check(y.im == 0 && y.re >= 0);
        ++histogram[y.re];
    }
    std::cout << "Twice Fourier value and multiplicity\n";
    for (auto [x,k] : histogram) {
        check(2*x % scale == 0);
        std::cout << (2*x)/scale << " " << k << "\n";
    }
    std::cout << "All " << n << " entries passed\n";
}
