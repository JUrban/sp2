// Regression test. This is separate from the exhaustive certificate replays.
#include <gmpxx.h>
#include <random>
#define main subdivision_driver
#include "../record/cover.cpp"
#undef main

namespace first {
using I = __int128_t;
constexpr I unit = I(1) << 32;
struct Range {
  I a, b;
};
using Box = std::array<Range, 3>;
using Edge = std::array<I, 105>;
int d;
bool crease, reverse_choice;
#include "../record/kr/upper_bounds/bisectors.hpp"
#include "../record/tilt.hpp"
} // namespace first

using N = mpz_class;
N val(Z v) {
  check(v >= INT64_MIN && v <= INT64_MAX);
  return N(I(v));
}
std::mt19937_64 gen(20261229);

void one(int it) {
  constexpr int degrees[] = {5, 7, 36, 52};
  int d = degrees[it % 4];
  first::d = d;
  int mesh = it % 3 == 0 ? 16 : (it % 3 == 1 ? 64 : 128);
  int pos = int(gen() % (mesh * 3 / 2 + 1)) - mesh;
  auto coeff = []() -> int { return (gen() % 2 ? 1 : -1) * int(1 + gen() % 96); };
  int p = coeff(), q = coeff();
  if (it % 13 == 0)
    p = 96, q = -96;
  if (it % 17 == 0)
    p = 96, q = 96;
  int m = 1 + gen() % 9998;
  I hi = min((I(1) << 40), (I(1) << 53) / m);
  I price = it % 2 ? hi : 1 + gen() % hi;
  first::bisectors::others = other = m;
  first::tilted::list = {{mesh, pos, p, q, price}};
  charges = {{mesh, pos, price, 12, p, q}, {mesh, pos, price, 12, q, p}};
  mode = 2;
  Rect box{};
  first::Box fb{};
  for (int k = 0; k < 3; ++k) {
    int l = it % 19 == 0 ? 0 : gen() % 29;
    I sh = U >> l;
    I x = k == 0 ? pos * (U / mesh) : I(gen() % (3 * U / 2 + 1)) - U;
    I off = gen() % (sh + 1);
    I lo = clamp(x - off, -U, U / 2 - sh);
    box[k] = {lo, lo + sh};
    fb[k] = {8 * lo, 8 * (lo + sh)};
  }

  N den = N(U) * d;
  N mul = 8192 * den * den * den;
  for (int rev = 0; rev <= 1; ++rev) {
    first::reverse_choice = rev;
    first::Edge f[3]{};
    first::tilted::add(fb, f[0], f[1], f[2]);
    bool crossing = false;
    Plane g = allowance(box, crossing, rev);
    for (int r = 0; r < 12; ++r) {
      N x[3], top1 = 0, top2 = val(g.base) * d;
      for (int k = 0; k < 3; ++k) {
        int j = r < 8 ? (r >> k & 1) * d : int(gen() % (d + 1));
        x[k] = N(box[k].first) * (d - j) + N(box[k].second) * j;
        top1 += val(f[k][j]);
        top2 += val(g.slopes[k]) * j;
      }
      N score = 0;
      for (int k = 0; k < 3; ++k) {
        N hat = den - abs(mesh * x[k] - pos * den);
        if (hat < 0)
          continue;
        N twol = (p * p + q * q) * den * den + 2 * p * q * x[k] * den;
        N pay = twol;
        for (int sign = 0; sign < 2; ++sign) {
          N s = p * x[(k + 1 + sign) % 3] + q * x[(k + 2 - sign) % 3];
          if (s <= 0)
            continue;
          N part = s * s - twol / 2;
          if (part > 0)
            pay -= m * part;
        }
        score += price * hat * pay;
      }
      check(top1 * mul >= score && top2 * mul >= d * score);
    }
  }
}

int main() {
  constexpr int count = 25000;
  for (int j = 0; j < count; ++j)
    one(j);
  cout << "PASS " << count << " boxes, " << count * 2 * 12 * 2 << " exact comparisons\n";
}
