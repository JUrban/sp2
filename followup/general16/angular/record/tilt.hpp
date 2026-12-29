// Add to a temporary copy of the upstream checker after the original headers.
// A row is a mesh, the knot index, signed multipliers in units of 1/64,
// and a nonnegative dyadic price. Add half the price in each order.
namespace tilted {
struct Row {
  int mesh, index, P, Q;
  int64_t price;
};
std::vector<Row> list;
bool read() {
  int count;
  if (!(std::cin >> count) || count <= 0 || count > 1024)
    return false;
  for (int j = 0; j < count; ++j) {
    Row r;
    if (!(std::cin >> r.mesh >> r.index >> r.P >> r.Q >> r.price))
      return false;
    if ((r.mesh != 16 && r.mesh != 64 && r.mesh != 128) || r.index < -r.mesh ||
        r.index > r.mesh / 2 || r.P < -96 || r.P > 96 || !r.P || r.Q < -96 || r.Q > 96 || !r.Q ||
        !bisectors::valid_price(r.price) || r.price == 0)
      return false;
    list.push_back(r);
  }
  return true;
}

void add(const Box &box, Edge &x, Edge &y, Edge &z) {
  using bisectors::ceil_div;
  using bisectors::floor_div;
  Edge *edge[] = {&x, &y, &z};
  for (int k = 0; k < 3; ++k) {
    auto [a, b] = box[k];
    for (auto r : list) {
      I step = unit / r.mesh, center = step * r.index;
      if (a >= center + step || b <= center - step)
        continue;
      auto price = [&](I t) {
        I v = unit - r.mesh * std::max(t - center, center - t);
        return r.price * std::max(I(0), v);
      };
      for (int ord = 0; ord < 2; ++ord) {
        int j = (k + 1 + ord) % 3, l = 3 - k - j;
        I u = r.P, v = r.Q;
        I left = u * (u < 0 ? box[j].b : box[j].a) + v * (v < 0 ? box[l].b : box[l].a);
        I wj = std::abs(r.P) * (box[j].b - box[j].a);
        I wl = std::abs(r.Q) * (box[l].b - box[l].a);
        I right = left + wj + wl;
        auto half_square = [&](I t) { return ((u * u + v * v) * (unit / 2) + u * v * t) * unit; };
        I mid = std::max(I(0), (left + right) / 2);
        I count = mid * mid > half_square((a + b) / 2) ? bisectors::others : 0;
        I mn = std::max(I(0), left), mx = std::max(I(0), right);
        if (mn * mn <= std::max(half_square(a), half_square(b)) &&
            mx * mx > std::min(half_square(a), half_square(b))) {
          crease = true;
          if (reverse_choice)
            count = bisectors::others - count;
        }
        // s and L carry additional factors 64 and 4096. Use a
        // tangent of the square of the positive part or use zero.
        auto term = [&](I t_price, I t, I s) {
          I f = (count + 1) * half_square(t) + count * mid * (mid - 2 * s);
          return ceil_div(price(t_price) * ceil_div(f, 8192 * unit), unit * unit);
        };
        I A = term(a, a, left), B = term(a, a, right);
        I C = term(b, b, left), D = term(b, b, right);
        I slope = (C + D - A - B) / 2, ds = (B + D - A - C) / 2;
        I top = std::max(A, B - ds);
        // Include both s endpoints at every middle and right coefficient.
        for (I t = a; t < b;) {
          I end = std::min(b, step * (floor_div(t, step) + 1));
          for (int h = 0; h <= 1; ++h) {
            I s = h ? right : left;
            I t1 = term(end, end, s) - floor_div((end - a) * slope, b - a);
            I t2 = ceil_div(term(t, end, s) + term(end, t, s), 2) -
                   floor_div((end + t - 2 * a) * slope, 2 * (b - a));
            top = std::max(top, std::max(t1, t2) - h * ds);
          }
          t = end;
        }
        for (int i = 0; i <= d; ++i) {
          (*edge[k])[i] += top + ceil_div(i * slope, d);
          (*edge[j])[i] += ceil_div((u < 0 ? d - i : i) * ds * wj, d * (wj + wl));
          (*edge[l])[i] += ceil_div((v < 0 ? d - i : i) * ds * wl, d * (wj + wl));
        }
      }
    }
  }
}
} // namespace tilted
