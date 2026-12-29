"""Optional speedup on boxes crossed by a hinge. Apply to temporary files only."""


def patch(path, before, after, times=1):
    source = path.read_text()
    if source.count(before) != times:
        raise ArithmeticError("Unexpected source in " + str(path))
    path.write_text(source.replace(before, after))


def combine(root):
    cpp = root / "triple.cpp"
    patch(
        cpp,
        '#include "bisectors.hpp"',
        r"""
thread_local bool reverse_choice = false, crease = false;
std::atomic<long> blends{0};
bool branch(I e, I s0, I w) {
  bool on = 2*unit + e*(2*s0+w-2*unit) > 0;
  if (unit + e*(s0-unit) <= 0 && unit + e*(s0+w-unit) > 0) {
    crease = true;
    if (reverse_choice) on = !on;
  }
  return on;
}
#include "bisectors.hpp" """.strip(),
    )
    patch(root / "common9.hpp", "2 * unit + e * (2 * s0 + w - 2 * unit) > 0", "branch(e, s0, w)", 2)
    patch(
        root / "bisectors.hpp",
        "// Either branch gives an upper bound on the whole interval.",
        r"""
      I big = std::max(I(0),s1), small = std::max(I(0),s0);
      if (A0*big*big > B0*unit*(unit+(slope>0?a:-b)) &&
          A0*small*small <= B0*unit*(unit+(slope>0?b:-a))) {
        crease = true;
        if (reverse_choice) c = others-c;
      }""",
    )
    patch(
        cpp,
        "      bisectors::add(box, a, b, c);",
        r"""
      crease = reverse_choice = false;
      bisectors::add(box, a, b, c);""",
    )
    line = "    if (top <= 0 || covered(top, box) || separated(v, box)) return true;"
    patch(
        cpp,
        line,
        line
        + r"""
    if (bisector_mode && common_mode && neighbors && crease && depth>=15) {
      // Both choices are upper bounds separately. Try a common 24-bit
      // convex combination, in the unscaled polynomial value.
      Edge x = reduced ? e[0] : major(e[0]);
      Edge y = reduced ? e[1] : major(e[1]);
      Edge z = reduced ? e[2] : major(e[2]);
      reverse_choice = true;
      bisectors::add(box,x,y,z);
      common9::add(box,x,y,z);
      common9::add_adaptive(box,x,y,z);
      bisectors::add_dense(box,x,y,z);
      projected9::add(box,x,y,z);
      reverse_choice = false;
      constexpr I S = I(1)<<24, maxv = I(1)<<96;
      I lo=0, hi=S;
      int r=0;
      for(int i=0;i<h && lo<=hi;i++) for(int j=0;j<h && lo<=hi;j++)
        for(int k=0;k<h;k++,r++) {
          I u=v[r], w=p[r]+x[i]+y[j]+z[k];
          if (u<=0 && w<=0) continue;
          if ((u>0 && w>0) || u<=-maxv || w<=-maxv || u>=maxv || w>=maxv) {
            lo=hi+1; break;
          }
          // Need q*u+(S-q)*w <= 0 at this ordinate.
          if (u>0) hi=std::min(hi, S*(-w)/(u-w));
          if (w>0) lo=std::max(lo, (S*w+w-u-1)/(w-u));
          if (lo>hi) break;
        }
      if(lo<=hi) { ++blends; return true; }
    }""",
    )
    patch(
        cpp,
        '" multipliers=" << multipliers',
        '" multipliers=" << multipliers << " blends=" << blends',
    )
