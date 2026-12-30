"""Build a second sector verifier using a temporary copy of the contact code.

Kravatskiy's upstream files are vendored with the license under angular/record.
The mesh, subdivisions, input, and projections are adapted here.
"""

from pathlib import Path
from runpy import run_path
import shutil
import sys

here = Path(__file__).resolve().parent
old = here.parents[2] / "angular" / "record"
w = Path(sys.argv[1])
shutil.copytree(old / "kr" / "upper_bounds", w)
shutil.copy(old / "kr" / "LICENSE", w)
run_path(str(old / "combine.py"))["combine"](w)
cpp = w / "triple.cpp"
src = cpp.read_text()


def rep(a, b, n=1):
    global src
    if src.count(a) != n:
        raise RuntimeError("Missing or repeated source " + a)
    src = src.replace(a, b)


def region(left, right, changed):
    global src
    i = src.index(left)
    src = src[:i] + changed + src[src.index(right, i) :]


rep(
    "constexpr I unit = I(1) << 32;",
    """constexpr I unit = I(ANGLE_UNIT);
static_assert((I(1)<<28) <= unit && unit <= (I(1)<<29));""",
)
rep("3000000 : 1000000", "60000000 : 1000000")
rep('#include "projected9.hpp"', '#include "projected9.hpp"\n#include "tilt.hpp"')
region(
    "      bisectors::add(box, a, b, c);",
    "      I bound = top;",
    """      tilted::add(box, a, b, c);
""",
)
region(
    "      bisectors::add(box,x,y,z);",
    "      reverse_choice = false;",
    """      tilted::add(box,x,y,z);
""",
)
# Cut first at 0 rather than at -1/2, then bisect. Defer two splits on narrow axes.
region(
    "  I m = (r.a + r.b) / 2;",
    "  // One pair of child buffers",
    """  if (depth < 6 && r.a == unit/2) {
    std::vector<Word> next(p.size());
    for (int i=0;i<h;i++)
      for (int j=0;j<h*h;j++)next[h*j+i]=p[h*h*i+j];
    return check(next,{box[1],box[2],r},depth+1,{e[1],e[2],e[0]});
  }
  bool thirds = depth < 3 && r.a == -unit && r.b == unit/2;
  I m = thirds ? 0 : (r.a+r.b)/2;
  if (m<=r.a || m>=r.b || (!thirds && m*2!=r.a+r.b)) return false;
  auto mean = [thirds](I a,I b) -> I {
    if (thirds) return bisectors::ceil_div(a+2*b,3);
    return (a+b+1)>>1;
  };
""",
)
rep("p[j] = (p[j] + p[j + z] + 1) >> 1;", "p[j] = mean(p[j],p[j+z]);")
rep("v[i] = (v[i] + v[i + 1] + 1) >> 1;", "v[i] = mean(v[i],v[i+1]);")
region(
    "  bool local = argc ==",
    "  h = d + 1;",
    """  if (argc!=1) return 2;
  neighbors=common_mode=coupled=bisector_mode=true;
  int zone;
  int64_t actual,cap;
  if (!(std::cin>>zone>>actual>>cap>>d) || zone<0 || zone>3 ||
      actual!=unit || cap<=unit/2 || cap>=unit ||
      d!=(zone==0?36:39) || (I(-3)>>1)!=-2) return 2;
""",
)
rep("Poly p(h * h * h + (coupled ? 2 * d + 1 : 0));", "Poly p(h*h*h+3*(2*d+1));")
region(
    "  for (int i = 0; i < h; i++)\n    for (int j = 0; j < h; j++)\n      for (int k = 0; k < h; k++) {\n        I x = p[",
    "  int threads = 1;",
    """  Edges y{};
  Box box;
  for (int i=0;i<3;i++){
    auto q=p.begin()+h*h*h+(2*d+1)*i;
    std::copy(q,q+2*d+1,y[i].begin());
    box[i]=(i+zone>=3)? Range{unit/2,cap} : Range{-unit,unit/2};
  }
  p.resize(h*h*h);
  bisectors::dimension=16;
  if(!(std::cin>>bisectors::others) || bisectors::others<2 ||
     bisectors::others>9998 || !tilted::read())return 2;
  std::string rest;
  if(std::cin>>rest)return 2;
  allow_reduction=false;
""",
)
rep("return check(p, {r, r, r}, 0, {edge, edge, edge});", "return check(p,box,0,y);")
rep(
    '" boxes=" << visits',
    '" N=" << bisectors::others + 2 << " sector=" << zone << " boxes=" << visits',
)
cpp.write_text(src)
shutil.copy(old / "tilt.hpp", w / "tilt.hpp")
