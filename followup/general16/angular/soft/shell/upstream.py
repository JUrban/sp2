"""Build a second, full-degree checker from the included KR code."""

from pathlib import Path
import shutil
import sys
import types

here = Path(__file__).resolve().parent
repo = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(repo))
from combine import patch, combine
from tilt import tilted

root = Path(sys.argv[2]).resolve()
src = repo / "kr" / "upper_bounds"
for source in [src / "triple.cpp", *src.glob("*.hpp")]:
    shutil.copyfile(source, root / source.name)
combine(root)
tilted(root, types.SimpleNamespace(neighbors=types.SimpleNamespace(corrections=None)), True)
cc = root / "triple.cpp"
patch(cc, "I gram_unit = unit;", "I shell = unit;\nI gram_unit = unit;")
patch(
    cc,
    "  if (!(std::cin >> d)",
    """  int64_t radius;
  if (!(std::cin >> radius) || radius<1 || radius>=(1LL<<29))return 2;
  gram_unit = shell = 8*I(radius);
  if (!(std::cin >> d)""",
)
pp = root / "bisectors.hpp"
s = pp.read_text()
a = s.index("      bool rank = dimension")
b = s.index("      // The hinge dominates", a)
s = (
    s[:a]
    + """      bool rank = side == 0 &&
          (2*shell- unit)*(2*shell+a+b) > 15*unit*(2*unit-2*shell-a-b);
"""
    + s[b:]
)
a = s.index("        I budget = rank")
b = s.index("        if (count) budget", a)
s = (
    s[:a]
    + """        I budget = rank ? 15*(unit-shell-t) : ceil_div((2*shell-unit)*L,unit);
"""
    + s[b:]
)
pp.write_text(s)
patch(pp, "B0 * (unit + a)", "B0 * (shell + a)")
patch(pp, "unit + slope *", "shell + slope *", 2)
patch(pp, "unit*(unit+(slope", "unit*(shell+(slope", 2)
pp = root / "tilt.hpp"
patch(pp, "(unit / 2)", "(shell / 2)")
patch(
    pp,
    "(count + 1) * half_square(t)",
    "ceil_div((2*shell-unit)*half_square(t),unit)+count*half_square(t)",
)
