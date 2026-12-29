"""Extra projection directions for the 16-dimensional calculation."""

from pathlib import Path
import shutil
from combine import patch


def extra_terms(data):
    """Integer columns of the additional list, including its length."""
    rows = data["tilt"]
    flat = [len(rows)]
    if not (1 <= len(rows) <= 1024 and data["n"] == 16):
        raise ValueError("unexpected tilted list")
    for row in rows:
        if len(row) != 5 or any(type(t) != int for t in row):
            raise ValueError("expected five integer columns")
        mesh, i, a, b, price = row
        if not (mesh in (16, 64, 128) and -mesh <= i <= mesh // 2):
            raise ValueError("tilted hat outside mesh")
        if not (0 < abs(a) <= 96 and 0 < abs(b) <= 96):
            raise ValueError("unexpected direction")
        if not (0 < price <= 1 << 40 and price * (data["N"] - 2) <= 1 << 53):
            raise ValueError("tilted price outside range")
        flat += row
    print(len(rows), "additional tilted prices.")
    return flat


def tilted(root, verifier, combine):
    """Extend the input and both passes at the affine envelopes."""
    base = verifier.neighbors.corrections

    def with_extra(data, check_local):
        return [*base(data, check_local), *extra_terms(data)]

    verifier.neighbors.corrections = with_extra
    cpp = root / "triple.cpp"
    shutil.copyfile(Path(__file__).with_suffix(".hpp"), root / "tilt.hpp")
    header = '#include "projected9.hpp"'
    flags = "" if combine else "thread_local bool reverse_choice = false, crease = false;\n"
    patch(cpp, header, header + "\n" + flags + '#include "tilt.hpp"')
    patch(cpp, "!projected9::read()", "!projected9::read() || !tilted::read()")
    op = "projected9::add(box, a, b, c);"
    patch(cpp, op, op + "\n        tilted::add(box, a, b, c);")
    if combine:
        op = "projected9::add(box,x,y,z);"
        patch(cpp, op, op + "\n      tilted::add(box,x,y,z);")
