"""Compare occupied-volume bounds. Run with Python 3.11+ and python-flint."""
from argparse import ArgumentParser
import csv
from decimal import Decimal
from fractions import Fraction as F
import hashlib
from io import StringIO
from math import floor
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

from flint import arb, ctx

if not __debug__:
    raise RuntimeError("Enable assertions")
HERE = Path(__file__).resolve().parent
SPRINT = HERE.parent / "sprint-final/results.csv"
OUT = HERE / "public-comparison.csv"
REV = "f9bbca3fdd4734ee73628494690a8cec1e111622"
GH = "https://github.com/alexlegeartis/SpherePackings/blob/" + REV + "/"
BASE = "https://raw.githubusercontent.com/alexlegeartis/SpherePackings/" + REV + "/"
CONTACT = "research/contact_layers_20261225/bounds.csv"
WEIGHT = "research/weighted_stars_20261225/bounds.csv"
SHELLS = "research/two_shells_20261225/BOUNDS.md"
SINGLE = "NUMERICAL_BENCHMARKS49_96.md"
DIGESTS = {
    CONTACT: "c66e8aebb1b30d4ce3cb9a27b4930fef7d2e6aeb8b324ee70f806c2107104761",
    WEIGHT: "67665b8aa15a08f62ab0ab115ddadcf2cdd5dda580a7ed47ef1d716c674af76d",
    SHELLS: "ba269df00614b186bc16cf091f4fdfc7382412cab6faa39fc6495c4b4cf53801",
    SINGLE: "fe31f7a8ed0bf1ee26ccdb0e60f9ef190f150bcbb0053141a603661161db0677",
}
SMALL = set(range(5, 49)) - {8, 24}
DIMS = SMALL | set(range(49, 97))
COHN = "https://cohn.mit.edu/sphere-packing/"
FOUR_POINT = ("https://raw.githubusercontent.com/AstroNinja389/cohn-elkies-plus/"
              "b784f62ca75b53d1d4da0397a1aae2e1d1256553/README.md")


def get(url, digest=None):
    try:
        with urlopen(url, timeout=35) as response:
            b = response.read()
    except OSError:
        # Some sites close connections to the default urllib client.
        b = subprocess.check_output(["curl", "-fsSL", "--max-time", "35", "--retry", "1", url])
    if digest:
        assert hashlib.sha256(b).hexdigest() == digest, url
    return b.decode()


def pinned():
    raw = {name: get(BASE + name, digest) for name, digest in DIGESTS.items()}
    tab = {int(row["dimension"]): (row["density_upper"], GH + CONTACT)
           for row in csv.DictReader(StringIO(raw[CONTACT]))}
    assert set(tab) == SMALL
    updates = list(csv.DictReader(StringIO(raw[WEIGHT])))
    assert len(updates) == 36
    for row in updates:
        n = int(row["dimension"])
        assert F(row["upper"]) < F(row["previous"]) == F(tab[n][0])
        tab[n] = (row["upper"], GH + WEIGHT)
    for n, val in re.findall(
            r"^\| \[(\d+)\]\([^)]+\) \| [^|]+ \| \*\*([^*]+)\*\*",
            raw[SHELLS], re.M):
        if int(n) > 48:
            assert int(n) not in tab
            tab[int(n)] = (val, GH + SHELLS)
    assert set(tab) == DIMS - {51}
    assert "1.37012082e-7" in raw[SHELLS] and "1.37012082e-7" in raw[SINGLE]
    tab[51] = ("1.37012082e-7", GH + SINGLE)
    assert r"D=2.15\cdot10^{-11}" in get(
        FOUR_POINT, "3593ebc8c39d63a48e4819c8e141d4808a6ea25f15be70a73de9049629c4fe00")
    return tab


def check_cohn(page, tab):
    # The first table is unrestricted. The second data table concerns lattices.
    section = page.split('id="data"', 1)[1].split('</table>', 1)[0]
    found = {}
    for row in re.findall('<tr>(.*?)</tr>', section, re.S):
        cells = re.findall('<td[^>]*>(.*?)</td>', row, re.S)
        if len(cells) == 7 and int(cells[0]) in SMALL:
            found[int(cells[0])] = F(cells[4])
    assert set(found) == SMALL
    for n, val in found.items():
        assert 0 <= val - F(tab[n][0]) < F(1, 10**16), (n, val, tab[n])
    print("Cohn unrestricted table matches all 42 through rounding")


def percent(pct):
    # Display eight places after the decimal, always rounded down.
    units = floor(pct * 10**8)
    return format(Decimal(units).scaleb(-8), ".8f")


def report(tab):
    assert set(tab) == DIMS
    assert hashlib.sha256(SPRINT.read_bytes()).hexdigest() == (
        "8770609bef082d173605ae9c6865efb98a8abb50cddda832b39fba74dfa0aba0")
    buffer = StringIO()
    out = csv.writer(buffer, lineterminator="\n")
    out.writerow(["dimension", "public_upper", "sprint_upper", "smaller_upper",
                  "smaller_source", "percent_reduction_vs_public_floor", "public_source",
                  "sprint_proof_relative_to_sprint"])
    pct = {}
    with SPRINT.open() as stream:
        for row in csv.DictReader(stream):
            n = int(row["dimension"])
            if n not in DIMS:
                continue
            old, url = tab[n]
            new = row["density_strict_upper"]
            assert 0 < F(old) < 1 and 0 < F(new) < 1
            pct[n] = 100 * (1 - F(new) / F(old))
            assert pct[n] != 0
            won = pct[n] > 0
            out.writerow([n, old, new, new if won else old, "sprint" if won else "public",
                          percent(pct[n]), url, row["proof"]])
    assert set(pct) == DIMS
    print("Strictly smaller sprint bounds", sum(pct[n] > 0 for n in SMALL), "of", len(SMALL),
          "through 48D and", sum(pct[n] > 0 for n in DIMS - SMALL), "of 48 in 49D to 96D")
    print("Smaller public bounds", sorted(n for n, p in pct.items() if p < 0))
    print("Largest relative decrease", max(pct, key=pct.get), percent(max(pct.values())), "%")
    return buffer.getvalue()


def rates():
    ctx.prec = 200
    ln2 = arb(2).log()
    base = ((2 * arb.pi()).log() - 1) / 2
    z = arb("2.15e-11")
    rate = arb(".604402888")
    gain = rate * ln2 - base
    assert gain > z
    print("Cohn-Elkies benchmark in bits", (base / ln2).str(20))
    print("Four-point rate in bits", ((base + z) / ln2).str(20))
    print("Sprint improvement on benchmark in nats", gain.str(20))
    print("Ratio of the two improvements", (gain / z).str(20))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Check all cited pinned source files online")
    parser.add_argument("--cohn", action="store_true", help="Check the changeable MIT table online as well")
    parser.add_argument("--write", action="store_true", help="Generate the CSV from the pinned sources")
    args = parser.parse_args()
    if args.fetch or args.write:
        data = pinned()
    else:
        with OUT.open() as f:
            data = {int(r["dimension"]): (r["public_upper"], r["public_source"])
                    for r in csv.DictReader(f)}
    if args.cohn:
        check_cohn(get(COHN), data)
    result = report(data)
    if args.write:
        OUT.write_bytes(result.encode())
    assert result.encode() == OUT.read_bytes()
    rates()
