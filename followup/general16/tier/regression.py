import json, sys
from pathlib import Path
from fractions import Fraction as Q

g = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(g.parent / "solo16" / "universal"))
import ucore
from crosscheck import read

b = json.loads((g / "flat/claim.json").read_bytes())
for paid in [0, 1]:
    a = b.copy()
    if paid:
        eta = [(i + 1) * 10**17 for i in range(5)]
        a["short_counts"] = eta
        ans = (
            Q(256, 40320)
            * (
                sum(a["z"])
                + Q(a["G"][0][0][0], 131070)
                + Q(sum(x * p for x, p in zip(eta, [7031, 7161, 7670, 7220, 7244])), 65535)
            )
            / (sum(a["z"][::2]) - sum(a["z"][1::2]))
        )
        a["claim"] = str(Q(int(ans * 10**17) + 1, 10**17))
    ucore.Proof(a)
    read(a)
print("passed regression")
