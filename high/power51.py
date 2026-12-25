"""Use the certified 51D angular kernel with a new origin block and radial function."""

from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import arb, arb_poly, ctx, fmpq as Q, fmpq_mat as Matrix, fmpq_poly as Poly

SOURCE = (
    Path(__file__).resolve().parents[1]
    / "external"
    / "alexlegeartis_SpherePackings"
    / "verifications"
    / "general51_jointp6_20261117"
)
FROZEN = "geometry/dim51/frozen.json"
TRACE = "geometry/dim51/main_trace.bin"
FROZEN_HASH = "0fd59e67c3c9b213cfdb03bfd9002063405bb0640e2b785b67217fd95eb3ae5f"
TRACE_HASH = "5f9748521dfe40c9e5544330a5ac2c123bf06d6767e8618c6519aaad29b30a4d"


def frozen():
    raw = (SOURCE / FROZEN).read_bytes()
    assert sha256(raw).hexdigest() == FROZEN_HASH
    data = json.loads(raw)
    assert data["dimension"] == 51 and data["R"] == "19/13" and data["powers"] == [6, 10, 14]
    return data


def geometry():
    """Replay the original signs in a temporary directory to keep the inputs read-only."""
    frozen()
    assert sha256((SOURCE / TRACE).read_bytes()).hexdigest() == TRACE_HASH
    scripts = ["geometry/verify_caps.py", "replay_geometry.py"]
    needed = [FROZEN, TRACE, "jet.py", *scripts]
    with TemporaryDirectory() as working:
        root = Path(working)
        for name in needed:
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            copyfile(SOURCE / name, path)
        for script in scripts:
            subprocess.run(
                [sys.executable, script, "51"],
                cwd=root,
                check=True,
                stdout=subprocess.PIPE,
                text=True,
            )
        caps = json.loads((root / "geometry/dim51/caps_result.json").read_text())
        assert caps["frozen_sha"] == FROZEN_HASH and len(caps["corners"]) == 6
        trace = json.loads((root / "main_independent_result.json").read_text())
        assert trace["input_sha"] == FROZEN_HASH and trace["trace_sha"] == TRACE_HASH
        assert trace["nodes"] == 106453 and trace["leaves"] == 53227


def evaluate(candidate, base):
    source = frozen()
    assert candidate["dimension"] == 51
    c = list(map(Q, source["co"]))
    blocks = [Matrix([list(map(Q, row)) for row in block]) for block in source["B"]]
    q = Q(source["q"])
    assert len(c) == len(blocks) == 30 and sum(c) == q and c[0] == 1 and min(c) > 0
    weight = Q(candidate["kernel_weight"])
    origin = Matrix([[Q(value)] for value in candidate["origin"]])
    assert weight > 0 and origin.nrows() == 3
    charge = (origin.transpose() * blocks[0].inv() * origin)[0, 0] / weight
    assert charge > 0

    ctx.prec = 640
    scale = Q(candidate["s0"])
    assert scale > 0
    physical, fourier = base.polynomials(51, list(map(Q, candidate["laguerre"])))
    assert physical(0) > 0 and fourier(0) > 0
    cutoff = Q(source["R"])
    base.ray(fourier, 0)
    base.ray(-physical, cutoff * scale)

    radial = Poly([Q(19, 6), -Q(13, 6)])
    features = [radial ** p for p in source["powers"]]
    correction = sum((-2 * origin[i, 0] / q * features[i] for i in range(3)), Poly([]))
    for i in range(3):
        for j in range(3):
            diagonal = weight * sum(a * b[i, j] for a, b in zip(c, blocks)) / q**2
            correction -= diagonal * features[i] * features[j]
    polynomial = arb_poly(correction)
    derivative = polynomial.derivative()

    def cap(v):
        midpoint = v.mid()
        shift = arb_poly([midpoint, 1])
        delta = v - midpoint
        return polynomial(shift)(delta), derivative(shift)(delta)

    pairs = base.pair(physical, scale, Q(1), cap, Q(1), cutoff)
    power = arb(51) / 2
    objective = arb((physical(0) + charge) / fourier(0))
    density = objective * (arb(scale) / 8) ** power / (1 + power).gamma()
    center = objective * (arb(scale) / (8 * arb.pi())) ** power
    return density, center, 53227, 0, pairs
