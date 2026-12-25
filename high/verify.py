"""Replay unrestricted upper bounds with exact rationals and Arb intervals."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import arb, ctx, fmpq as Q
import power51

HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parent / "external" / "alexlegeartis_SpherePackings" / "research"
sys.path.insert(0, str(RESEARCH))
from two_shells_20261225 import verify as upstream

base = upstream.base
RELEASE = RESEARCH / "two_shells_20261225"


def read(path):
    return json.loads(path.read_text())


def kernel(n, candidate):
    if "kernel" in candidate:
        source = candidate["kernel"]
    else:
        source = read(RELEASE / "certificates" / f"d{n}.json")
    assert source["dimension"] == n
    return source


def previous_bounds():
    rows = read(RELEASE / "results.json")
    return {
        51: "1.37012082e-7",
        **{row["dimension"]: row["density_upper"] for row in rows if row["dimension"] >= 49},
    }


def evaluate(n, candidate):
    if not __debug__:
        raise RuntimeError("Run the checker with assertions enabled")
    assert 49 <= n <= 96 and candidate["dimension"] == n
    if candidate.get("kernel_kind") == "power51":
        return power51.evaluate(candidate, base)
    source = kernel(n, candidate)
    c, knots, values = (list(map(Q, source[key])) for key in ("gegenbauer", "knots", "phi"))

    ctx.prec = 176
    angular = base.angular(n, c)
    triangles = base.triangles(angular, knots, values)
    mixed = 0
    split = source.get("split", len(knots))
    if split < len(knots):
        outer_ratio = Q(source["k"])
        cross_ratios = list(map(Q, source["w"]))
        cross = upstream.cross(n, c, cross_ratios, outer_ratio)
        mixed = upstream.mixed(angular, cross, knots, values, split, outer_ratio)
        linear_outer, quadratic_outer = cross_ratios[0], outer_ratio**2

    ctx.prec = 640
    scale = Q(candidate["s0"])
    charge = Q(candidate["C"])
    amplitude = Q(candidate.get("amplitude", 1))
    laguerre = list(map(Q, candidate["laguerre"]))
    assert scale > 0 and charge > 0 and amplitude > 0 and len(laguerre) >= 2
    physical, fourier = base.polynomials(n, laguerre)
    assert physical(0) > 0 and fourier(0) > 0
    base.ray(fourier, 0)
    base.ray(-physical, (1 + knots[-1]) * scale)

    normalization = arb(sum(c))
    pairs = 0
    for i, (left, right, intercept, slope) in enumerate(base.segments(knots, values)):
        linear, quadratic = (1, 1) if i < split else (linear_outer, quadratic_outer)

        def cap(v):
            h = amplitude * (-intercept - slope * (v - 1)).exp()
            return (
                h * (2 * linear - quadratic * h) / normalization,
                -2 * slope * h * (linear - quadratic * h) / normalization,
            )

        pairs += base.pair(physical, scale, charge, cap, 1 + left, 1 + right)

    power = arb(n) / 2
    objective = arb((physical(0) + charge) / fourier(0))
    density = objective * (arb(scale) / 8) ** power / (1 + power).gamma()
    center = objective * (arb(scale) / (8 * arb.pi())) ** power
    return density, center, triangles, mixed, pairs


def replay(row):
    n = row["dimension"]
    certificate = HERE / "certificates" / f"d{n}.json"
    raw = certificate.read_bytes()
    assert sha256(raw).hexdigest() == row["sha256"]
    candidate = json.loads(raw)
    if candidate.get("kernel_kind") == "power51":
        assert row["kernel_sha256"] == power51.FROZEN_HASH
        power51.geometry()
    elif "kernel" not in candidate:
        path = RELEASE / "certificates" / f"d{n}.json"
        assert sha256(path.read_bytes()).hexdigest() == row["kernel_sha256"]
    density, center, triangles, mixed, pairs = evaluate(n, candidate)
    upper = row["density_upper"]
    assert 0 < density < arb(base.rational(upper))
    assert 0 < center < arb(base.rational(row["center_upper"]))
    assert base.rational(upper) < base.rational(row["previous_upper"])
    return f"{n}D PASS  density < {upper}  triangles={triangles} mixed={mixed} pairs={pairs}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dimensions", nargs="*", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    rows = read(HERE / "results.json")
    dims = [row["dimension"] for row in rows]
    if args.jobs < 1 or set(args.dimensions) - set(dims):
        parser.error("Choose a positive job count and dimensions from results.json")
    assert dims == sorted(set(dims))
    previous = previous_bounds()
    assert all(row["previous_upper"] == previous[row["dimension"]] for row in rows)
    selection = [row for row in rows if not args.dimensions or row["dimension"] in args.dimensions]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(replay, row) for row in selection]
        for result in as_completed(futures):
            print(result.result(), flush=True)
    print(f"PASS  {len(selection)} unrestricted density bounds")


if __name__ == "__main__":
    main()
