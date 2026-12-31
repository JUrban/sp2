"""A moment-preserving escape from this specific inequality.

Use polynomial interpolation, with each basis weight defined by a
formula. All target moments through degree 79 are therefore exact.
"""

import json
from common import R, Q, ball, ctx, source, model, wave, q, delta
from angular import evaluate
from score import scalar


def witness():
    ctx.prec = 780
    par = json.loads((source / "steps.json").read_text())
    B = par["basis"]
    changes = {int(i): Q(x) for i, x in par["changes"].items()}
    assert len(B) == len(set(B)) == 80 and not set(B).intersection(changes)
    data = model()
    assert len(set(s for s, m in data)) == len(data)
    assert all(0 <= i < len(data) for i in [*B, *changes])
    c = R.pi() ** 2 / 2
    s = [ball(x) for x, _ in data]
    dw = [R(0) for _ in data]
    for i, step in changes.items():
        dw[i] = ball(step)
    # Lagrange basis evaluated at each external point.
    for j in B:
        for i in changes:
            prod = dw[i] * (-c * (s[i] - s[j])).exp()
            for k in B:
                if k != j:
                    prod *= (s[i] - s[k]) / (s[j] - s[k])
            dw[j] -= prod
    tv = sum(map(abs, dw))
    assert tv < R(1) / 8
    print("l1 change", float(tv), "total", float(sum(dw)))
    new = [(x, ball(m) + v) for (x, m), v in zip(data, dw)]
    assert all(ball(m) / 4 < y < 9 * ball(m) for (x, m), (_, y) in zip(data, new))
    print(
        "largest changes",
        sorted([(float(v), float(x)) for (x, m), v in zip(data, dw)], key=lambda p: -abs(p[0]))[:5],
    )
    return new


def test(data, u, costs):
    # The affine test uses exactly the SAME coefficients as on the original data.
    M, right = scalar(data)
    t = 5427
    left = R(-t * t)
    power = R(0)
    for s, m in data:
        w = wave(s)
        if w.is_zero():
            continue
        x = (ball(s / q).sqrt() - 1) / ball(delta)
        left += m * sum(
            2 * t * a * w * x**i - b * w**2 * x ** (2 * i) for i, (a, b) in enumerate(zip(u, costs))
        )
        power += m * w**2
    assert abs(power - M) < R("1e-20")
    print("affine value", float(left - right))
    return left - right


if __name__ == "__main__":
    assert __debug__
    _, _, _, base, costs = evaluate(False)
    assert test([(x, ball(m)) for x, m in model()], base, costs) > 673000
    assert test(witness(), base, costs) < -9000
