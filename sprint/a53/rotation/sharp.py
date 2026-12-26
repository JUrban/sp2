"""Run a60's directed angular comparisons for a 1/10000 loss in squares."""
from pathlib import Path
assert __debug__
path = Path(__file__).resolve().parents[2] / "a60" / "robust.py"
source = path.read_text()
needle = "z=Q(1,10**10)"
assert source.count(needle) == 1
scope = {"__name__": "angular_replay"}
exec(compile(source.replace(needle, "z=Q(1,10**4)"), str(path), "exec"), scope)
assert scope["z"] * 10**4 == 1
for check in ("angular", "corners", "blocks"):
    scope[check]()
print("all angular tests passed at a squared error of 0.0001")
