"""Search for the additional comparison through 3.30."""

import sys, json
from pathlib import Path
import importlib.util

spec = importlib.util.spec_from_file_location(
    "earlier", Path(__file__).resolve().parents[1] / "defects/find_joint.py"
)
previous = importlib.util.module_from_spec(spec)
spec.loader.exec_module(previous)

if __name__ == "__main__":
    z, v = previous.build(u=13, rho=6.8, dlt=6, h=3.30, M=32)
    Path("cert330.json").write_text(json.dumps(z) + "\n")
