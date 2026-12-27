"""Run the proof checks from this package, without invoking the optimizer."""
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent
primary = ("kissing/check", "five/angles", "five/radial", "five/generate", "even_check")
second = ("kissing/cross", "five/angles_cross", "five/radial_cross", "even_cross")


def main():
    suites = {"primary": primary, "second": second, "both": primary + second}
    key = sys.argv[1] if len(sys.argv) > 1 else "both"
    if key not in suites:
        raise SystemExit("usage: python replay.py [primary|second|both]")
    for name in suites[key]:
        path = here.parent / (name + ".py")
        print("\nRunning", name, flush=True)
        subprocess.run([sys.executable, "-B", path], check=True)
    print("\nAll requested checks passed.")


if __name__ == "__main__":
    main()
