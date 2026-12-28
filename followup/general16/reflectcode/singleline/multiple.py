"""Bounds for up to four exceptional lines sharing an axis of stretch.
This is the extra calculation with half.json after check.py has passed.
"""

from check import Line, X, Y, Q, PI, N, constant
from pathlib import Path
import sys


class Several(Line):
    def cases(self):
        # q in [0,1] or s*(1-q/2) >= 3/4
        return [
            (1, 2, Y, constant(1), 190 * self.scale),
            (1, Q(3, 2), (2 * X - Q(3, 2)) * Y, X, 82 * self.scale),
            (Q(3, 2), 2, Y, constant(1), 82 * self.scale),
        ]

    def check_more(self, fine):
        assert self.level == Q(1, 2)
        assert self.b >= 0
        C = self.c + Q((190 + 3 * 82) * self.scale - self.e, N)
        assert C > 0 and self.q > 0
        B = (PI / 2) ** 8 * self.q / C
        r = Q("12.652")
        print("New covolume bound", float(B) * 0.5**0.5)
        assert B**2 / 2 > r**2 and r > Q(1619, 128)
        print("Volume per site exceeds", float(r * 2048 / 1619))
        self.diagonal(fine)
        print("Extra checks passed.")


if __name__ == "__main__":
    Several(Path(__file__).with_name("half.json")).check_more("--fine" in sys.argv)
