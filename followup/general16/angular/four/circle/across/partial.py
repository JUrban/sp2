"""Small exact checks of further numerical fits. Does not check their pair squares."""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent.resolve()))
import rowcheck
import cone

for r in (14, 16):
    path = f"sgw{r}.json"
    data = rowcheck.read(path)
    assert data[0] == 2500
    C, R, E = rowcheck.info(rowcheck.part(data), 2500)
    assert C <= R if r == 16 else 2 * C <= R + E and C / 2 <= R
    assert cone.verify(path)
    print("PASS row variance and projected cap checks at binary rank", r)
