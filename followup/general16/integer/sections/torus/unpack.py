"""Convert the stored integer data to whitespace-separated numbers for a second implementation."""

from pathlib import Path
import zlib, base64, json, struct

for i in range(15):
    obj = json.loads((Path(__file__).parent / "matrices" / ("%02d.json" % i)).read_bytes())
    print(*[x for f in obj["functionals"] for x in f] if i < 4 else obj["functionals"])
    print(len(obj["labels"]), len(obj["rows"][0]))
    print(*obj["labels"])
    for row in obj["rows"]:
        print(*row)
    buf = zlib.decompress(base64.b64decode(obj["orbits"]))
    print(*struct.unpack("<" + "H" * (len(buf) // 2), buf))
