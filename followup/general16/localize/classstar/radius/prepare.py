from pathlib import Path
import sys

a = int(sys.argv[1])
for name in ["modes.py", "getact.py"]:
    Path(name).write_text(
        Path("..", name)
        .read_text()
        .replace("range(4)", f"range({a})")
        .replace("arange(4,", f"arange({a},")
    )
Path("table.cc").write_text(
    Path("../table.cc")
    .read_text()
    .replace("load<int>(6)", f"load<int>({a + 2})")
    .replace("L = sizes[5]", f"L = sizes[{a + 1}]")
    .replace("N * 4", f"N * {a}")
)
