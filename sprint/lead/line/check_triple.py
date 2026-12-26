"""Compile and replay the integer three-point proof."""
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

source = Path(__file__).with_name("triple.cpp")
with TemporaryDirectory() as temp:
    exe = Path(temp)/"triple"
    run(["c++", "-std=c++17", "-O3", "-ftrapv", source, "-o", exe], check=True)
    data = check_output([exe])
    if data != source.with_suffix(".log").read_bytes():
        raise ValueError("Unexpected replay output")
    print(data.decode(), end="")
