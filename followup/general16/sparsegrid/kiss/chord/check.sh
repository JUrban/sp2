#!/bin/bash
set -eo pipefail
export PYTHONPATH=$PWD/..
export OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python -B geometry.py
g++ -std=c++20 -O3 -march=native -Wall -Wextra -Werror nineteen.cc -o "$tmp/nineteen"
"$tmp/nineteen"
