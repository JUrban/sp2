#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
flags=(-std=c++20 -Wall -Wextra -Werror -O3 -march=native)
if [[ "${SANITIZE:-0}" = 1 ]]; then
    flags+=(-O2 -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all)
fi
g++ "${flags[@]}" check.cpp -o "$tmp/check"
xz -dc prices.xz > "$tmp/prices"
"$tmp/check" < "$tmp/prices" | tee "$tmp/out"
diff -u check.log "$tmp/out"
