#!/bin/bash
# Keep the layout of weighted proposals but request the enlarged price rule.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
python -B "$here/../../solo16/universal/search/export.py" "$1" "$2"
grep -q '"shares":"weighted"' "$2"
sed -i 's/"shares":"weighted"/"shares":"obtuse"/' "$2"
