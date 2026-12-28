#!/bin/bash
set -eu
here=$(cd "$(dirname "$0")" && pwd)
bash "$here"/../diamond/export.sh "$1" "$2"
grep -q '"shares":"obtuse"' "$2"
sed -i 's/"shares":"obtuse"/"shares":"rank"/' "$2"
