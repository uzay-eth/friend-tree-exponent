#!/usr/bin/env bash
# All products are temporary. C++17 with signed __int128 and Python 3.10+.
set -euo pipefail
here="$(cd -- "$(dirname -- "$0")" && pwd)"
mkdir -p "$here/../build"
work="$(mktemp -d "$here/../build/multi.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
for prog in candidate verify; do
    "${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -Werror "$here/$prog.cpp" -o "$work/$prog"
done
"$work/candidate" > "$work/tables.bin"
"$work/verify" < "$work/tables.bin"
python3 -IBu "$here/check.py" "$work/tables.bin" "$work/verify"
python3 -IBu "$here/threshold/small.py"
"${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -Werror "$here/threshold/lower.cpp" -o "$work/lower"
"$work/lower"
python3 -IBu "$here/threshold/probe.py" "$work/lower"
