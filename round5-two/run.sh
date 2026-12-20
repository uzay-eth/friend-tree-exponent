#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/../build/two}"
mkdir -p "$out"
out="$(cd -- "$out" && pwd)"
cd "$here"
for name in branch energy; do
  "${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra -Werror \
    -fsanitize=undefined -fno-sanitize-recover=undefined "$name.cpp" -o "$out/$name"
  "$out/$name"
done
python3 -IBu audit.py
