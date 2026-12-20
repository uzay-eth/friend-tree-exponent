#!/usr/bin/env bash
# Each band uses about 85 MB. Set JOBS to choose the concurrency (default 4).
set -euo pipefail
here="$(cd -- "$(dirname -- "$0")" && pwd)"
jobs="${JOBS:-4}"
if [[ ! "$jobs" =~ ^[1-9][0-9]*$ ]]; then
    echo 'JOBS must be a positive integer' >&2
    exit 2
fi
mkdir -p "$here/../build"
work="$(mktemp -d "$here/../build/walk-mix.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -Werror "$here/early.cpp" -o "$work/early"
printf '%s\n' {0..19} | xargs -P "$jobs" -n 1 bash -ec '"$1/early" "$2" > "$1/b$2"' _ "$work"
python3 -IBu "$here/verify.py" "$work"
python3 -IBu "$here/check.py" "$work"
