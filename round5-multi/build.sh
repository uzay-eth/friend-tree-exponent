#!/usr/bin/env bash
# Rebuild without placing auxiliary files next to the source.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/../build/multiple}"
mkdir -p "$out"
out="$(cd -- "$out" && pwd)"
work="$(mktemp -d "$out/.multiple.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
cp "$here/multiple.tex" "$work/"
mkdir -p "$work/threshold"
cp "$here"/threshold/*.tex "$work/threshold/"
cd "$work"
export SOURCE_DATE_EPOCH=1797724800 FORCE_SOURCE_DATE=1 TZ=UTC
for pass in 1 2 3; do
  pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode multiple.tex > "pass$pass.log" || {
    tail -50 "pass$pass.log" >&2
    exit 1
  }
done
if grep -E 'undefined|Rerun to get|Overfull|Missing character|multiply defined|^!' multiple.log; then
  echo "Unresolved LaTeX diagnostics" >&2
  exit 1
fi
cp multiple.pdf "$out/multiple.pdf"
echo "built $out/multiple.pdf"
