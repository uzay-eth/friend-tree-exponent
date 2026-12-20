#!/usr/bin/env bash
# Rebuild without placing auxiliary files next to the source.
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
out="${1:-$here/../build/leaf}"
mkdir -p "$out"
out="$(cd -- "$out" && pwd)"
work="$(mktemp -d "$out/.leaf.XXXXXXXX")"
trap 'rm -rf -- "$work"' EXIT
cp "$here/leaf.tex" "$work/"
cd "$work"
export SOURCE_DATE_EPOCH=1797724800 FORCE_SOURCE_DATE=1 TZ=UTC
for pass in 1 2 3; do
  pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode leaf.tex > "pass$pass.log" || {
    tail -50 "pass$pass.log" >&2
    exit 1
  }
done
if grep -E 'undefined|Rerun to get|Overfull|Missing character|multiply defined|^!' leaf.log; then
  echo "Unresolved LaTeX diagnostics" >&2
  exit 1
fi
cp leaf.pdf "$out/leaf.pdf"
echo "built $out/leaf.pdf"
