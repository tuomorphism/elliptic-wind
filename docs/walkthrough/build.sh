#!/bin/sh
# Build every part of the math walkthrough into pdf/. Needs pdflatex + latexmk.
set -e
cd "$(dirname "$0")"
for f in part*.tex; do
  latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build "$f" >/dev/null || {
    echo "FAILED: $f (see build/${f%.tex}.log)"; exit 1; }
  cp "build/${f%.tex}.pdf" pdf/
  echo "built pdf/${f%.tex}.pdf"
done
