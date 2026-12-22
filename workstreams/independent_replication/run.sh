#!/bin/sh
# Run from any directory, in the environment in requirements.txt.
set -eu
HERE=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
OUT=${1:-"$HERE/results"}
export PYTHONDONTWRITEBYTECODE=1
python -m unittest discover -s "$HERE" -v
python "$HERE/replicate.py" --output "$OUT"
python "$HERE/supplement.py" --output "$OUT"
python "$HERE/input_map.py" --output "$OUT"
