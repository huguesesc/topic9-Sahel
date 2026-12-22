#!/usr/bin/env bash
# Run ONLY against a disposable tree from stage.py. Keeps logs and all original scripts.
set -eu
stage="$(cd "${1:?supply staged repository path}" && pwd)"
test -f "$stage/audit_input_recovery.tsv" || { echo "Not an audit staging tree"; exit 2; }
if grep -q $'\tmissing$' "$stage/audit_input_recovery.tsv"; then echo "Unrecovered inputs: inspect ledger; partial runs must be labelled explicitly."; exit 2; fi
cd "$stage"; mkdir -p logs
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR="$stage/logs/mpl"
run(){ local name="$1"; shift; if python -u "$@" >"logs/$name.log" 2>&1; then echo 0 >"logs/$name.exit"; else local rc=$?; echo "$rc" >"logs/$name.exit"; return "$rc"; fi; }
# No parallel writers to data/; old independent implementations use separate out/ dirs.
for i in 2 3 4; do run "rep$i" "analysis/codex_r$i/work/replicate_r$i.py"; done
for s in r2_analysis r3_analysis r3_delta_diag r4_analysis r2_figure r3_figure; do run "$s" "analysis/$s.py"; done
for i in 3 4; do run "compare_r$i" "analysis/codex_r$i/compare_r$i.py"; done
# Comparators print and return zero even for reported disagreements: inspect compare.py output.
