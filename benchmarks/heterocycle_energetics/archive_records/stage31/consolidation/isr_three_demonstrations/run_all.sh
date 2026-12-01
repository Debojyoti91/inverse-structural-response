#!/bin/zsh
# Regenerates every Phase-2 result, table and figure from archived data (zero QM). Run from this directory.
set -e
PY=/opt/homebrew/Caskroom/miniforge/base/envs/rl_cdftrsp/bin/python
cd "$(dirname "$0")"
$PY -B evidence_checks.py                     # Phase-1 read-only checks (EVIDENCE_CHECKS.json)
$PY -B analysis/a1_case1.py                   # Case 1
$PY -B analysis/a2_case2.py                   # Case 2 (needs results/case1.json)
$PY -B analysis/a3_case3.py                   # Case 3
$PY -B analysis/a3_pole_rule_stage17.py       # frozen rule on Stage 17 (refuses if the predeclaration changed)
$PY -B analysis/update_ledger.py              # Phase-2 ledger columns (Phase-1 columns untouched)
cd analysis
$PY -B fig1_case1.py; $PY -B fig2_case2.py; $PY -B fig3_case3.py
cd ..
$PY -B analysis/make_manifest.py              # SHA-256 manifest + unchanged-input check
