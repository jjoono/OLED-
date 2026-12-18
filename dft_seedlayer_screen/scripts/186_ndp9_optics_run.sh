#!/bin/bash
# NDP-9: GFN2(30 K) neutral/anion geometries + PBE0 EA/lambda (180),
# anion TDA-PBE0 12 roots on the lowest SCF solution (182), neutral TDA (166).
# Same protocol as HATCN and the heptazine dimers in CANDIDATE_COMPARISON.md.
set -e
cd "$(dirname "$0")/.."
export QC_THREADS=${QC_THREADS:-12} QC_MEM_MB=${QC_MEM_MB:-4500} OMP_NUM_THREADS=${QC_THREADS:-12}
python3 scripts/180_lambda_lowT.py NDP-9
python3 scripts/182_anion_td_lowest.py NDP-9
TD_NEUTRAL_ONLY=1 python3 scripts/166_design_tddft.py NDP-9
