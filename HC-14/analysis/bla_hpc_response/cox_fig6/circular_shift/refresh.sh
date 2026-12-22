#!/bin/bash
# Run the signal-dependent stages after both plan jobs. Start at the repository root.
set -euo pipefail
source analysis/hc14_paths.env
: "${HC14_COX_OUTPUT:?Choose a fresh Cox output containing the verified event clocks}"
: "${HC14_GROUP_OUTPUT:?Choose the corresponding slow-phase output}"
export HC14_COX_SHIFT_OUTPUT="$HC14_COX_OUTPUT/circular_shift"
c=analysis/bla_hpc_response/cox_fig6
d=analysis/bla_hpc_response/hpc_slow_phase
export MPLCONFIGDIR="$HC14_GROUP_OUTPUT/_work/mpl"
"${MATLAB_BIN:-matlab}" -batch "addpath('$c','$c/bla_groups','$c/circular_shift','$d'); refresh_events"
python3 -B "$c/audit_cox.py" "$HC14_COX_OUTPUT" > "$HC14_COX_OUTPUT/independent.log"
python3 -B "$d/verify_slow.py" "$HC14_GROUP_OUTPUT" "$HC14_COX_OUTPUT" > "$HC14_GROUP_OUTPUT/verification.log"
python3 -B "$c/write_reports.py" "$HC14_COX_OUTPUT"
python3 -B "$c/circular_shift/write_shift_reports.py" "$HC14_COX_SHIFT_OUTPUT"
python3 -B "$c/plot_cox_all.py" "$HC14_COX_OUTPUT"
python3 -B "$d/plot_slow.py" "$HC14_GROUP_OUTPUT"
cp "$c/README.md" "$HC14_COX_OUTPUT/METHODS.md"
cp "$c/circular_shift/README.md" "$HC14_COX_SHIFT_OUTPUT/METHODS.md"
