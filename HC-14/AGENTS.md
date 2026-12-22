# HC-14 reproduction guide for Figures 3 and 4

## Scope and working directory

Work from `papers/HC-14/` (the directory containing this file). The source snapshot comes from HC-14 commit `3faa8a89be83c52efdfa62b95424b0e09a4609a8`. All original MATLAB, Python, shell and C++ code is preserved. The machine environment file became a template. CSV manifests, recordings, outputs and intermediate files are external. A fresh clone alone cannot reproduce the figures.

The scientific question is whether hippocampal firing near isolated basolateral amygdala (BLA) ripples differs from a sleep-stage-specific circular-shift control, and whether the modulation differs between pre-training and post-training sleep.

- Use `analysis/bla_hpc_response/` for the final analyses. Its `sleep_figures/manuscript.py` is the final renderer. The old folders `analysis/fig3`, `analysis/fig4c`, and earlier nine- or eighteen-session analyses do not implement these manuscript figures.
- `analysis/fig2c_batch/` contains upstream sleep processing. `analysis/ripple_detection/` contains upstream detectors and exploratory controls. Read their own READMEs if regenerating upstream inputs. Historical JSON configurations target earlier analyses. Do not substitute their shuffle settings for the final protocol.
- Keep raw data read-only. Work in a clean copy for a new parameter set. Some routines skip existing checkpoints purely by filename; never mix caches from different runs. Preserve the session order and random streams. Report missing inputs, failing checks and deviations before interpreting results.

## Choose a route

**Redraw only.** If the original results are available, restore these paths relative to `result/bla_hpc_response/` and go directly to the Python step.

- `sleep_figures/cache/<session>.mat` for all 29 sessions
- `sleep_figures/fig2/units.csv`
- `sleep_figures/hpc_swr/statistics.csv` and `sessions.csv` in that same folder
- `peth_sleep_stages/sessions.csv` and `peth_sleep_stages/05_summary/counts.csv`

Preserve the historical folder name `fig2` for the unit table. With these 29 caches and the stage tables, MATLAB `sleep_stats` can regenerate the unit and SWR tables. Create the output directories listed below first.

**Recompute from detected events.** Restore the following external inputs before running MATLAB. The exact manuscript baseline uses existing detections. Re-running a detector with different channels, states or masks can change all downstream numbers.

1. Copy `analysis/hc14_paths.env.example` to `analysis/hc14_paths.env`, edit the three paths, then run `source analysis/hc14_paths.env` in the shell launching MATLAB. For a GUI session use MATLAB setenv and confirm getenv. The original environment used MATLAB R2025a with Statistics and Machine Learning Toolbox and Java XML support. Check Buzcode and FMAToolbox paths separately for upstream workflows. Avoid a global genpath over historical comparison and compatibility code.
2. Under HC14_DATA_ROOT, provide `<rat>/<session>/<session>` with suffixes `.xml`, `.cat.evt`, `.res.<shank>`, `.clu.<shank>`. Under HC14_ARCHIVE provide `AllRats-FinalType.mat` (finalType) and `sessionindexing.mat` (ratsessionindex, xmlpath). Unit identity is session + shank + cluster. Type 1 is pyramidal and type 2 is interneuron.
3. Restore `result/bla_hpc_response/session18_20261214_01/sessions18.csv` followed by `analysis/ripple_detection/session_manifest_20261218.csv`. Keep the original 18 + 11 row order. The readers split lines by comma and use columns 1, 2, 3 and 5 for session, rat, semicolon-separated HPC shanks and states_file. Restore each referenced states file with start_s, end_s and buz_state. Do not guess shank assignments. Other historical workflows may require additional CSV files intentionally excluded from Git.
4. Restore `result/ripple_detection/combined_32_20261218_01/buzcode/epoch_nrem_summary.csv`. Filtering bla_missing == 0 must match the 29 sessions. Resolve each source_batch to `result/ripple_detection/<source_batch>/<session>/`. For each of HPC and BLA provide *_parameters.json, *_epoch_events.csv and *_artifact_intervals.csv. The two regions must have identical intervals and sampling rates. The config also checks that HC14_EVENTS_ROOT exists, defaulting to `result/ripple_detection/nrem_selection_detection_nine_20261203_01`. Changing this variable alone does not relocate the hard-coded source_batch paths.

## MATLAB execution order

Run the following block from HC-14 in one MATLAB session after setting the environment. The directories are required because some original functions write without mkdir.

```matlab
a = 'analysis/bla_hpc_response';
r = 'result/bla_hpc_response';
addpath(a,fullfile(a,'shared'),'analysis/ripple_detection')
for key = ["peth_prepost_29sessions","peth_prepost_gain","unit_danger","peth_sleep_stages","sleep_figures"]
    addpath(fullfile(a,key))
end
for key = ["peth_prepost_29sessions","peth_prepost_gain","unit_danger/01_units", ...
           "peth_sleep_stages/01_total_sleep","peth_sleep_stages/02_nrem", ...
           "peth_sleep_stages/03_rem/cache","peth_sleep_stages/04_stage_interaction", ...
           "peth_sleep_stages/05_summary","sleep_figures/cache","sleep_figures/fig1", ...
           "sleep_figures/fig2","sleep_figures/hpc_swr"]
    folder = fullfile(r,key);
    if ~isfolder(folder), mkdir(folder); end
end
run29
stats29
run_gain
unit_sleep
extract_rem
stage_stats
extract_units
sleep_stats
```

| Function | Output and dependency |
|---|---|
| peth_prepost_29sessions/run29 | NREM events, shift state, per-session MAT, task.csv and draws.mat |
| stats29 | NREM group statistics and sessions.csv for cross-checks |
| peth_prepost_gain/run_gain | Per-session NREM unit arrays needed by stage_stats even when Gain is omitted from the figure |
| unit_danger/unit_sleep | NREM per-unit counts in unit_danger/01_units. Run-zone analysis is unnecessary |
| peth_sleep_stages/extract_rem | REM events, time shifts and firing arrays under 03_rem/cache |
| stage_stats | Combine stages by event count. Write summary.csv, sessions.csv and 05_summary/counts.csv |
| sleep_figures/extract_units | Reuse NREM unit counts, replay REM shifts and compute HPC SWR responses. Expect 29 cache files |
| sleep_stats | Classify units, compute paired SWR tests, conditional overlap and QC sensitivity |

## Python rendering and panel map

Use an isolated Python environment. The original rendering check used NumPy 2.5.3, pandas 3.0.6, SciPy 1.18.1 and Matplotlib 3.11.2. Arial or a substitute font is needed for labels. From HC-14 run

```sh
python3 -m pip install numpy pandas scipy matplotlib
python3 -B analysis/bla_hpc_response/sleep_figures/manuscript.py
```

This script imports plot.py and panels.py, checks group contrasts and unit q-values, then renders the final numbering. Standalone plot.py and panels.py produce the old numbering. Look in `result/bla_hpc_response/sleep_figures/manuscript/` for Fig1/Fig1D, Fig3/Fig3, Fig4/Fig4, individual panels, row_order.csv and Figures.zip. Use a clean output folder because the ZIP writer expects 33 graphics (11 × PNG, SVG and PDF).

| Final panel | Content and key implementation |
|---|---|
| 1D | Isolation and Shuffle A schematic, formerly 1A |
| 3A, 3B | Interneuron and pyramidal Pre/Post PETHs, session means ± SEM |
| 3C, 3D | Paired session effects in Hz/unit, real minus shifted, median bars. Check values against stage_stats before publishing |
| 4A | Example from QC-passing Post-down units nearest the median Post Z. Rat08-20130711, shank 2, cluster 6 in the original run |
| 4B | Both phases use identical rows sorted by Post class then descending Post Z. Expected 2 up, 89 nonsignificant, 15 down. The visual gradient depends on sorting |
| 4C | Matched Pre/Post 100 ms Z scores colored by Post classification. Class proportions are reported in text |
| 4D | SWR modulation in Post-down vs other interneurons. Included by plot.panel_e when a primary Holm P is below .05 |

Some labels, P values, class counts and layout assertions in plot.py and manuscript.py are specific to this cohort. Review them against current tables for any new dataset. Do not force a changed dataset to satisfy these reference checks.

## Methods and checks

- NREM state 3 and REM state 5 only. Retain matched isolated BLA troughs without a hippocampal peak within ±50 ms. Shuffle A shifts on clean eligible time within each epoch and stage, excluding centers near HPC peaks, with minimum circular separation 30 s. The HPC response analysis centers on HPC peaks and allows shifts on the full clean grid.
- Use 10,000 shifts for unsmoothed counts in the 100 ms window. For display use ±250 ms, 10 ms bins, Gaussian sigma 15 ms and 40 shifts. Figure 4A shows pointwise shuffle percentiles. Group inference gives equal weight to sessions. Use exact two-sided signed ranks and Holm adjustment within the specified pairs of tests. Unit empirical P values use two tails with plus-one correction and BH FDR within cell type and phase.
- Check 48,205 events across 29 sessions. Pre and Post each require at least 20 BLA events for the primary 27 sessions (3 rats), with 27,069 Pre and 20,894 Post events. Rat10-20140619 and Rat11-20150325 fail that threshold. Expect 106 interneurons and 745 pyramidal units. Rat10-20140627 has only 7 Pre HPC SWRs; its Pre SWR result is missing.
- Interneuron Post vs shift P = .0200 unadjusted. Post minus Pre P = .0552, Holm P = .1104. Pyramidal paired P = .7140. No significant training change follows from separate phase tests.
- Interneuron down/up counts are 11/5 Pre and 15/2 Post. Of 15 Post-down units, 14 are SWR-up, compared with 83/91 others. Down vs shift uses 7 sessions (Holm P = .03125; QC subset .0625), down vs others uses 6 sessions (P = 1). Conditional overlap P = .50. Avoid claims of selective enrichment, causality or independent animals per session.
- Before handing off, report input provenance, session counts, observed vs expected statistics, output paths and checks that actually ran. Keep caches, results and private paths out of Git.
