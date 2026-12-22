# Coripple-style circular-shift control for Cox Fig. 6 i–iv

This sensitivity analysis compares the original Cox uniformly drawn NREM surrogate anchors with matched-count circular shifts of the original trigger trains. Both analyses use the same dual-region detections and real envelope-peak anchors, the same LFP trials and acquisition contacts, and the same ERP, Welch, Morlet power, ITPC and cluster code. The methods run in order into separate directories.

## Circular-shift null

Each detection sleep epoch has its own NREM clock. Start from the jointly clean continuous trials of the original Cox analysis. Keep 1 kHz anchors whose complete ±750 ms window fits both on the 1 kHz grid and after mapping to the nearest 250 Hz grid. Compress these eligible intervals in temporal order within their own epoch. Translate the entire source trigger train with one uniform integer offset per epoch and draw, using circular distance of at least 30 seconds, following the HC-14 coripple workflow. Epochs and source directions draw offsets independently. Use 10,000 draws, and retain exactly the original number of events in every epoch and draw. Store each resulting anchor on the original clock for LFP extraction. The LFP window never spans a compressed seam.

Eroding eligible support before shifting is the adaptation for event-locked LFP. The older co-ripple overlap analysis compressed the full clean NREM and discarded shifted event intervals crossing a seam. Pre-erosion avoids changing ITPC trial counts and affects distances between consecutive eligible intervals. The circular null preserves gaps on the eligible compressed axis and each epoch's event count. It can assign a shifted event near an original trigger. Cox's independently drawn null excludes these windows. Neither null fully preserves slow changes within an epoch.

## Run and verification

For a joint cohort follow the parent README. Set both output variables so the circular reference resolves to the main batch. The commands below describe a fresh individual run with HC14_COX_OUTPUT unset.

Run from the HC-14 project root. Set `HC14_COX_SHIFT_OUTPUT` to a fresh path for an independent rerun. Keep a single configuration and session selection when resuming a checkpoint.

```sh
source analysis/hc14_paths.env
export HC14_COX_SHIFT_OUTPUT="$PWD/result/bla_hpc_response/cox_shift_$(date +%Y%m%d_%H%M%S)"
matlab -batch "addpath('analysis/bla_hpc_response/cox_fig6/circular_shift','-begin'); run_cox_circular_shift"
matlab -logfile "$HC14_COX_SHIFT_OUTPUT/verification.log" -batch "addpath('analysis/bla_hpc_response/cox_fig6/circular_shift','-begin'); verify_cox_circular_shift; compare_cox_circular_shift"
python3 analysis/bla_hpc_response/cox_fig6/circular_shift/write_shift_reports.py "$HC14_COX_SHIFT_OUTPUT"
```

The event verifier reads the original anchors, rebuilds the eligible epoch clock, and checks the saved circular offsets and clean-window constraints for every shifted sample. The comparison checks the observed ERP, Welch spectrum, power, or ITPC data against the original checkpoint before testing changes in criterion. Each map also reports the spatial overlap of original and shifted reference clusters on the time-frequency grid with matching sign. Counts are summaries of separate session-level results within each rat. The Z=5 cluster criterion does not provide a cluster permutation P value. The dPAC analysis uses a separate phase-shift control and is outside this follow-up.

Each method saves both direction plots and statistics, `comparison_by_session.csv`, and `comparison_by_rat.csv`. The root has the cross-method comparison, event offset manifests, provenance and verification. `_work` is a temporary cache for prepared LFP and Morlet coefficients. It may be removed after all comparisons verify.

## Optional acceleration

All random draws, summaries and test statistics are calculated in MATLAB. The optional `cox_average_windows_mex` evaluates only the same weighted trial means as the built-in sparse path, using contiguous windows and double accumulators. It is used for the circular-shift plan when present on the MATLAB path. The individual random-anchor runner uses the sparse path. The joint runner also enables the kernel for random anchors when present. Verification compares both implementations on real and complex samples. Without the compiled module the analyses use MATLAB's sparse path.

Build with MATLAB's interleaved-complex MEX interface and a C++17 compiler. On Apple Silicon with standalone Command Line Tools, the equivalent direct build is below. Point `HC14_MATLAB_ROOT` at the MATLAB app directory.

```sh
native_dir=analysis/bla_hpc_response/cox_fig6/circular_shift
sdk_path="$(xcrun --sdk macosx --show-sdk-path)"
clang++ -std=c++17 -O3 -DNDEBUG -DMATLAB_MEX_FILE -DTARGET_API_VERSION=800 \
  -isysroot "$sdk_path" -I"$HC14_MATLAB_ROOT/extern/include" -bundle \
  -Wl,-rpath,"$HC14_MATLAB_ROOT/bin/maca64" -L"$HC14_MATLAB_ROOT/bin/maca64" \
  "$native_dir/cox_average_windows_mex.cpp" \
  -x c++ "$HC14_MATLAB_ROOT/extern/version/c_mexapi_version.c" \
  -lmx -lmex -o "$native_dir/cox_average_windows_mex.mexmaca64"
```
