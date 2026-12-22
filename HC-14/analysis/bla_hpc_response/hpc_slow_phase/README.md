# HPC phase at BLA ripple peaks and low-frequency HPC responses

This MATLAB workflow consumes the verified Cox 29-session manifest and circular shifts. It is a project-specific extension. BLA events and hippocampal LFP are measured on separate selected contacts. It tests temporal associations. No independent random anchors or local jitter are used.

## Reproduction

Start at the project root with a fresh output path. Set the MATLAB installation root for optional native acceleration as described in `../cox_fig6/circular_shift/README.md`. If compiling, place the resulting window-averaging MEX in the new output's `_work` directory. MATLAB sparse weights are the fallback. The functions use `slow_config.m` plus shared paths and settings from the Cox group configuration. The Cox manifest controls session selection.

```sh
source analysis/hc14_paths.env
export HC14_COX_OUTPUT="$PWD/result/bla_hpc_response/cox_fig6_all_20261221_01"
export HC14_GROUP_OUTPUT="$PWD/result/bla_hpc_response/hpc_slow_phase_$(date +%Y%m%d_%H%M%S)"
D=analysis/bla_hpc_response/hpc_slow_phase
COX=analysis/bla_hpc_response/cox_fig6
matlab -batch "addpath('$COX/bla_groups','$COX/circular_shift','$D'); prepare_groups; run_slow; slow_stats"
python3 -B "$D/verify_slow.py" "$HC14_GROUP_OUTPUT" "$HC14_COX_OUTPUT"
python3 -B "$D/plot_slow.py" "$HC14_GROUP_OUTPUT"
```

The MATLAB jobs prepare_groups and run_slow can run concurrently after the first creates the cache. Wait for both before slow_stats. The optional numeric argument to slow_stats runs a development check on that many leading sessions in a separate cache folder. The source prefix input records upstream LFP preparation settings. Stats records the actual downstream settings. Python with SciPy, NumPy, h5py and Matplotlib performs independent validation and plots. Run verification before discarding _work to include the independent continuous signal checks. The per-session MAT files contain D.degrees, event IDs and times, applied shifts, observed and surrogate vectors, histogram summaries, and ROI estimates. Column one of the final dimension of D.vec and D.tf is observed, followed by the 10,000 rotations.

## Support and circular shifts

- Repeat the original Cox preparation on the raw recordings, checking every continuous dual-region clean NREM segment, both regions' ripple peaks and accepted event times. Use BLA peak envelope times and the original 1 kHz analysis clock. All events meet the Cox ±750 ms window requirement. Isolated events have no detected same-segment HPC ripple envelope peak within 50 ms in either direction, including ties. Use native 1,250 Hz sample coordinates and all valid HPC peaks, including those lacking a full ERP window. The two groups overlap.
- Phase estimates also require 3 s on each side in the same segment. For each new plan concatenate eligible native ticks in time order within each sleep epoch. For isolation remove all ticks within ±62 native samples of any such HPC peak before constructing the clock. Rotate the complete event train within that eligible clock by one shared uniform offset per epoch per repetition. Minimum circular distance is 30 s of eligible time. This preserves event counts and cyclic spacing on that clock. Map back to the nearest 1 ms analysis sample. No filter or response window crosses a compressed seam.
- For the all-event time-frequency ROI, reuse the original 10,000 Cox shifts directly. For isolated ROI and each phase group generate separate seeded plans. The four phase bands use identical rotations within each event definition. Independent seeds across sessions allow combining corresponding draws. Shifts are conditional on the eligible NREM time axis and assume approximate stationarity within an epoch.

## Phase

Each eligible HPC LFP segment has a 6 s reflected extension per end. Apply a third-order Butterworth bandpass design in second-order sections forward and backward, then the analytic Hilbert transform. Remove extension and boundary zones. Bands in Hz are 0.5–1.5, 1.5–4, 4–8 and 2–8. The last band overlaps the preceding bands and provides a sensitivity comparison with Cox. Phase 0° is the positive peak, 90° the falling zero crossing, 180° the trough and 270° the rising zero crossing. These labels refer to recording polarity. No sign alignment or layer-specific current-source inference is applied. Low amplitude and transient sharp waves can affect the phase estimate. Zero-phase filtering includes information after the trigger.

For each session compute the mean complex unit vector, MRL (its length), preferred angle, Rayleigh Z = n MRL² and PPC = (n MRL² − 1)/(n − 1). The only event null is the circular shift. Rayleigh Z and PPC are descriptive. Report 20° histogram bins and divide the observed event fractions by the fraction of eligible time in each bin, weighting each epoch by its actual share of events. Display the shifted rate using the same denominator. Group histograms are means of within-session fractions. The MRL test assesses first-harmonic concentration, and can miss opposing modes.

## Group estimands and tests

- Power and ITPC repeat the Cox Morlet implementation at each original 2–8 Hz grid point and lag from −100 to +100 ms inclusive. Power uses frequency-wise clean-NREM standard deviations. ITPC is the magnitude of the event-mean unit phasor at each bin. Average over the fixed ROI after computing each statistic. Compare both observed and mean-null values against archived circular-shift maps. The fixed-window mean tests a different question from the earlier Z ≥ 5 cluster screen.
- Each session is weighted equally within rat. Each rat has weight 1/3. MRL tests within-session concentration regardless of preferred direction. The common-phase test centers each session vector by its mean across observation and all shifts, averages complex vectors with these same weights, then takes the magnitude. Its reported angle is the direction of the excess vector. Session preferred angles are the uncentered observations. Neither test implies identical angles across animals. For each group statistic use the same aggregation on each of the 10,000 shift columns. The one-sided empirical P is (1 + number of shifted values at least as large as observed)/10,001. The low and high columns describe central 95% null ranges.
- BH FDR is applied separately to the 16 equal-rat phase tests (4 bands × 2 event definitions × 2 statistics) and the 4 ROI enhancement tests (2 outcomes × 2 definitions). Repeat these families within each rat and for the QC subset as descriptive sensitivity analyses. At session level adjust all 232 MRL tests together and 116 ROI tests together. Threshold q < 0.05. The overlapping event groups are not tested against one another.
- Equal-rat circular-shift probabilities concern these recordings. For generalization, animal_consistency.csv includes a separate exact upper binomial sign probability on each rat's mean observed-minus-shift effect. No additional surrogate events are generated. Three independent animals yield a minimum one-sided probability of 0.125. The sign probabilities are unadjusted. Automated staging warnings are preserved in the main analysis and excluded in the QC sensitivity subset.

The contact diagnostic averages HPC voltage at its own accepted ripple peaks. The recorded value is the central ±10 ms mean minus the average of the two flanks at 50–100 ms on each side in ADC counts. This is a check on local waveform orientation, not an anatomical marker. All phase signs are preserved.
