# Cox Fig. 6 on HC-14 NREM

Cox et al., 2020, *Sharp Wave-Ripples in Human Amygdala and Their Coordination with Hippocampus during NREM Sleep*, [doi:10.1093/texcom/tgaa051](https://doi.org/10.1093/texcom/tgaa051), Fig. 6 i–v and Methods pp. 3–4. Both directions are estimated independently. In i–iv the arrow points from the ripple trigger to the recorded LFP. In v it denotes the assignment of phase and amplitude signals during continuous NREM.

## BLA-triggered HPC groups

[Three-group comparison](bla_groups/README.md) classifies BLA peaks using the nearest HPC peak within ±50 ms, reproduces the pooled observed arrays, and compares count-balanced ERP, power and ITPC across isolated, BLA-first and HPC-first events.

## Refreshing event shifts on the verified 29 sessions

Use the fresh output variables below and a separate HC14_GROUP_OUTPUT for the phase batch. The 10,000 draws are controlled by cfg.circular_draws. The random-anchor estimates and independent dPAC block test from cfg.shift_source are unchanged. The first two jobs can prepare the clocks offline from saved anchors. The last job needs the full LFP and author metadata. The map export now uses circular-shift baselines for methods i–iv. For historical random-baseline figures use the original code revision.

```sh
source analysis/hc14_paths.env
C=analysis/bla_hpc_response/cox_fig6
D=analysis/bla_hpc_response/hpc_slow_phase
export HC14_COX_OUTPUT="$PWD/result/bla_hpc_response/cox_fig6_all_20261221_01"
export HC14_GROUP_OUTPUT="$PWD/result/bla_hpc_response/hpc_slow_phase_20261221_01"
export HC14_COX_SHIFT_OUTPUT="$HC14_COX_OUTPUT/circular_shift"
mkdir -p "$HC14_GROUP_OUTPUT/_work" "$HC14_COX_SHIFT_OUTPUT/_work"
matlab -batch "addpath('$C','$C/circular_shift','$D'); plan_all_shifts; plan_slow_shifts; observed_profiles"
python3 -B "$D/plot_observed.py" "$HC14_GROUP_OUTPUT"
bash "$C/circular_shift/refresh.sh"
```

## Joint HC-14 analysis

Use the same MATLAB settings and surrogate seeds across a single joint manifest. The three entries of `cfg.manifests` correspond to the directories in `cfg.detections`. Eligibility requires a BLA mapping and the input reader checks the actual data for both regions. `screening.csv` records every session, including unavailable BLA mappings and warnings joined from the combined sleep session status table. All three flagged recordings stay in the main analysis. `counts.csv` and `effects.csv` also show the sensitivity analysis omitting flagged records. Groups are all eligible sessions, unflagged sessions, and each rat. No grouping by acquisition batch is used.

Run from the project root with two fresh paths. Keep the input manifests in their original order for seed reproducibility. Leave HC14_SESSIONS unset for this entry point. Use the individual entry point below for subsets.

```sh
source analysis/hc14_paths.env
export HC14_COX_OUTPUT="$PWD/result/bla_hpc_response/cox_fig6_all_$(date +%Y%m%d_%H%M%S)"
export HC14_COX_SHIFT_OUTPUT="$HC14_COX_OUTPUT/circular_shift"
COX=analysis/bla_hpc_response/cox_fig6
matlab -batch "addpath('$COX','$COX/circular_shift','-begin'); run_cox_all; replay_cox; summarize_cox_all"
python3 "$COX/audit_cox.py" "$HC14_COX_OUTPUT" > "$HC14_COX_OUTPUT/independent.log"
python3 "$COX/plot_cox_all.py" "$HC14_COX_OUTPUT"
python3 "$COX/write_reports.py" "$HC14_COX_OUTPUT"
python3 "$COX/circular_shift/write_shift_reports.py" "$HC14_COX_SHIFT_OUTPUT"
cp "$COX/README.md" "$HC14_COX_OUTPUT/METHODS.md"
cp "$COX/circular_shift/README.md" "$HC14_COX_SHIFT_OUTPUT/METHODS.md"
```

The joint runner uses the 18-session batch in `cfg.batch_reference` for main checkpoints only. It checks the saved numerical settings, input hashes and raw file sizes and modification dates against the two reference batches specified in config.m. It copies complete reference data, anchors and figures, then fills missing checkpoints from the selected raw contacts. To rebuild the earlier 18-session joint reference, use the code and configuration at fd5abc7. The nine-session inputs in cfg.reference and cfg.shift_checkpoints are retained for replay. The shift run reuses the main clean signals and complex wavelets. The two controls use the same observed events. The independent audit uses SciPy and NumPy. The plotting step uses Matplotlib and a Chinese font. MATLAB alone produces the estimates, tables, per-session figures and statistical checks.

For acceleration the joint runner can use the [optional averaging MEX](circular_shift/README.md) in `$HC14_COX_OUTPUT/_work` for both controls. Production used MATLAB R2025a and this kernel. For the same results with concurrent processing, run `run_cox_all("main")` and then `run_cox_all("shift")` in separate MATLAB processes once the cohort has been written. The shift process reuses available signals and reads missing ones from raw LFP. Run sequentially to avoid concurrent wavelet writes. The optional `precompute_cox_dpac` worker can fill the same method-v checkpoints during LFP preparation. Run it only once, as soon as the main cohort appears, and let it finish before the main process reaches step v. The optional precompute_cox_events worker may be started once after both runners and the dPAC worker are active. It fills early per-session checkpoints only, using completed wavelet caches, and stops before the last two recordings. Let it finish before either batch reaches the same method files. The sequential command above suffices. Verification includes a direct raw LFP replay of both directions for the shortest reference session. `_work` is disposable after the checks.

The configured cohort has 29 sessions. Import starts on CSV line 2 and keeps shank lists as strings. The expected cohort size is checked before processing. `bla_hpc_sessions.csv` pairs both controls by session. In `bla_hpc_counts.csv`, first, second and both denote random anchors, circular shifts and their session intersection. For dPAC only first applies, using the separate block test. `pac_peak_roi` checks the global t maximum without a significance requirement. The paired summaries require the combined sleep QC table. The optional plotting step produces `bla_hpc_summary.png`.

### Additional descriptive and statistical readouts

- The main counts retain the historical criteria below. In `metrics.csv`, `erp_max_p` and `spectrum_max_p` add within-curve Monte Carlo checks. Standardize at each time or frequency over the observed and surrogate curves together so that every curve is scored identically. Rank the observed maximum absolute ERP score or maximum positive-direction Welch score among all maxima, ties included. Divide by 1001 (random) or 10001 (shift). This addresses searching along one axis under the chosen null. Surrogate exchangeability is an assumption. No multiplicity adjustment across sessions, directions or methods is implied.
- The 2–8 Hz window follows the SPW-related range discussed on Cox p. 9. The 100–200 Hz window is the common coverage of the two HC-14 detection bands and the wavelet grid. It excludes BLA activity above 200 Hz. A band hit for power or ITPC requires at least one pixel of a positive qualifying Z=5 cluster within ±100 ms and the band. A dPAC region hit requires a significant cluster intersecting 2–8 Hz phase × 100–200 Hz amplitude. These descriptive masks do not localize cluster significance. Mean differences use all pixels in each window without selection on significance. The ±100 ms interval and band summaries are additional HC-14 readouts.
- The session matrix shows paired control results. The effect plot preserves session pairs. The profiles take pointwise medians within each animal and then across animals, with separate scales for each row shared by the two directions. They summarize different recording contacts, polarities and event counts. Sessions are repeated observations within animals. Events are not pooled across sessions.

## Individual batch entry point

From the repository root, run the analysis in MATLAB R2025a with Signal Processing Toolbox and Statistics and Machine Learning Toolbox.

```sh
source analysis/hc14_paths.env
matlab -batch "addpath('analysis/bla_hpc_response/cox_fig6','-begin'); run_cox_fig6; export_cox_clusters; verify_cox_fig6"
```

`config.m` records the schedule and thresholds. `HC14_COX_OUTPUT` selects a new batch path and `HC14_SESSIONS` optionally selects a comma-separated subset from the manifest. Each numbered output directory has `by_session.csv`, `by_rat.csv`, and matching PNG/MAT files for each session and direction. The runner checkpoints each completed result. Reuse an output directory only to resume with identical configuration and inputs. Call `run_cox_fig6(1)`, then `run_cox_fig6(2)` and so on for separate invocations. `render_cox_fig6` regenerates the PNG files from the saved estimates. Intermediate prepared LFP and Morlet series in `_work/` can be removed after verifying the batch. The source anchors, actual randomized draws, and their sample-to-recording mapping are in `events/`. Session and rat summaries are published as Markdown by the auxiliary `write_reports.py <batch-directory>` command once MATLAB writes the CSVs. Copy this methods file to `METHODS.md` within that batch to preserve the run's documentation.

## Inputs and implementation details

- HC-14 supplies the existing BLA (100–300 Hz) and HPC (100–200 Hz) detections, session-specific selected contacts, and NREM state 3. The two masks are excluded jointly within detection epochs. State 3 is not divided into N2/N3. The input manifest initially inferred some Rat11 indices from dates. The joint audit verifies the included dates against sessionindexing.mat and the BLA shanks against Structures.txt. LFPs are the single selected HC-14 contacts in ADC counts. Cox used adjacent bipolar human contacts and a 70–110 Hz human detector. HC-14 was recorded at 1,250 Hz. The selected channels are high-passed at 0.3 Hz and resampled to 1,000 Hz. Cox's human 50 Hz-family notches are not imposed on HC-14. Each trigger is moved from the detector's negative trough to the maximum Hilbert envelope inside that event's existing boundaries.
- A true trigger must have a full, jointly clean window on each side. The null makes 1,000 independent draws of equally many anchors sampled uniformly with replacement from eligible NREM sample times. The complete surrogate window cannot overlap any true trigger's complete window. Surrogate windows can overlap one another. This exclusion is evaluated on the native 1 kHz analysis grid, and again for the nearest 250 Hz time–frequency grid, keeping the same surrogate draws for Fig. 6 i–iv. Event sets are not matched to their counterparts by NREM bout, by local LFP or by time.
- i: The real and 1,000 null average trials are demeaned across their ±750 ms windows. The shaded band is the 2.5th–97.5th percentile separately at each time. Crossing counts carry no whole-trace correction.
- ii: Welch is applied to each average ERP, using a 1.25 s Hamming window, 95% overlap, and a 2,048-point FFT on the 1 kHz signal (0.48828125 Hz resolution). The Hamming taper follows the MATLAB pwelch convention. The original does not specify the taper. Z scores are computed frequency by frequency. The table also gives the number of frequencies with nominal one-sided Z≥3. This count carries no correction across frequencies.
- iii: Fifty log-spaced 0.5–200 Hz complex Morlets with temporal FWHM ranging log-linearly from 3 to 0.025 s. The 5 s padding is reflected within each clean trial, then removed. Squared magnitudes are normalized over all sampled clean NREM before averaging into maps. The nearest-grid alignment yields 375 symmetric 4 ms samples inside ±750 ms.
- iv: The magnitude of the across-trial circular mean of unit phase vectors is computed separately at every time–frequency bin for the real and each surrogate set. Both iii/iv report signed real-minus-null Z maps. The dynamic Cox contours use connected components spanning at least 2 frequency and 10 time bins and up to five integer thresholds from 3–25. Z=5 cluster counts are reported as a fixed comparison reference, with no cluster permutation P value for iii/iv. Eight-neighbor connectivity and evenly thinned threshold levels implement choices the paper leaves unspecified.
- v: Concatenate the clean Morlet series, form complete 60 s blocks, and discard the tail. Use Eq. 3–4 with f_amp > 2 f_phase. Each block uses 100 independently drawn circular phase shifts relative to amplitude, shared across its frequency pairs. The PAC section does not give the shift range, so the implementation uses the same paper's functional connectivity range of 1–59 s at 250 Hz sample resolution. A one-sample, one-tailed t map across blockwise standardized dPAC enters 1,000 sign-flip permutations. Positive 8-connected clusters with pointwise p<0.10 and at least 2×2 frequency-bin span are scored by summed t versus the maximum null mass and tested at cluster p<0.05. Cluster mass, connectivity, and Monte Carlo plus-one are implementation choices for details left unspecified by the paper.
- Results are inferred separately per session. Rat summaries give equally weighted session medians and number of qualifying sessions within each rat. A session's peak effect and statistic refer to its own peak and can occur at different times or frequencies. The rat labels do not imply a pooled-waveform test or a population-level P value. The arrow convention does not establish causal modulation.

## Coripple-style circular-shift sensitivity analysis

The [circular-shift control](circular_shift/README.md) repeats i–iv against the selected Cox batch, using independent epoch offsets and exactly matched trigger counts. It reports paired session and rat outcomes.
