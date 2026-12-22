# Fig. 4c: author-saved gain, partial reconstruction

`replot.py` reads the extracted all-rats variables directory or the original archive, selects Rat08 and Rat10 BLA shanks from the mappings used by the Fig. 2c workflow, and joins cells by (rat, session, shank, cluster). `finalType` values 1 and 2 identify putative pyramidal cells and interneurons. Author Poisson p-values are selected at <0.0005 in either direction. `allccg.gain2` is the 10-ms ripple-peak-aligned firing rate divided by the non-ripple SWS baseline; these are author-saved values, not recomputed here.

Following the default in the author's `OrderedImagesc`, each full 4-s gain curve is min-max normalized and sorted by the position of its maximum; the display is limited to ±0.5 s. The precise normalization range and ordering used in the published figure have not been established. Constant or nonfinite curves are excluded and reported. The example LFP traces are not included. Rat08 and Rat10 are plotted; the Rat11 BLA mapping has not been located. Therefore this is a partial reconstruction, not the three-rat published panel.

Run from the project root with Python 3, NumPy, SciPy and Matplotlib:

```sh
source analysis/hc14_paths.env
python3 analysis/fig4c/replot.py --archive "$HC14_ARCHIVE" --rat10-info /path/to/Rat10-Info --output result/new_fig4c_directory
```

The output directory must not exist. Outputs include PDF/PNG, selected-cell and plotted-cell tables, and a provenance JSON with checksums and settings. The plotted cell row index is zero-based. Author inputs are read only; `--archive` accepts the extracted directory or a tar.gz file. Rat10 uses `Structures/BLA.mat` and validates session names against `Rat10-SessionList`. Rat08 mapping source is documented in `analysis/fig2c_batch/README.md`.

## Recompute modulation with author ripple events

`recompute_modulation.py` analyzes the first three sessions each for Rat08 and Rat10 using author `.rip.evt`, `.res`/`.clu`, author BLA mapping and author pooled Poisson results. It uses existing Fig. 2c 1-second Buzcode automatic NREM (state 3), **not author SWS**, and validates neither ripple detection nor the automatic sleep boundaries. XML acquisition sampling rate is used to convert spike samples to seconds. Event starts determine whether a ripple is selected; event total duration is summed as in `PoissonRippleMod.m`. Spike times are limited to NREM and intervals use `[start,end)`. Baseline is NREM excluding each selected ripple with 100 ms padding on each side. Overlapping padded intervals are merged. The original MATLAB interval endpoint behavior remains unverified.

The missing original `poissonTest` is replaced by explicit inclusive Poisson tails `P(X >= observed)` and `P(X <= observed)` using SciPy. As in the author code, if baseline or ripple spike count is zero both p values are NaN. This is a documented approximation until the original implementation and SWS labels are found. The classification threshold is `<0.0005` for each direction. No claim of exact reproduction follows from matching classifications alone.

```sh
python3 analysis/fig4c/recompute_modulation.py \
  --data-root /path/to/hc-14 --archive /path/to/AllRats-Variables.tar.gz \
  --states-root /path/to/fig2c-run/sessions --rat10-info /path/to/Rat10-Info \
  --output result/new_modulation_run
```

Outputs are per-cell counts, rates, p values, author values and classes in `cell_comparison.csv`, plus a confusion matrix, input hashes and limitations in `summary.json`. The output must not already exist. Each input file is read only.

## Rat08 single-session ripple detection comparison

`detect_ripple_pilot.m` runs the local diagnostic Buzcode detector on Rat08-20130708's two `.cat.evt` sleep intervals. Input/output paths and Buzcode dependencies come from environment variables. It chooses one of zero-based channels 16/21/7/13 using the existing local mean/median RMS selector (first sleep's central 120 s). Each entire sleep interval is filtered and normalized independently. Settings are 100–200 Hz, [1,4] SD, merge gaps below 30 ms, duration 20–130 ms. The 30 ms merge comes from the previous workflow, not an explicitly specified paper parameter. No noise channel is supplied because the original non-HPC control channel has not been established. Buzcode's event peak is the negative trough of the filtered signal within each event, not necessarily its power maximum. This is an approximate comparison, not the original author detector.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
HC14_OUTPUT_DIR=result/new_detection_run \
matlab -batch "addpath('analysis/fig4c'); detect_ripple_pilot"
python3 analysis/fig4c/compare_ripple_events.py \
  --event-file /path/to/Rat08-20130708.rip.evt \
  --states /path/to/Rat08-20130708/states_1s.csv --run result/new_detection_run
```

`compare_ripple_events.py` matches sleep-epoch events one-to-one by ascending absolute peak difference, using 50 ms by default. This greedy policy is not guaranteed to maximize match count. Event comparisons contain both matched and unmatched entries; NREM summary first matches within all sleep, then requires both peaks within automatically scored NREM. Those intervals are not author SWS. Inputs are read only; the run directory must be new. Store the exact detector and selector source revisions or checksums with any new run.

## Post-sleep channel and baseline audit

`audit_ripple_channel_baseline.m` tests Rat08-20130708's second sleep epoch using channels 16, 21, 7 and 13 with identical full-epoch settings. Channel 7 is additionally tested with (1) the median-SD full minute as the `restrict` normalization interval and (2) the first sleep's SD supplied via `stdev` while retaining the second sleep's mean. The single minute is selected by computing 60 s SD of 100–200 Hz filtered, 11-sample-smoothed squared LFP; it is an exploratory sensitivity test, not a validated or author-provided baseline. The last partial minute is omitted. The local FMAToolbox `FindInInterval` compatibility function in `analysis/fig2c_batch/compat` is used. No non-HPC control channel is applied.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
HC14_PILOT_DIR=result/fig4c_ripple_detection_rat08_20130708_20261118_01 \
HC14_OUTPUT_DIR=result/new_post_audit \
matlab -batch "addpath('analysis/fig4c'); audit_ripple_channel_baseline"
python3 analysis/fig4c/summarize_ripple_audit.py --run result/new_post_audit \
  --event-file /path/to/Rat08-20130708.rip.evt
```

The summarizer uses global greedy one-to-one peak matching at 50 ms for each condition. `condition_summary.csv`, per-condition event files and diagnostic JSON, minute power statistics and a plot are created in the new result directory. Large transient signals require waveform/control-channel review before interpreting them as artifacts. Choosing a baseline on the same recording and comparing with author events is exploratory; the apparent match improvement is not independent validation.

## Raw waveform and non-HPC control inspection

`inspect_lfp_artifacts.py` reads raw LFP only and samples the largest channel-7 ripple-band transient from each of the five 60 s blocks with highest power SD, plus 12 equally time-spaced events unmatched to author and eight matched events from `ch7_median_minute`. The latter are selected after greedy 50 ms matching, not randomly. Raw 1 s traces and ±150 ms raw/100–200 Hz plots use zero-based channels 7/13 (HPC candidates) and 48/57/49 (Rat08 session-1 BLA shank 7, from the author shank mapping and session XML). Per-event metrics are computed for all eight BLA contacts and four HPC candidates. Control QC uses 18 equally spaced 60 s windows in post-sleep; it does not cover the entire recording. Filtered inspection plots use SciPy third-order bandpass, forward/backward. ADC values are uncalibrated.

`audit_nonhpc_control.m` compares Buzcode's `noise` option with BLA channels 48 and 57 against the same ch7 median-minute normalization used in the sensitivity audit. The local Buzcode normalizes the noise channel with its own full-epoch mean but the supplied hippocampal SD; this is not independent per-channel z-scoring. Channel 48 is the author-provided representative of BLA shank 7; channel 57 is a same-shank candidate with lower sampled raw RMS. Neither is confirmed as the author's original noise control, and BLA activity may be physiological. Rejection is exploratory; do not automatically treat unmatched events as noise or remove matched events as false positives.

```sh
python3 analysis/fig4c/inspect_lfp_artifacts.py --lfp /path/to/session.lfp \
 --author /path/to/session.rip.evt --audit result/previous_post_audit --output result/new_inspection
HC14_DATA_ROOT=/path/to/hc-14 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
 HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
 HC14_PILOT_DIR=result/previous_detection HC14_AUDIT_DIR=result/previous_post_audit \
 HC14_OUTPUT_DIR=result/new_control_audit matlab -batch "addpath('analysis/fig4c'); audit_nonhpc_control"
python3 analysis/fig4c/summarize_control_inspection.py --inspection result/new_inspection \
 --audit result/previous_post_audit --control result/new_control_audit --author /path/to/session.rip.evt
```

`control_summary.json` reports whether rejected events had previously matched the author, retaining the same pre-rejection matching assignments; no rematching is used. High-power sample association uses a 100 ms window. Outputs retain source metadata and separate event/diagnostic files. The MATLAB control run requires a fresh output directory.

## Artifact-masked baseline pilot

The maintained detection core has moved to `analysis/ripple_detection/ripple_detect_core.m`; `detect_clean_baseline.m` here is a compatibility entry that delegates to it. The standardized workflow and current run instructions are in `analysis/ripple_detection/README.md`.

`detect_clean_baseline.m` reruns the original channel selection for each session. Candidate artifact samples are where raw LFP differences between consecutive samples exceed 1000 ADC in **both** the highest- and second-highest-scoring candidate hippocampal channels at the same sample. For the original Rat08-20130708 pilot these are channels 7 and 13. Selecting the second-ranked channel is an adaptation for the other sessions, not an author method. This 1000 ADC diagnostic threshold was used in the prior Rat09 workflow; it is not an author-validated artifact classifier. Each marked sample is padded by 1 s on each side and overlapping masks are merged. The continuous original LFP is not edited. The detector filters the complete sleep epoch, calculates mean and SD on the complement of these masks, then excludes candidate ripple intervals overlapping a mask. No BLA or other non-HPC noise channel is used.

`compat/bz_FindRipples_cleanmask.m` is a licensed copy of the prior `bz_FindRipples_diagnostic` with a single compatibility change: one call to `InIntervals` replaces a loop that recomputed the identical full mask once per interval. It preserves the detector algorithm but avoids unnecessary repeated work with many clean intervals. The existing `analysis/fig2c_batch/compat/FindInInterval.m` supplies the missing FMAToolbox MEX equivalent. This is project-adapted code, not the original author's detector.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_INFO_ROOT=/path/to/info-parent HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
 HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
 HC14_OUTPUT_DIR=result/new_clean_baseline \
 matlab -batch "addpath('analysis/fig4c'); detect_clean_baseline('Rat08-20130708')"
python3 analysis/fig4c/compare_clean_baseline.py --run result/new_clean_baseline \
 --pilot result/previous_detection --audit result/previous_post_audit \
 --author /path/to/Rat08-20130708.rip.evt
```

`candidate_events.csv` includes overlap flags; `detected_events.csv` excludes flagged events; `artifact_intervals.csv` records the masks; `detector_parameters.json` records normalization and stage counts. `comparison_summary.csv` and `comparison_pairs.csv` use an identical artifact-free epoch scope for author, new and older events. The matching method is greedy one-to-one by absolute peak distance <= 50 ms, not necessarily maximum cardinality; for this run it was independently checked to achieve maximum cardinality for the new-versus-author comparison in each sleep epoch. The column `author_peak_s` contains the original detector peak when `condition=clean_vs_original`. The masking criteria are exploratory and may miss artifacts or remove genuine events. Comparisons are over sleep epochs, not author SWS; no source data are modified.

## Five-session batch

`run_clean_baseline_batch.m` calls the same detector for Rat08-20130709/10 and Rat10-20140619/20/22. For Rat08, hippocampal shanks 1–4 are candidates; for Rat10, shanks 17–20; representative channels are read from each animal's `ShankChannels.mat`. Selection uses the central 120 s of the first sleep interval; the selected and second-ranked candidates form the artifact mask. Every `.cat.evt` sleep sub-epoch is normalized separately, including adjacent postsleep sub-epochs. This differs from merging contiguous epochs and must be considered when comparing across sessions. `compare_clean_batch.py` reports both author-match and detection-match fractions with the same artifact mask on both event lists, and writes one-to-one match rows per session. Results are relative to author annotations, not truth.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_INFO_ROOT=/path/to/info-parent \
 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
 HC14_BATCH_OUTPUT=result/new_batch matlab -batch "addpath('analysis/fig4c'); run_clean_baseline_batch"
python3 analysis/fig4c/compare_clean_batch.py --run result/new_batch --data-root /path/to/hc-14 --info-root /path/to/info-parent
```

The output directory must be new. Per-session errors are recorded as `error.txt`; the comparison records missing/failed sessions. User can review `session_summary.csv`, individual `event_comparison.csv`, artifact intervals, detector parameters and input checksums. The fixed 1000 ADC threshold and 1 s margins are exploratory and have not been independently validated for each session.

## Continuous LFP and event examples

`plot_event_examples.py` chooses the first artifact-mask-free 30 s window, scanning from the start of each sleep epoch in 5 s steps, that contains at least two `matched`, `detected_only` and `author_only` events. It plots the continuous raw selected-channel LFP and author/detector peak markers, then plots two examples per category with raw LFP, a visualization-only 100–200 Hz filter, and **all** nearby event boundaries and peaks. Unmatched means unassigned under the one-to-one peak matching rule; a nearby event can already be paired with a different event. Display filtering is SciPy third-order SOS forward/backward on a 1 s snippet, not the full-epoch Buzcode detector waveform. Raw and filtered traces have separate vertical axes. Examples are illustrative, not randomly sampled or independently validated.

```sh
python3 analysis/fig4c/plot_event_examples.py --session-dir /path/to/Rat08-20130709 \
 --results result/previous_batch/Rat08-20130709 --output result/new_waveform_examples
```

The new output directory contains PNG figures, selected event identities and provenance. Original LFP is read only.

## Diagnose unmatched events

`analyze_unmatched_events.py` reconstructs the same masked, per-sleep-sub-epoch, greedy one-to-one 50 ms peak matching for the original Rat08 pilot plus the five-session batch. It classifies each unmatched event with mutually exclusive priority: (1) strict interval overlap with an opposite event already paired to another event (`candidate_merge` for author-only, `candidate_split` for detected-only); (2) overlap with an unpaired opposite event; (3) no interval overlap but an opposite peak within 50 ms; (4) no interval overlap and no opposite peak within 50 ms. Overlap alone does not establish a true merge or split; other differences in event boundaries or matching may explain it. Category 4 is only absence under this time criterion, not proof of missed true ripples. Counts refer to unmatched events, not independent physiological episodes. Events outside the same sleep sub-epoch and events excluded by the artifact mask are not compared.

```sh
python3 analysis/fig4c/analyze_unmatched_events.py --data-root /path/to/hc-14 \
 --batch result/five_session_batch --pilot result/original_pilot --output result/new_unmatched_audit
```

The output includes per-session totals, every unmatched event, selected and nearest opposite peaks, and checksummed inputs. Use a new output directory.

## SD threshold sensitivity across six sessions

`sd_sensitivity_batch.m` reruns the detector with SD scales 0.75 and 1.25 for the pilot and five-session batch. It holds the selected hippocampal channel, frequency band, sampling, per-epoch mean and artifact rule fixed, re-reads the same two raw channels and reconstructs mask intervals to avoid CSV floating-point boundary shifts; the reconstructed intervals and baseline mean are checked against the original run. Scaling is implemented with Buzcode's `stdev` option, and therefore changes **both** the low and high thresholds: relative to the unscaled baseline SD, `[0.75,3]`, `[1,4]` and `[1.25,5]`. It reuses the original 1.00 event files and drops detections overlapping the same mask. The 0.75 and 1.25 settings are exploratory, not paper parameters. Each sleep sub-epoch is normalized separately as in the reference run.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
 HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor \
 HC14_REFERENCE_BATCH=result/previous_five_session_batch HC14_PILOT_DIR=result/previous_pilot \
 HC14_BATCH_OUTPUT=result/new_sd_sensitivity matlab -batch "addpath('analysis/fig4c'); sd_sensitivity_batch"
python3 analysis/fig4c/compare_sd_sensitivity.py --run result/new_sd_sensitivity \
 --batch result/previous_five_session_batch --pilot result/previous_pilot --data-root /path/to/hc-14
```

The same author events eligible under the artifact mask are matched independently at each setting, one-to-one using peak differences <=50 ms. Results include pooled, per-session, per-epoch and per-event comparisons and maximum-cardinality match checks. Because threshold changes can merge, split, or shift event peaks, event identities and matched sets are not guaranteed to be nested. Comparing to the authors' event list does not establish ground-truth precision or recall.

## Non-BLA control channel experiment

`test_nonbla_noise.m` tests Rat10-20140622, author session 3, with shanks 1 and 2 mapped to CeCM (central/medial amygdala) by `Rat10-Info/Structures/CeCM.mat`, and verifies they are neither BLA nor Hpc according to those respective files. `ShankChannels.mat` maps them to zero-based channels 33 and 41. CeCM is not BLA but is still amygdala; genuine neural high-frequency activity may coincide with hippocampal ripples. These contacts are candidates, not confirmed original author noise channels.

The reference channel 149, artifact masks, clean-baseline mean/SD, 1/4 thresholds, sleep sub-epochs and detector remain fixed. The script reconstructs and checks mask boundaries and baseline statistics, then reruns the detector using the local Buzcode `noise` parameter separately for each CeCM channel. This Buzcode implementation centers the control-channel power using its full-epoch mean but divides by the hippocampal clean-baseline SD and excludes events when the normalized control power crosses the high threshold. It does **not** compute an independent control-channel z-score. Retained and noise-rejected events are checked to partition the pre-control reference events after the original artifact mask. Author matching is recomputed separately for every condition; rejection by prior author-match status is also reported.

```sh
HC14_DATA_ROOT=/path/to/hc-14 HC14_INFO_ROOT=/path/to/info-parent HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
 HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor HC14_REFERENCE_DIR=result/previous_batch/Rat10-20140622 \
 HC14_OUTPUT_DIR=result/new_nonbla_control matlab -batch "addpath('analysis/fig4c'); test_nonbla_noise"
python3 analysis/fig4c/compare_nonbla_noise.py --run result/new_nonbla_control --reference result/previous_batch/Rat10-20140622 \
 --author /path/to/Rat10-20140622.rip.evt --info-root /path/to/info-parent
python3 analysis/fig4c/inspect_nonbla_noise.py --run result/new_nonbla_control --session-dir /path/to/Rat10-20140622
```

The new output directory contains event lists, exclusions, diagnostics, a comparison table, source hashes and six non-random waveform examples. Nine 30-second QC windows are sampled across the three sleep sub-epochs, not a full recording QC. The figure shows snippet-filtered 100–200 Hz LFP for illustration, not the complete Buzcode detector signal. Author matching is a reference, not evidence that a rejected event is physiologically valid or invalid.

## Non-BLA controls in the other five sessions

`build_nonbla_manifest.py` reads author mappings to select one representative control per session. For Rat08 sessions 1–3, `StructureMapping.ods`, sheet `All`, the session-date rows and column 55 under shank 20 map respectively to `Cx`, `Cx` and `DEn`; `ShankChannels.mat` gives channel 154. For Rat10 sessions 1–2, `Structures/CeCM.mat` maps shank 1 to CeCM, and `ShankChannels.mat` gives channel 33; the script checks BLA and Hpc mapping exclusion. Rat08 Cx is an unspecified cortical label; DEn is dorsal entorhinal cortex, and CeCM is central/medial amygdala. These are putative recording locations, not confirmed author artifact electrodes, and both DEn and CeCM can have neural activity.

`test_nonbla_noise_batch.m` fixes the earlier HPC selection, artifact intervals and clean mean/SD, and tests Buzcode `noise` at the given control. `compare_nonbla_batch.py` independently rematches each condition to author events, at <=50 ms, and reports rejection according to the pre-control matching; it checks that retained and rejected events partition the earlier set, and checks maximum cardinality per epoch. It incorporates prior Rat10-20140622 channel-33 results without rerunning them. `qc_nonbla_batch.py` samples three 30 s windows per sleep sub-epoch; lack of clipping in those windows does not prove a control is clean.

```sh
python3 analysis/fig4c/build_nonbla_manifest.py --info-root /path/to/info-parent \
 --batch result/previous_five_session_batch --pilot result/previous_pilot --output result/new_nonbla_batch
HC14_DATA_ROOT=/path/to/hc-14 HC14_BUZCODE_ROOT=/path/to/buzcode_minimal \
 HC14_SELECTOR_ROOT=/path/to/reproducible_sleep_ripple/code/vendor HC14_OUTPUT_DIR=result/new_nonbla_batch \
 matlab -batch "addpath('analysis/fig4c'); test_nonbla_noise_batch"
python3 analysis/fig4c/compare_nonbla_batch.py --run result/new_nonbla_batch --data-root /path/to/hc-14 \
 --prior22 result/previous_Rat10_20140622_control
python3 analysis/fig4c/qc_nonbla_batch.py --run result/new_nonbla_batch --data-root /path/to/hc-14 \
 --prior22 result/previous_Rat10_20140622_control
```

The manifest builder creates a new output directory. If a session fails, its `error.txt` remains and it can be retried in a second output directory by setting `HC14_ONLY_SESSION` after creating a new manifest, then passing `--fallback-run` to the comparison. The current 20130708 session used this path because its earlier pilot metadata lacked the later `candidate_channel0` field; all four other sessions were completed in the first run. `noise` normalization and general caveats are described in the single-session section above.

## Reciprocal exploratory event-locked modulation

`reverse_modulation.py` compares BLA 100–300 Hz events with hippocampal cells and, as a same-pipeline reference, HPC 100–200 Hz events with BLA cells. It reads the unified detector's `sleep`-baseline event lists, which still include all sleep recording periods, intersects automatically scored NREM with `.cat.evt` sleep/presleep/postsleep periods, and excludes the union of both regional artifact masks from both analyses. Events whose start and end are in clean NREM are retained; baseline removes each retained event plus 100 ms on each side. Event time is the union of event intervals. Author finalType 1/2 cells are selected with the established Rat08 and Rat10 shank mappings. Each cell is classified using inclusive SciPy Poisson tails at p < 0.0005 per tail; zero-count cases are untestable. This approximates the missing author `poissonTest`; no across-cell correction or independent-neuron/animal inference is performed.

The figure uses spikes in ±0.5 s around the detector's filtered negative trough (only complete clean-NREM windows), 10 ms bins divided by non-event baseline firing rate, then min–max normalizes and orders each displayed curve within that 1 s window. This normalization and order differ from the existing Fig. 4c replot's 4 s window, and the selection and plot use the same data. The resulting plots are descriptive. BLA event detection is exploratory and not established as local BLA ripples; different region frequency bands and differing cell populations preclude a direct symmetry or causality claim. Automatic NREM is not independently validated author SWS.

```sh
python3 analysis/fig4c/reverse_modulation.py --data-root /path/to/hc-14 \
 --info-root /path/to/info-parent --archive /path/to/AllRats-Variables.tar.gz \
 --events result/unified_ripples_20261119_01 \
 --states result/fig2c_resumed_20261118_101058/sessions --output result/new-reciprocal-run
```

Outputs: cell and session CSVs, heatmap, and summary JSON with checksums and limitations. Input is read-only and output must be new. `result/fig4c_reciprocal_20261120_01` is an invalid preliminary run: it omitted `presleep`/`postsleep`; use `result/fig4c_reciprocal_20261120_02` instead.

### Current nine-session MATLAB reciprocal analysis

The maintained core is now `reciprocal_config.m` and `run_reciprocal.m`; the earlier Python `reverse_modulation.py` remains the historical six-session implementation. The new entry reads the session manifest and epoch-baseline event CSVs from the nine-session unified detection run. It obtains author session indices and finalType from the original archive, verifies archive session names, and uses each manifest row's HPC/BLA shank sets and state path. Rat11 archive session indices (11, 12, 14) match the dates by name; the anatomical assignment of Rat11 BLA shanks still rests on the inferred mapping documented by the detector. Both regions' artifact masks are combined; only sleep-recording NREM time outside that union is eligible. Unlike the historical code, both ends of each event and each ±0.5 s plotting window must lie in the same clean interval. An inclusive Poisson-tail calculation implemented using MATLAB `gammainc` classifies cells at p < 0.0005 per tail; as in the historical approximation, either zero count is untestable. The window-edge change is minor but means this is not solely a change of input detector. No across-cell correction is performed.

```sh
export HC14_DATA_ROOT=/path/to/hc-14
export HC14_ARCHIVE=/path/to/AllRats-Variables.tar.gz
export HC14_EVENTS_ROOT=/path/to/unified_nine_sessions
export HC14_OUTPUT_DIR=/path/to/new-result-directory
matlab -batch "addpath('analysis/fig4c');run_reciprocal"
# Optional independent verification (SciPy; not required for the MATLAB analysis):
python3 analysis/fig4c/verify_reciprocal.py --run "$HC14_OUTPUT_DIR" --data-root "$HC14_DATA_ROOT" --events "$HC14_EVENTS_ROOT"
```

`reciprocal_config.m` centralizes paths, thresholds and bins; `HC14_SESSION_MANIFEST` selects a different manifest. Results are `cells.csv`, `sessions.csv`, a descriptive heatmap, `run.log`, and input/code checksums and config. See `result/fig4c/README.md` for the run index. The historical result used sleep-state (REM+NREM) baseline for event detection, whereas the current main detection baseline is the artifact-excluded whole sleep recording epoch, including any Wake. Different event detections, and the stricter clean-interval endpoint rule, limit direct numerical attribution. BLA events remain unvalidated as local ripples, and pooled cells are not independent animals.

The reciprocal workflow also supports `HC14_RECIPROCAL_SCOPE=recording`, which uses complete `.cat.evt` sleep/presleep/postsleep recording intervals without consulting state labels. These intervals may include Wake. Event and non-event baselines are both restricted to this scope and exclude the union of region-specific artifact masks. The default `nrem` scope remains unchanged. `sessions.csv` calls the denominator `clean_eligible_seconds` for either scope. The heatmap additionally exports `heatmap_rows.csv` mapping each plotted row to the session, shank, and cluster. Verify the recording scope with `verify_reciprocal.py` as above plus `--scope recording`. Comparing with the NREM result changes both event and baseline time and may mix distinct physiological states; no state-matched adjustment is performed.

For separate automatic REM (`buz_state=5`) analysis, set `HC14_RECIPROCAL_SCOPE=rem` and use `--scope rem` for the independent verifier. The default `nrem` (`buz_state=3`) and `rem` each intersect sleep recording intervals, so Wake is excluded; each state's event periods and non-event baseline are computed independently after the same combined artifact masking. Detection itself remains performed using the full recording-epoch baseline. REM event numbers are low in some sessions. The inherited rule treats zero event or baseline spikes as untestable, so absence of significant modulation is not evidence of no effect. Counts by state are descriptive, not an inferential test of the difference between states. Empty heatmap panels have n=0.

Set `HC14_RECIPROCAL_SCOPE=sleep` to combine automatically scored REM and NREM within `.cat.evt` sleep recording intervals while excluding Wake. Adjacent REM and NREM intervals are merged before artifact exclusion, so events and ±0.5 s windows crossing a REM/NREM transition can be included if the entire interval remains within clean REM+NREM. Recompute baseline and Poisson classification on the combined exposure; do not concatenate separately classified heatmaps. Independent verification uses `--scope sleep`.

### Eighteen-session extension

Use the same core with `HC14_EXTRA_SESSION_MANIFEST` and `HC14_EXTRA_EVENTS_ROOT` set together. The extension manifest's rows with unavailable BLA or HPC mappings are excluded; duplicate session names are rejected. The original manifest and `HC14_EVENTS_ROOT` supply the first batch. All eligible rows use the same configured state scope and statistical method; input manifests, event and artifact files, cell data and code are hashed in provenance. For the independent check pass `--extra-manifest` and `--extra-events` alongside the original `--manifest`/`--events` arguments.

The 2026-12-12 18-session run combines `nrem_selection_detection_nine_20261203_01` and `buz_nrem_extension_20261211_02`, which use multi-window NREM channel selection and Buzcode-compatible epoch-baseline detection, while the response analysis pools REM+NREM and excludes Wake. This differs from the earlier 2026-12-01 nine-session run, which used the original single-window channel selection. Three extension sessions without confirmed BLA mappings are excluded. Rat08-20130712 automatic sleep scoring failed its prior QC; report counts both with and without that session. The per-cell minimum/maximum normalization and sorting by time of maximum are descriptive and can produce diagonal patterns, especially in down-modulated panels. Do not interpret these sorted patterns as sequential firing without an independent analysis.
