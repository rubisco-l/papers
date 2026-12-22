# Phase preservation across spontaneous BLA ripples

Project adaptation of [Mazaheri & Jensen 2006](https://doi.org/10.1073/pnas.0505785103).
Interpretation follows the caution on additive responses in
[Van Diepen & Mazaheri 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5813180/).
The specific windows, matching and simulation below are custom. No AR model.

From the repository root source analysis/hc14_paths.env. Set HC14_COX_OUTPUT to
the completed 10,000-shift Cox directory, HC14_COX_SHIFT_OUTPUT to its circular_shift
folder, HC14_GROUP_OUTPUT to the corresponding slow-phase directory with _work
caches, and PPI_OUT to a fresh output directory containing an empty _work folder.
Add this directory and ../hpc_slow_phase to MATLAB R2025a's path. Run sim_ppi,
inspect simulation.csv, then run_ppi and stats_ppi. Only resume with unchanged
inputs and code. Run verify_ppi.py and plot_ppi.py with the same environment.
The Cox and slow phase batches used here are cox_fig6_all_20261221_01 and
hpc_slow_phase_20261221_01. Their input validation and staging caveats apply.

For each band label, estimate phase at its midpoint (1, 2.75, 6, 5 Hz)
with a Hann weighted two-cycle local Fourier coefficient. These broad kernels
are not brick-wall passbands. Use separate windows ending 50 ms before and
starting 50 ms after the envelope peak. The second 2.75 Hz comparison moves
the post start to 250 ms. Fixed window phase offsets cancel in the magnitude.
The longest window spans 2 s, within the saved 3 s guard. No eligible window
crosses a clean segment boundary. PPI is the magnitude of the mean post minus
pre unit phase-difference vector. A consistent translation can preserve PPI.

Regenerate the original 10,000 whole-event-train rotations on eligible NREM
clocks per epoch using slow_plan. Assert identical saved clocks, IDs, offsets
and lengths. Apply the isolated mask to real and rotated ticks as before.
Within each session and group, give each shifted pre-phase bin the observed
share, evenly split among its events. Use 8 equal bins for n >= 300, 4 for
100–299 and 2 below 100. Stop on empty strata. Report mean effective sample
fraction and mean residual first circular moment discrepancy. Matching is
approximate within bins. Reweighting can alter finite sample bias. The
conditional reference is a matched surrogate test, not exact random assignment.

Average within rat then equally over rats on each column. Test decreases only,
p = (1 + count(null <= observed))/10001. BH across 2 groups x 5 windows in
each summary, separately across all 290 session tests. Null limits are central
95% ranges, not effect confidence intervals. Full and isolated groups overlap.
Check the 26-session subset and animal directions. The synthetic demonstration
uses a circular grid of 12,000 candidate trials and 10,000 distinct nonzero
offsets with fixed seed, phase selection, phase diffusion, noise, and either
a reset or a superposed Gaussian transient. It is one illustration per scenario,
not an estimate of sensitivity or specificity.

A fourth stress test repeats the reset with 3 rad background phase diffusion
instead of 0.8 rad. This probes the lower-tail test when ordinary phase
continuity is weak. The shifted pre-phase marginal remains nonuniform by design.
