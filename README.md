[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25018018.svg)](https://doi.org/10.5281/zenodo.25018018)
 
 # Fixed-point FPGA NLMS motion-artifact cancellation for PPG heart-rate estimation

**Author:** Atick Hassan Nabil, Chittagong University of Engineering and Technology (CUET).

Accelerometer-referenced adaptive noise cancellation for wrist PPG, implemented as a bit-exact fixed-point MATLAB model and two
serial Verilog cores (a divider-free **shift-NLMS** and a multiplier-light **sign-sign LMS**), evaluated for accuracy on the
IEEE Signal Processing Cup 2015 (SPC 2015) recordings and for FPGA cost on an Artix-7 (xc7a35t) with Vivado.

**Main finding.** At 8-bit data / 19-bit weights / 32 taps per accelerometer axis, sign-sign LMS matches shift-NLMS accuracy on this
dataset (paired difference +0.00 bpm, 95 % CI [-0.07, +0.10]) with 33 % fewer LUTs (499 vs 750) and 37 % fewer logic LUTs.
The contribution is filter cost, not heart-rate accuracy: the LOSO mean absolute error is 2.16-2.17 bpm over all 22 recordings and 1.61 bpm on the 12 training recordings (DATA_01..12), which is below the 2.34 bpm that TROIKA reports on the same 12 recordings but above the roughly 1.3 bpm of later methods (see section 1.1.1; the systems differ).

Status: Stage A (filter study). The band-pass front end, the heart-rate tracker and the accuracy evaluation run in MATLAB;
only the adaptive filter is in RTL. There is no on-board test.

## 1. Results

### 1.1 Accuracy (average absolute error of heart rate in bpm, lower is better)

22 recordings (DATA_01..12 and the TEST_S.. recordings of SPC 2015), 20 subjects, hence 20 leave-one-subject-out (LOSO) folds.
In every fold the filter step size (`mu` or step) and the tracker's Viterbi jump penalty `lam` are chosen on the training subjects only ("nested").
Front end: causal 3rd-order Butterworth band-pass 0.4-4 Hz. Data are scaled so that the 99.9th percentile is 0.8 of full scale.
B is the data word length (Q2.(B-2)); weights have min(B+8, 24) fractional bits and 3 integer bits (B = 8: Q3.16, 19 bit).
L is the number of taps per accelerometer axis (3L taps in total). Weight-saturation events on real data at the selected `mu`: 0 in every design.

| Design | LOSO mean | LOSO median | DATA mean | TEST mean | max abs weight (worst over mu grid) | signed weight bits needed |
|---|---|---|---|---|---|---|
| float NLMS (reference, eps_reg = 0.03) | 2.10 | 1.67 | 1.59 | 2.71 | - | - |
| shift-NLMS, B=6, L=32 | 4.77 | 1.78 | 5.33 | 4.10 | 6,401 | 14 |
| **shift-NLMS, B=8, L=32** | **2.17** | **1.74** | 1.61 | 2.85 | 22,151 | 16 |
| shift-NLMS, B=10, L=32 | 2.11 | 1.68 | 1.59 | 2.73 | 112,744 | 18 |
| shift-NLMS, B=12, L=32 | 2.63 | 2.06 | 1.85 | 3.56 | 640,827 | 21 |
| shift-NLMS, B=14, L=32 | 2.53 | 1.94 | 1.84 | 3.36 | 5,626,068 | 24 |
| shift-NLMS, B=16, L=32 | 2.48 | 1.87 | 1.73 | 3.38 | 26,815,343 | 26 |
| shift-NLMS, B=20, L=32 | 3.29 | 2.16 | 2.98 | 3.65 | 67,108,864 | 28 |
| shift-NLMS, B=8, L=16 | 2.58 | 1.78 | 2.38 | 2.82 | 44,078 | 17 |
| shift-NLMS, B=8, L=64 | 2.24 | 1.77 | 1.72 | 2.86 | 18,833 | 16 |
| sign-error LMS, B=8, L=32 | 2.36 | 1.78 | 1.75 | 3.10 | 16,440 | 16 |
| **sign-sign LMS, B=8, L=32** | **2.16** | **1.72** | 1.61 | 2.82 | 22,416 | 16 |

Source: `results/stageA_results.csv` (columns `loso_mean`, `loso_med`, `loso_data`, `loso_test`, `wabs`, `wbits`). Figure: `results/aae_vs_wordlength.png`
(regenerate with `python scripts/plot_results.py`).

Quantisation-only comparison (SNR of the filter output of width B against B = 20, same algorithm, median over 22 recordings, from `results/stageA_results.mat`):
B=6: 2.7 dB, B=8: 10.6, B=10: 14.1, B=12: 16.1, B=14: 19.8, B=16: 32.4. This measures the deviation of the adaptive trajectories, not only rounding noise.

### 1.1.1 Context from the literature (not a head-to-head comparison)

The TROIKA paper (cited in section 7) reports an average absolute error (AAE) of 2.34 bpm on 12 subjects, i.e. the SPC 2015 training recordings DATA_01..12.
The error definition (mean absolute difference to the reference heart rate) and the windowing (8 s windows, 2 s shift) are the same as here. The matching number is therefore the DATA column of the table above, not the all-recording mean.

| System | AAE on DATA_01..12 (bpm) |
|---|---|
| TROIKA (Zhang, Pi, Liu 2015, as reported in the paper) | 2.34 |
| This work, sign-sign LMS, B=8, L=32 (nested LOSO) | 1.61 |
| This work, shift-NLMS, B=8, L=32 (nested LOSO) | 1.61 |

Read this with care:

- The systems are different. TROIKA is a complete method (signal decomposition, sparse spectrum reconstruction, peak tracking). Here an adaptive filter feeds a simple offline, non-causal Viterbi tracker. The table does not show that this filter beats TROIKA's method.
- TROIKA's parameters were tuned on these 12 recordings. Here step size, `lam` and taps are chosen inside nested LOSO folds, but the scaling constants use all files and the grids were widened after earlier runs (section 6).
- Later methods report lower error on the same 12 recordings (about 1.3 bpm, e.g. JOSS). The 10 TEST recordings are harder here (TEST mean 2.82-2.85 bpm), and the all-recording mean (2.16-2.17 bpm) is dominated by a few tracker lock failures (section 1.2).
- No independent dataset was used, and the TROIKA number is quoted from its paper, not re-run.

### 1.2 Paired comparison against shift-NLMS B=8 (subject level)

Unit of analysis: subject (20), mean of the recordings of each subject. 95 % CI by bootstrap over subjects (5000 resamples), p-value by random sign-flip test (20000 flips),
Holm correction over the 11 comparisons. Positive difference = worse than shift-NLMS B=8, L=32. Source: `results/stageA_paired.csv`.

| Design (vs shift-NLMS B=8, L=32) | mean difference (bpm) | 95 % bootstrap CI | raw p | Holm p | Holm p < 0.05 |
|---|---|---|---|---|---|
| float NLMS (reference, eps_reg = 0.03) | -0.06 | [-0.16, +0.01] | 0.187 | 0.561 | no |
| shift-NLMS, B=6, L=32 | +2.83 | [+0.20, +7.43] | 0.003 | 0.025 | yes |
| shift-NLMS, B=10, L=32 | -0.04 | [-0.14, +0.03] | 0.412 | 0.823 | no |
| shift-NLMS, B=12, L=32 | +0.36 | [+0.15, +0.60] | 0.002 | 0.018 | yes |
| shift-NLMS, B=14, L=32 | +0.29 | [+0.07, +0.55] | 0.016 | 0.113 | no |
| shift-NLMS, B=16, L=32 | +0.22 | [-0.00, +0.48] | 0.084 | 0.419 | no |
| shift-NLMS, B=20, L=32 | +1.06 | [+0.31, +2.35] | <0.001 | 0.004 | yes |
| shift-NLMS, B=8, L=16 | +0.48 | [+0.02, +1.29] | 0.067 | 0.399 | no |
| shift-NLMS, B=8, L=64 | +0.08 | [-0.00, +0.15] | 0.084 | 0.419 | no |
| sign-error LMS, B=8, L=32 | +0.23 | [+0.06, +0.48] | 0.004 | 0.030 | yes |
| sign-sign LMS, B=8, L=32 | +0.00 | [-0.07, +0.10] | 0.952 | 0.952 | no |

How to read this honestly:

- **Not distinguishable from shift-NLMS B=8:** float NLMS, B=10, B=14, B=16, L=16, L=64 and sign-sign (all Holm p >= 0.11). With 20 subjects this means no detectable difference, not proven equality. The sign-sign CI excludes differences larger than about 0.1 bpm on this data.
- **Significantly worse after Holm correction:** B=6, B=12, B=20 and sign-error LMS.
- The float reference is not clearly better than the fixed-point designs once its regulariser is tuned (`eps_reg = 0.03`, chosen on all files, which slightly favours float). With the earlier `eps_reg = 1e-3` it was worse (see CHANGELOG).
- Means are dominated by a handful of tracker lock failures, not by the filter. Over the 12 designs, TEST_S01 ranges 8.9-12.1 bpm, DATA_10 ranges 2.7-45.0 bpm, one TEST_S03 recording ranges 1.8-11.6 bpm and one TEST_S06 recording ranges 2.1-8.1 bpm (per-recording values in `results/stageA_results.mat`, `loso_all`). Prefer medians, or treat these recordings separately. Differences of about 0.1 bpm are noise.
- B = 12-20 score worse than B = 8-10 on average. Only the observation is established; an explanation (coarse rounding limits weight drift) is an untested hypothesis.
- L = 16 has a similar median but a higher mean (lock failure on DATA_10); L = 64 gives no gain.
- The worst case over the whole `mu` grid needs 16-17 signed weight bits at B = 8 (19 are implemented), so narrower weights are plausible but untested.

### 1.3 Hardware (Vivado v2026.1, xc7a35tcpg236-1, out-of-context, clock-only constraint; B=8, L=32)

Both cores were synthesised and implemented with the same script through wrappers (`rtl/*_top.v`) that leave the debug outputs unconnected.
Area and power come from the 100 ns (10 MHz) runs; timing is estimated from the 10 ns (100 MHz) runs.

| | shift-NLMS (`nlms_shift_top`) | sign-sign LMS (`nlms_sign_top`) | sign-sign vs shift |
|---|---|---|---|
| Slice LUTs | 750 (672 logic + 78 LUTRAM) | **499** (421 logic + 78 LUTRAM) | -33 % total, -37 % logic |
| Flip-flops | 896 | 868 | -3 % |
| Slices | 357 | 286 | -20 % |
| DSP48E1 / BRAM | 1 / 0 | 1 / 0 | |
| WNS at 100 MHz target | -7.62 ns | -0.73 ns | |
| Estimated Fmax = 1 / (10 ns - WNS) | ~57 MHz | ~93 MHz | |
| Cycles per sample (L = 32) | 388 | 388 | |

Timing is **estimated, post-route, out-of-context, no I/O constraints**; neither core closes timing at 100 MHz (the sign-sign core misses by 0.73 ns). Both meet the 10 MHz constraint with large slack.
Real time needs only 388 cycles x 125 Hz = 48.5 kHz. Total on-chip power is about 0.07 W for both and is dominated by static power (0.068 W), so **no power comparison is claimed**.
Reports: `vivado/reports/<top>_<period>ns/` (`util_impl.rpt`, `timing.rpt`, `power.rpt`, `drc.rpt`, `util_synth.rpt`, `timing.xdc`).

## 2. Architecture

**Front end (MATLAB, not in RTL).** fs = 125 Hz. Causal Butterworth band-pass 0.4-4 Hz (`sosfilt`). PPG channels and accelerometer axes are scaled by global constants
(`scale_ppg` = 0.0017238, `scale_acc` = 0.2785311) and rounded/saturated to B-bit signed integers with B-2 fractional bits (B = 8: Q2.6). The RTL consumes these integer samples.

**Filter (RTL).** A stacked adaptive filter over the 3 accelerometer axes x L taps, run once per PPG channel (2 channels). For channel c:
`y = floor((sum(w * x) + 2^(Fw-1)) / 2^Fw)`, `e = clip(d - y)` to the data range, then the weight update (weights saturate at Q3.16 limits):

- *shift-NLMS* (`rtl/nlms_shift_core.v`): `p = sum(x^2)` (computed once per sample, shared by both channels), `sh = max(0, floor(log2 p) - SH0)`, `SH0 = round(log2(mu * 2^Fw))`, `w += (e * x + 2^(sh-1)) >> sh` (round half up). `mu` is therefore effectively a power of two and no divider is needed.
- *sign-sign LMS* (`rtl/nlms_sign_core.v`): `w += sign(e) * sign(x) * 2^(Fw-MEXP)` with `sign(0) = 0`; here MEXP = 15, Fw = 16, so the step is 2 weight LSBs.
- *sign-error LMS* exists only in the MATLAB model (not built in RTL).

**Schedule.** One multiplier (1 DSP48) shared over all taps; `IDLE -> MAC(ch0) -> ERR(ch0) -> UPD(ch0) -> MAC(ch1) -> ERR(ch1) -> UPD(ch1) -> DONE`,
1 + 2 x (3L + 1 + 3L) + 1 = 388 cycles per sample at L = 32. Weights live in distributed RAM (78 LUTs, no BRAM). The 3L x 8-bit input history (768 flip-flops) is the largest remaining flip-flop consumer.

**Heart-rate tracker (MATLAB only, offline, non-causal).** 8 s windows, 2 s shift, 8192-point FFT with Hann window, spectra of the two PPG channels summed;
the dominant accelerometer bin and its 2nd harmonic (+-5 bins) are attenuated by 0.1; Viterbi path over 45-190 bpm with jump penalty `lam`. The first 100 filter-output samples are zeroed before tracking (same for every design).

## 3. Repository layout

```
README.md  CHANGELOG.md  LICENSE  sim_log.txt
rtl/
  nlms_shift_core.v  nlms_sign_core.v      serial cores
  nlms_shift_top.v   nlms_sign_top.v       wrappers, debug outputs unconnected (synthesis tops)
tb/
  tb_nlms_shift_core.v  tb_nlms_sign_core.v   self-checking, parameter STRESS = 0 (real data) / 1 (saturation stress)
  tb_stress2.v                                directed two-channel stress test with coverage requirements (-DSIGN for the sign core)
matlab/
  MATLAB_FINAL_MASTER.m          single design point (B=8, L=32, mu=0.01, lam=0.04); writes golden vectors for the shift core -> test_vectors/
  gen_vectors_sign_sign.m        golden vectors for the sign core -> test_vectors_sign/ (needs results/stageA_results.mat for the scale constants)
  gen_vectors_stress2.m          directed stress vectors for both cores -> test_vectors_stress2/ (no dataset, no toolbox)
  stageA_fixedpoint_sweep.m      12-design sweep with nested LOSO, paired statistics -> results/
scripts/plot_results.py          regenerates results/aae_vs_wordlength.png from the CSV
results/
  stageA_results.csv  stageA_paired.csv  aae_vs_wordlength.png
  stageA_results.mat             per-recording LOSO errors, picks, scale constants, quantisation SNR (written by the sweep)
test_vectors/                    synthetic stress vectors only (d/X/w0_stress, e/y_stress, w_stress_snapshots); real-data vectors are generated locally
test_vectors_sign/               same, for the sign core
test_vectors_stress2/            synthetic vectors for tb_stress2 (inputs + shift/ and sign/ expected outputs)
vivado/
  run_flow.tcl                   synthesis + implementation + reports for one top and one clock period
  reports/<top>_<period>ns/      reports of the runs quoted above
```

The testbenches must be run **from the repository root**: they open `test_vectors/`, `test_vectors_sign/` and `test_vectors_stress2/` by relative path.
The real-data vectors (`d_int.txt`, `X_int.txt`, `e_int_expected.txt`, `y_quant.txt`, `p_val.txt`, `shift_amount.txt`, `weight_snapshots_ch1/2.txt`) are derived from SPC 2015 recordings and are
not distributed here; `.gitignore` keeps them out of commits.

## 4. Reproducing the results (Windows / PowerShell)

Requirements: Git, Icarus Verilog >= 12 (`iverilog`, `vvp` on `PATH`), MATLAB R2019a or newer with the Signal Processing Toolbox (`butter`, `sosfilt`, `hann`; `writematrix`),
Vivado 2026.1 for the hardware step (other versions should work but give slightly different numbers), Python 3 with matplotlib for the figure.

```powershell
git clone https://github.com/atick69/nlms-ppg-fpga.git nlms-ppg-fpga
cd nlms-ppg-fpga
New-Item -ItemType Directory -Force build | Out-Null
```

### 4.1 RTL simulation without the dataset (synthetic stress tests)

The synthetic vectors are in the repository.

```powershell
iverilog -g2012 -P tb_nlms_shift_core.STRESS=1 -o build/sim_shift_stress rtl/nlms_shift_core.v tb/tb_nlms_shift_core.v
vvp build/sim_shift_stress
iverilog -g2012 -P tb_nlms_sign_core.STRESS=1 -o build/sim_sign_stress rtl/nlms_sign_core.v tb/tb_nlms_sign_core.v
vvp build/sim_sign_stress
iverilog -g2012 -o build/s2_shift rtl/nlms_shift_core.v tb/tb_stress2.v
vvp build/s2_shift
iverilog -g2012 -DSIGN -o build/s2_sign rtl/nlms_sign_core.v tb/tb_stress2.v
vvp build/s2_sign
```

Expected: the two `STRESS=1` runs print `Samples: 300   weight-clip events (RTL): 200`, `Saturated ch1 weights at end: 64` and
`SUCCESS: Hardware matched MATLAB bit-for-bit!`. The `tb_stress2` runs print `Samples 550 | wclip_cnt (RTL) 220 | weights at +max 32, at -max 32`
and `SUCCESS: matched MATLAB bit-for-bit and all coverage requirements met`. Reference output: `sim_log.txt`.

To regenerate the `tb_stress2` vectors (optional; MATLAB or Octave, no toolbox): `matlab -batch "addpath('matlab'); gen_vectors_stress2"`.

### 4.2 Dataset

Download the IEEE SPC 2015 data from the organisers' page, <https://sites.google.com/site/researchbyzhang/ieeespcup2015>, and unzip it into `dataset\` in the repository root
(any sub-folder structure; the scripts search recursively). Alternatively unzip it elsewhere and edit the single line `root = ...` at the top of each MATLAB script.
The scripts expect the `DATA_*.mat` and `TEST_*.mat` recordings (variable `sig`) with their reference files (`DATA_*_BPMtrace.mat` for training, `True_*.mat` for test; variable `BPM0`).
The dataset is not redistributed here. See section 7 for the citation.

### 4.3 Real-data golden vectors and the two real-data simulations

```powershell
matlab -batch "run('matlab/MATLAB_FINAL_MASTER.m')"       # writes test_vectors\ (also prints LOSO numbers for this single design point)
matlab -batch "run('matlab/gen_vectors_sign_sign.m')"     # writes test_vectors_sign\ (uses results\stageA_results.mat for the scales)
iverilog -g2012 -o build/sim_shift rtl/nlms_shift_core.v tb/tb_nlms_shift_core.v
vvp build/sim_shift
iverilog -g2012 -o build/sim_sign rtl/nlms_sign_core.v tb/tb_nlms_sign_core.v
vvp build/sim_sign
```

Expected for both: `Loaded 37937 samples (STRESS=0)`, `weight-clip events (RTL): 0`, `SUCCESS: Hardware matched MATLAB bit-for-bit!` (DATA_01, 37,937 samples; outputs, `y_quant`, and weights every 1000 samples plus the final weights are compared).
You can also run the scripts from the MATLAB editor; they locate the repository from their own file path.

### 4.4 Accuracy sweep (optional; overwrites `results\`)

The sweep takes roughly 10-15 minutes in the author's runs. First set `SMOKE_TEST = true` at the top of `matlab/stageA_fixedpoint_sweep.m` (2 recordings, seconds), then `false`.

```powershell
matlab -batch "run('matlab/stageA_fixedpoint_sweep.m')"
python scripts/plot_results.py
```

Expected: "Self-test passed", 12 result lines, then `results\stageA_results.csv`, `stageA_results.mat`, `stageA_paired.csv`. Running it replaces the shipped result files.

### 4.5 Vivado

From the repository root (the script resolves `rtl\` and `vivado\reports\` itself; Vivado also leaves `vivado.log`/`vivado.jou` in the current folder, which are git-ignored). Run without an open project.

```powershell
vivado -mode batch -source vivado/run_flow.tcl -tclargs nlms_shift_top 100.0
vivado -mode batch -source vivado/run_flow.tcl -tclargs nlms_sign_top  100.0
vivado -mode batch -source vivado/run_flow.tcl -tclargs nlms_shift_top 10.0
vivado -mode batch -source vivado/run_flow.tcl -tclargs nlms_sign_top  10.0
```

`100.0` = 100 ns period (10 MHz operating point: utilisation, power); `10.0` = 10 ns period (100 MHz target: Fmax estimate from WNS). This overwrites the shipped reports. Checkpoints (`*.dcp`) are written next to the reports and are git-ignored.

## 5. Verification status

| Item | Status |
|---|---|
| shift-NLMS and sign-sign RTL vs MATLAB golden vectors, DATA_01 (37,937 samples) | bit-exact (`sim_log.txt`, iverilog) |
| Saturation stress (300 samples, 200 weight-clip events, 64 saturated weights), both cores | bit-exact (`sim_log.txt`) |
| `tb_stress2` (550 samples, two channels, both saturation sides, both error clamps, cumulative `wclip_cnt`, coverage requirements), both cores | pass (`sim_log.txt`) |
| `nlms_fx` (sweep model) vs `nlms_int_core` (original integer model) | bit-exact on the first 4000 samples (self-test inside the sweep script) |
| Vivado synthesis + implementation, both cores | completed; reports in `vivado/reports/` |
| On-board test, post-implementation simulation, SAIF-based power | not done |
| Other recordings, L, or B in RTL | not done (only B = 8, L = 32 is built) |

Bit-exact agreement shows that the RTL equals the fixed-point model; it does not show that the model is accurate. That is what the LOSO sweep measures.
For the sign core the `p==0&e!=0` coverage counter in `tb_stress2` is not meaningful (the sign core has no power accumulator, the counter simply reaches 550 = all samples); the shift core covers this case (40 samples).

## 6. Limitations

- Step size, `lam` and tap count are selected inside the LOSO folds, but the data-scaling constants use all files (no labels, but the held-out subject is in the percentile), the grid ranges were widened after seeing earlier runs, and `eps_reg` of the float baseline was chosen on all files. Earlier non-nested numbers were only slightly more optimistic at B = 8 (pooled 2.10 vs nested 2.17), but much more at B = 6 and B = 20.
- The tracker is offline and non-causal; only the NLMS stage is hardware. The band-pass filter and scaling are not in RTL.
- Accuracy is modest: LOSO mean about 2.2 bpm over 22 recordings, 1.61 bpm on the 12 DATA recordings (below TROIKA's reported 2.34 bpm on the same set, above the roughly 1.3 bpm of later methods; the systems differ, see section 1.1.1). No claim of novelty is made.
- Only the 22 recordings of SPC 2015 were used; no independent dataset. Subject-level tests have n = 20.
- Sign-sign accuracy was evaluated only at B = 8, L = 32.
- Hardware numbers: one device, out-of-context (no I/O), clock-only constraint, vector-less power, one run per point. Fmax is an estimate from the WNS of a 100 MHz-target run, not a closed-timing result.

## 7. Dataset and citation

Data: IEEE Signal Processing Cup 2015, "Heart rate monitoring during physical exercise using wrist-type photoplethysmographic (PPG) signals"
(two PPG channels, 3-axis accelerometer, ECG reference, 125 Hz). The dataset is not part of this repository; follow the licence and citation request of the organisers.
Please cite:

> Z. Zhang, Z. Pi, and B. Liu, "TROIKA: A general framework for heart rate monitoring using wrist-type photoplethysmographic signals during intensive physical exercise,"
> *IEEE Transactions on Biomedical Engineering*, vol. 62, no. 2, pp. 522-531, Feb. 2015, doi: 10.1109/TBME.2014.2359372.

## 8. AI-assistance disclosure

The RTL, MATLAB code, testbenches and documentation were developed with substantial help from AI assistants (DeepSeek and Claude), including an AI-assisted review of an earlier version.
Results in this repository come from running the code (iverilog simulations, MATLAB sweeps, Vivado flows); logs and reports are included. Independent review of the RTL and the fixed-point choices is welcome.

## 9. License

Code and documentation: MIT, see `LICENSE`. The licence does not cover the SPC 2015 dataset or data derived from it.
