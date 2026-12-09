# Changelog

## Public release (this repository)
- Removed machine-specific paths from all MATLAB scripts: one `root` line (dataset folder) per script; outputs go to
  `test_vectors/`, `test_vectors_sign/`, `test_vectors_stress2/` and `results/` of the repository, i.e. where the testbenches read them.
- `vivado/run_flow.tcl` resolves `rtl/` and `vivado/reports/` relative to the script, so it can be called from the repo root.
- Added `scripts/plot_results.py` (regenerates `results/aae_vs_wordlength.png` from the CSV).
- Vivado numbers in the README are from the wrapper (`*_top`) runs at 100 ns and 10 ns (the v1 runs with debug outputs are superseded).
- Real-data test vectors derived from the IEEE SPC 2015 recordings are not included; generate them with the MATLAB scripts.
- RTL, testbenches and `results/*.csv` are unchanged from v3.

## v3
- `lam_grid` widened to `[0.04 0.08 0.16 0.32 0.64]` (0.04 added after seeing earlier results; not nested). Fixed-point designs reproduce their v2 numbers.
- Float baseline takes `eps_reg`; `eps_reg = 0.03` (chosen on all files, not nested). Float LOSO mean/median 2.57 / 1.96 -> 2.10 / 1.67.
- `max abs weight` / `signed bits` are now the worst case over the whole mu grid.
- Results CSV/MAT, paired CSV and figure regenerated. RTL and testbenches unchanged.

## v2 (response to an AI-assisted review of v1)
- Added `tb/tb_stress2.v` + `matlab/gen_vectors_stress2.m`: directed two-channel stress test with coverage requirements (both weight-saturation sides, both error clamps, p == 0 with e != 0, e == 0 with x != 0, x == 0 with e != 0, cumulative `wclip_cnt`); the test fails if a coverage item is not hit.
- Added `rtl/nlms_shift_top.v`, `rtl/nlms_sign_top.v` (debug outputs unconnected) for a like-for-like Vivado comparison; `run_flow.tcl` takes a top name and a clock period.
- Sweep script now saves per-file errors and picks, and adds a subject-level paired comparison (bootstrap CI, sign-flip test, Holm correction).

## v1
- Bit-exact integer MATLAB model, 12-design word-length / variant / tap-count sweep with nested leave-one-subject-out evaluation, serial shift-NLMS and sign-sign LMS Verilog cores verified against MATLAB golden vectors (real data + saturation stress), first Vivado comparison (with debug outputs).
