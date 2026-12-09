#!/usr/bin/env python3
"""Plot LOSO mean AAE vs data word length (shift-NLMS, L=32) from results/stageA_results.csv.

Usage (from the repo root):  python scripts/plot_results.py [--csv results/stageA_results.csv] [--out results/aae_vs_wordlength.png]
Needs: matplotlib. The sweep script (matlab/stageA_fixedpoint_sweep.m) does not write this figure itself.
"""
import argparse, csv, re
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

repo = Path(__file__).resolve().parent.parent
ap = argparse.ArgumentParser()
ap.add_argument("--csv", default=str(repo / "results" / "stageA_results.csv"))
ap.add_argument("--out", default=str(repo / "results" / "aae_vs_wordlength.png"))
a = ap.parse_args()

rows = list(csv.DictReader(open(a.csv, newline="")))
shift, flt = [], None
for r in rows:
    m = re.fullmatch(r"nlms_shift L=32 B=(\d+)", r["name"])
    if m:
        shift.append((int(m.group(1)), float(r["loso_mean"])))
    elif r["name"].startswith("float"):
        flt = float(r["loso_mean"])
shift.sort()
if not shift or flt is None:
    raise SystemExit("expected 'nlms_shift L=32 B=<n>' rows and a 'float' row in " + a.csv)

fig, ax = plt.subplots(figsize=(6, 4), dpi=150)
ax.plot([b for b, _ in shift], [v for _, v in shift], "o-", lw=1.5, label="shift-NLMS, L=32")
ax.axhline(flt, color="k", ls="--", label="float NLMS (eps_reg=0.03)")
ax.set_xlabel("data word length B (bits)")
ax.set_ylabel("LOSO mean AAE (bpm)")
ax.set_title("LOSO mean AAE vs word length")
ax.grid(alpha=0.3)
ax.legend()
fig.tight_layout()
fig.savefig(a.out)
print("wrote", a.out)
