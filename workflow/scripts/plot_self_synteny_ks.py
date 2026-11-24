#!/usr/bin/env python3
"""
Self-synteny Ks distribution (yn_ks): a) 0 < Ks <= 3, b) Ks < 1, with the
modal bin marked.

Input:  results/comparative/jcvi/halo.halo2.ks
Output: results/figures/fig_self_synteny_ks.png/.pdf
"""
import os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KS   = "results/comparative/jcvi/halo.halo2.ks"
OUT  = "results/figures"
os.makedirs(OUT, exist_ok=True)

ks = []
with open(KS) as f:
    for r in csv.DictReader(f):
        try:
            v = float(r["yn_ks"])
        except (ValueError, KeyError):
            continue
        if 0.0 < v <= 3.0:
            ks.append(v)
ks = np.array(ks)
print(f"{len(ks):,} anchor pairs with 0 <= yn_ks <= 3", flush=True)


def modal_ks(v, bins, rng, lo=0.08):
    """Center of the tallest histogram bin, ignoring the near-zero
    recent-duplicate spike (bins below `lo`)."""
    h, e = np.histogram(v, bins=bins, range=rng)
    centers = (e[:-1] + e[1:]) / 2
    h = np.where(centers >= lo, h, 0)
    i = int(np.argmax(h))
    return centers[i]


peak_full = modal_ks(ks, 100, (0.0, 3.0))
peak_zoom = modal_ks(ks[ks <= 1.0], 50, (0.0, 1.0))
print(f"modal Ks — full: {peak_full:.3f}   zoom: {peak_zoom:.3f}", flush=True)

fig, (axL, axR) = plt.subplots(1, 2, figsize=(14, 5.5))

axL.hist(ks, bins=100, range=(0, 3), color="#4C78C8", edgecolor="black", linewidth=0.3)
axL.axvline(peak_full, color="#d62728", ls="--", lw=1.5, label=f"peak Ks={peak_full:.3f}")
axL.set_xlabel("Ks (synonymous substitutions/site)")
axL.set_ylabel("Anchor pair count")
axL.set_title("a)  Self-synteny Ks distribution (0–3)", loc="left", fontweight="bold")
axL.legend(loc="upper right")
axL.spines[["top", "right"]].set_visible(False)

axR.hist(ks[ks <= 1.0], bins=50, range=(0, 1), color="#4C78C8", edgecolor="black", linewidth=0.3)
axR.axvline(peak_zoom, color="#d62728", ls="--", lw=1.5, label=f"peak Ks={peak_zoom:.3f}")
axR.set_xlabel("Ks (synonymous substitutions/site)")
axR.set_ylabel("Anchor pair count")
axR.set_title("b)  Zoomed: Ks < 1", loc="left", fontweight="bold")
axR.legend(loc="upper right")
axR.spines[["top", "right"]].set_visible(False)

fig.tight_layout()
png = os.path.join(OUT, "fig_self_synteny_ks.png")
fig.savefig(png, dpi=300, bbox_inches="tight")
fig.savefig(png.replace(".png", ".pdf"), bbox_inches="tight")
print(f"Wrote {png}", flush=True)
