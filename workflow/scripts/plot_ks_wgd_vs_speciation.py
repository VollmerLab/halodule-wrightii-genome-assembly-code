#!/usr/bin/env python3
"""
Self-synteny (WGD) and H. wrightii-C. nodosa (speciation) Ks distributions
(yn_ks, 0 < Ks <= 3). The speciation peak and the 35 Mya split time give a
synonymous substitution rate (rate = Ks_split / 2T), which dates the WGD peak
(age = Ks_WGD / 2 rate).

Inputs: results/comparative/jcvi/halo.halo2.ks, halo_cymo.ks
Output: results/figures/fig_ks_wgd_vs_speciation.png/.pdf
"""
import sys, csv, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

wgd_ks, spec_ks = "results/comparative/jcvi/halo.halo2.ks", "results/comparative/jcvi/halo_cymo.ks"
SPLIT = 35.0   # H. wrightii-C. nodosa divergence (Mya, TimeTree)
out = "results/figures/fig_ks_wgd_vs_speciation.png"
os.makedirs("results/figures", exist_ok=True)


def load(f):
    v = []
    for r in csv.DictReader(open(f)):
        try:
            x = float(r["yn_ks"])
        except (ValueError, KeyError):
            continue
        if 0 < x <= 3:
            v.append(x)
    return np.array(v)


def peak(v, lo=0.05, hi=2.0, bw=0.025):
    h, e = np.histogram(v, bins=int((hi - lo) / bw), range=(lo, hi))
    i = int(np.argmax(h))
    return (e[i] + e[i + 1]) / 2


wgd, spec = load(wgd_ks), load(spec_ks)
pw, ps = peak(wgd), peak(spec)
rate = ps / (2 * SPLIT * 1e6)
age = pw / (2 * rate) / 1e6
print(f"WGD peak Ks={pw:.3f}  speciation peak Ks={ps:.3f}")
print(f"rate={rate*1e9:.2f}e-9/site/yr  WGD age={age:.1f} Mya (split={SPLIT} Mya)")

fig, ax = plt.subplots(figsize=(9, 5))
bins = np.arange(0, 2.0, 0.03)
ax.hist(wgd, bins=bins, density=True, color="#E63946", alpha=0.55,
        label=f"WGD — H. wrightii self-synteny (peak Ks≈{pw:.2f})")
ax.hist(spec, bins=bins, density=True, color="#457B9D", alpha=0.55,
        label=f"Speciation — H. wrightii × C. nodosa (peak Ks≈{ps:.2f})")
ax.axvline(pw, color="#E63946", ls="--", lw=1.5)
ax.axvline(ps, color="#457B9D", ls="--", lw=1.5)
ax.set_xlabel("Ks (synonymous substitutions/site)")
ax.set_ylabel("Density")
ax.set_xlim(0, 2)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(out, dpi=300, bbox_inches="tight")
fig.savefig(out.replace(".png", ".pdf"), bbox_inches="tight")
print(f"Wrote {out}")
