import csv, json, pathlib
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matlab_rng import rand, randn
root = pathlib.Path(__file__).resolve().parents[1]
plt.rcParams.update({"font.family": "serif", "font.size": 9})
R = [r for r in csv.DictReader(open(root/"data/rodent_fig10_dots.csv"))]
fit = {(c["panel"], c["day"]): c for c in json.load(open(root/"results/rodent.json"))["columns"]}
z = randn(5000)
f, ax = plt.subplots(1, 2, figsize=(6.6, 3), sharey=True)
for a, p in zip(ax, "cd"):
    for d in range(1, 9):
        y = [float(r["y_value"]) for r in R if r["panel"] == p and int(r["day"]) == d]; c = fit[p, d]
        a.plot([d]*30, y, "o", mfc="none", mec="#3568a8", ms=6, label="read from figure" if d == 1 else None)
        a.plot([d]*30, c["A"]+c["B"]*z[c["position"]:c["position"]+30], "k+", ms=4, label="generated" if d == 1 else None)
    a.set_title(f"Fig. 10{p}: draws {c['position']}-{c['position']+29}"); a.set_xlabel("day")
ax[0].set_ylabel("coefficient sparsity"); ax[0].legend(frameon=False); f.tight_layout(); f.savefig(root/"reports/figures/rodent.pdf")
H = [float(r["correlation_coefficient"]) for r in csv.DictReader(open(root/"data/hydra_figS3_dots.csv")) if r["panel"].startswith("Pre")]
u = rand(400); f, ax = plt.subplots(1, 1, figsize=(6.6, 2.7))
x = np.arange(101, 161); ax.plot(x, H[101:161], "o", mfc="none", mec="#3568a8", ms=6, label="read from figure")
ax.plot(x, .32*u[2:62], "k+", ms=5, label="0.32 × rand, draws 2 onward")
ax.set_xlabel("dot number, Pre-ec5 box"); ax.set_ylabel("correlation coefficient"); ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(.5, 1.2), ncol=2)
f.tight_layout(); f.savefig(root/"reports/figures/hydra.pdf")
