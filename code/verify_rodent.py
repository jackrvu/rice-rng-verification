"""Donnarumma et al. 2021, Fig. 10c-d: blind search of the 16 dot columns against MATLAB randn.

The search is not told the claimed positions. Each column (30 dots) is compared, up to an
offset and scale, with every 30-draw window of the first 20,000 draws; 200 other seeds are controls.
"""
import csv, json, pathlib
import numpy as np
from matlab_rng import randn, self_test
root = pathlib.Path(__file__).resolve().parents[1]
print(self_test())
cols = {}
for r in csv.DictReader(open(root / "data/rodent_fig10_dots.csv")):
    cols.setdefault((r["panel"], int(r["day"])), []).append(float(r["y_value"]))
N = 20000


def best(y, z):
    w = np.lib.stride_tricks.sliding_window_view(z, len(y))
    wc = w - w.mean(1, keepdims=True)
    yc = np.array(y) - np.mean(y)
    r = wc @ yc / np.sqrt((wc ** 2).sum(1) * (yc ** 2).sum())
    k = int(np.argmax(np.abs(r)))
    return k, float(r[k])


z0 = randn(N, 0)
ctrl = [randn(N, s) for s in range(1, 201)]
out = {"columns": []}
total = 0
for (p, d), y in sorted(cols.items()):
    y = np.array(y)
    k, r = best(y, z0)
    B, A = np.polyfit(z0[k:k + 30], y, 1)
    res = np.abs(y - A - B * z0[k:k + 30])
    c = max(abs(best(y, z)[1]) for z in ctrl)
    total += int((res < 1e-5).sum())
    out["columns"].append(dict(panel=p, day=d, n=len(y), position=k, r=r, A=A, B=B, max_resid=float(res.max()),
                               dots_reproduced=int((res < 1e-5).sum()), best_abs_r_200_other_seeds=c))
    print(f"panel {p} day {d}: draws {k}-{k+29} r={r:.9f} A={A:.6f} B={B:.6f} max resid {res.max():.1e} | best |r| over 200 other seeds {c:.3f}")
out["reproduced"], out["dots"] = total, sum(len(v) for v in cols.values())
print(f"{total} of {out['dots']} dots reproduced within 1e-5")
# The fitted centres against the paper's own daily means, read from Fig. 9b
m = {int(r["day"]): float(r["mean"]) for r in csv.DictReader(open(root / "data/rodent_fig9b_means.csv"))}
A = {c["day"]: c["A"] for c in out["columns"] if c["panel"] == "c"}
gap = [A[d] - m[d] for d in m]
out["fig9b"] = dict(correlation=float(np.corrcoef(list(m.values()), [A[d] for d in m])[0, 1]), gap_min=min(gap), gap_max=max(gap))
print("daily centres vs Fig. 9b means:", out["fig9b"])
json.dump(out, open(root / "results/rodent.json", "w"), indent=1)
