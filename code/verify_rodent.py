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
# Same day, two panels: the same centre and spread, but different noise?
C = {(c["panel"], c["day"]): c for c in out["columns"]}
err = {int(r["day"]): float(r["error_bar_half_length"]) for r in csv.DictReader(open(root / "data/rodent_fig9b_means.csv"))}
rows = []
for d in m:
    c, e = C["c", d], C["d", d]
    yc, yd = np.array(cols["c", d]), np.array(cols["d", d])
    y, z = np.r_[yc, yd], np.r_[z0[c["position"]:c["position"] + 30], z0[e["position"]:e["position"] + 30]]
    b, a = np.polyfit(z, y, 1)                                    # one centre and spread for both panels' 60 dots
    rows.append(dict(day=d, A_c=c["A"], A_d=e["A"], B_c=c["B"], B_d=e["B"], joint_fit_max_resid=float(np.abs(y - a - b * z).max()),
                     r_between_panels=float(np.corrcoef(yc, yd)[0, 1]), sorted_heights_max_gap=float(np.abs(np.sort(yc) - np.sort(yd)).max()),
                     sample_mean_c=float(yc.mean()), sample_mean_d=float(yd.mean()), fig9b_error_bar_over_B=err[d] / c["B"]))
    print("both panels", {k: (v if k == "day" else float(f"{v:.7g}")) for k, v in rows[-1].items()})
x = {}
for r in csv.DictReader(open(root / "data/rodent_fig10_dots.csv")):
    x.setdefault((r["panel"], int(r["day"])), set()).add(float(r["x_pt"]))
out["both_panels"] = dict(days=rows, max_A_gap=max(abs(r["A_c"] - r["A_d"]) for r in rows), max_B_gap=max(abs(r["B_c"] - r["B_d"]) for r in rows),
                          max_joint_resid=max(r["joint_fit_max_resid"] for r in rows), horizontal_positions_per_day=max(map(len, x.values())))
print({k: v for k, v in out["both_panels"].items() if k != "days"})
# The relationship plotted in Fig. 10c-d, on the eight daily averages of Fig. 9b and on the 240 generated dots
from scipy import stats
mean = np.array([m[d] for d in sorted(m)])
out["eight_points"] = {}
for p, name in (("c", "trial time"), ("d", "maze complexity")):
    xs = np.array([next(iter(x[p, d])) for d in sorted(m)])       # position on the page; linear in the plotted value
    r, pv = stats.pearsonr(xs, mean); rs, ps = stats.spearmanr(xs, mean); rest = [i for i in range(8) if i not in (3, 7)]
    rd, pd = stats.pearsonr(np.repeat(xs, 30), np.concatenate([cols[p, d] for d in sorted(m)]))
    out["eight_points"][name] = dict(pearson_r=float(r), pearson_p=float(pv), spearman_r=float(rs), spearman_p=float(ps), pearson_r_without_days_4_and_8=float(stats.pearsonr(xs[rest], mean[rest])[0]),
                                     dots_pearson_r=float(rd), dots_naive_p=float(pd))
    print("eight points,", name, {k: float(f"{v:.3g}") for k, v in out["eight_points"][name].items()})
json.dump(out, open(root / "results/rodent.json", "w"), indent=1)
