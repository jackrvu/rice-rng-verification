"""Escobar et al. 2024: where the generated dots sit, and repeated values between animals.

usage: python verify_hydra_more.py 13064_2024_194_MOESM2_ESM.pdf      (Supplemental Figure 1)
1. Supplemental Fig. 3 in drawing order: which dots come first, which follow MATLAB rand.
2. The tdTomato+ vs. tdTomato+ boxes, dot by dot against consecutive draws.
3. Supplemental Fig. 1: every pair of the 15 columns (5 animals x 3 time points), equal heights and
   heights apart by whole 1.5-point steps; the same count after random shifts is the control.
4. Tracked cells per animal and the number of possible pairs.
5. The paper's Kruskal-Wallis / Dunn-Sidak test on the plotted dots, and the printed means and SEMs.
Writes results/hydra_more.json and reports/figures/hydra_copies.pdf, hydra_ec5.pdf.
"""
import collections, csv, itertools, json, pathlib, sys
import numpy as np
import pymupdf
from scipy import stats
from scipy.optimize import linear_sum_assignment
from matlab_rng import rand
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    sys.exit(__doc__)
out = {}
S = collections.defaultdict(list)
for r in csv.DictReader(open(root / "data/hydra_figS3_dots.csv")):
    S[r["panel"]].append(float(r["correlation_coefficient"]))
S = {k: np.array(v) for k, v in S.items()}
u, TOL = rand(10000), 1.5e-5

# 1. Published scale-and-range settings (Metascience Observatory); a dot "matches" if it equals any value in its box's ranges
MM, MP, PP = "tdTomato(-) vs. tdTomato(-)", "tdTomato(-) vs. tdTomato(+)", "tdTomato(+) vs. tdTomato(+)"
RUNS = {"Pre-ec5 | " + MM: [(0, .32, 2, 201)], "Initial-ec5 | " + PP: [(.1, .3, 2198, 2247)], "Post-ec5 | " + PP: [(.5, .25, 2298, 2425)]}
for p in (MM, MP):
    RUNS["Initial-ec5 | " + p] = [(0, .25, 1152, 1230), (.1, .3, 1365, 1497)]
    RUNS["Post-ec5 | " + p] = [(.7, .15, 1498, 1597), (.6, .09, 1700, 1897), (.4, .15, 1898, 1997), (.54, .06, 1998, 2097), (.4, .16, 2098, 2197)]
first = {}
for k, y in S.items():
    gen = np.concatenate([a + b * u[s:e + 1] for a, b, s, e in RUNS[k]])
    hit = np.array([np.abs(gen - v).min() < TOL for v in y])
    st = next(i for i in range(len(y)) if hit[i] and hit[i:i + 8].mean() >= .75)       # start of the run of matches
    first[k] = dict(dots=len(y), before_first_run=st, after=len(y) - st, matches_after=int(hit[st:].sum()))
    print("1.", k, first[k])
out["order"] = first
T = {t: [k for k in S if k.startswith(t)] for t in ("Pre", "Initial", "Post")}
out["parts"] = {}
for t, ks in T.items():
    a = np.concatenate([S[k][:first[k]["before_first_run"]] for k in ks]); b = np.concatenate([S[k][first[k]["before_first_run"]:] for k in ks]); c = np.r_[a, b]
    out["parts"][t] = dict(first_part=len(a), mean_first=float(a.mean()), added=len(b), mean_added=float(b.mean()), mean_all=float(c.mean()), sem_all=float(c.std(ddof=1) / len(c) ** .5))
    print("  ", t, out["parts"][t])

# 2.
out["ec5_pairs"] = {}
for t, a, b, s in (("Initial-ec5", .1, .3, 2198), ("Post-ec5", .5, .25, 2298)):
    y = S[f"{t} | {PP}"]; g = a + b * u[s:s + len(y)]; d = y - g; e = np.abs(d) > TOL
    out["ec5_pairs"][t] = dict(dots=len(y), draws=[s, s + len(y) - 1], equal=int((~e).sum()), different=int(e.sum()), all_higher=bool((d[e] > 0).all()), differences=d[e].round(4).tolist(),
                               two_decimal_differences=int((np.abs(d[e] - d[e].round(2)) < TOL).sum()))
    print("2.", t, out["ec5_pairs"][t])

# 3.
p = pymupdf.open(sys.argv[1])[0]; D = p.get_drawings()
kind = lambda x: "".join(i[0] for i in x["items"]); blue = lambda c: bool(c) and c[2] > .7 and c[0] < .1
ty = sorted(x["rect"].y0 for x in D if x["type"] == "s" and kind(x) == "l" and x["rect"].height < .01 and .9 < x["rect"].width < 1.3 and blue(x["color"]) and x["rect"].x0 > 380)
AX = [ty[i:i + 3] for i in range(0, 15, 3)]                       # y of 1, 0.5 and 0 for each animal
NAMES = ("pre", "initial", "post"); P = collections.defaultdict(list)
for x in D:
    if x["type"] == "f" and kind(x) == "cccc" and abs(x["rect"].width - 7.5) < .2:
        cx, cy = (x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2
        h = int(np.argmin([abs(np.mean(a) - cy) for a in AX]))
        P[h + 1, NAMES[int(np.argmin([abs(cx - q) for q in (292, 337, 382)]))]].append((cx, AX[h][2] - cy))
P = {k: np.array(v) for k, v in sorted(P.items())}; unit = AX[0][2] - AX[0][0]
out["dots_per_column"] = {f"{h} {t}": len(v) for (h, t), v in P.items()}
out["sideways_offsets_whole_steps"] = [int(sum((np.abs((v[:, 0] - np.sort(v[:, 0])[len(v) // 2]) / 1.5 - np.round((v[:, 0] - np.sort(v[:, 0])[len(v) // 2]) / 1.5)) < .004).sum() for v in P.values())), sum(map(len, P.values()))]


def pair(a, b, most=4):
    d = b[None] - a[:, None]; k = np.round(d / 1.5); ok = (np.abs(d - 1.5 * k) < .004) & (np.abs(k) <= most)
    c = np.where(ok, np.abs(k), 1000.); i, j = linear_sum_assignment(c)
    return [(m, n, int(k[m, n])) for m, n in zip(i, j) if c[m, n] < 1000]


rng = np.random.default_rng(0); out["column_pairs"] = []
for a, b in itertools.combinations(P, 2):
    q = pair(P[a][:, 1], P[b][:, 1]); null = [len(pair(P[a][:, 1] + rng.uniform(.02, 1.48), P[b][:, 1])) for _ in range(100)]
    out["column_pairs"].append(dict(a=f"Hydra {a[0]} {a[1]}", b=f"Hydra {b[0]} {b[1]}", dots=[len(P[a]), len(P[b])], paired=len(q), steps={str(k): v for k, v in sorted(collections.Counter(s for *_, s in q).items())}, control_max=max(null)))
out["column_pairs"].sort(key=lambda r: -r["paired"])
print("3. sideways offsets that are whole 1.5-point steps:", out["sideways_offsets_whole_steps"], " one step =", round(1.5 / unit, 4), "in correlation")
for r in out["column_pairs"][:8]:
    print("  ", r)

# 4.
Z = 6; q = p.get_pixmap(matrix=pymupdf.Matrix(Z, Z)); im = np.frombuffer(q.samples, np.uint8).reshape(q.h, q.w, 3).astype(int)
cells = []
for a, top in zip(AX, (25, 15, 15, 20, 15)):                      # printed top of each bar chart's axis
    per = (a[2] - a[0]) * 1.1 / top; row = []                     # the box is 1.1 correlation units tall
    for x in (499.5, 519.7, 540):
        c = im[:, int(x * Z)]; y = int((a[2] - 2) * Z); n = {}
        for name, test in (("neg", lambda v: abs(v - 115).max() < 12), ("pos", lambda v: v[0] > 240 and v[1] < 30 and v[2] > 240)):
            y0 = y
            while test(c[y]) or test(c[y - 2]) or test(c[y - 4]):
                y -= 1
            n[name] = (y0 - y) / Z + (2 if name == "neg" else 0)
        row.append([int(round(v / per)) for v in n.values()])
    cells.append(row)
tot = [[sum(cells[h][t]) for h in range(5)] for t in range(3)]
out["tracked_cells"] = dict(negative_positive=cells, totals=[sum(t) for t in tot], possible_pairs=[sum(n * (n - 1) // 2 for n in t) for t in tot], plotted=[sum(len(S[k]) for k in ks) for ks in T.values()])
print("4.", out["tracked_cells"])

# 5.
g = {"pre": S["Pre-ec5 | " + MM], "initial, other": np.r_[S["Initial-ec5 | " + MM], S["Initial-ec5 | " + MP]], "initial, ++": S["Initial-ec5 | " + PP],
     "post, other": np.r_[S["Post-ec5 | " + MM], S["Post-ec5 | " + MP]], "post, ++": S["Post-ec5 | " + PP]}
r = stats.rankdata(np.concatenate(list(g.values()))); N = len(r); i = 0; R = {}
for k, v in g.items():
    R[k] = (r[i:i + len(v)].mean(), len(v)); i += len(v)
out["dunn_sidak"] = {}
for a, b in itertools.combinations(g, 2):
    z = (R[a][0] - R[b][0]) / (N * (N + 1) / 12 * (1 / R[a][1] + 1 / R[b][1])) ** .5
    out["dunn_sidak"][f"{a} | {b}"] = float(1 - (1 - 2 * stats.norm.sf(abs(z))) ** 10)
print("5.", {k: float(f"{v:.2g}") for k, v in out["dunn_sidak"].items()})
print("   SEM of all dots:", [round(v["sem_all"], 5) for v in out["parts"].values()], " printed: 0.07, 0.07, 0.04")
json.dump(out, open(root / "results/hydra_more.json", "w"), indent=1)

plt.rcParams.update({"font.family": "serif", "font.size": 8.5})
fig, ax = plt.subplots(1, 3, figsize=(6.7, 2.55), sharey=True)
for x, (a, b) in zip(ax, (((4, "pre"), (5, "initial")), ((2, "pre"), (5, "pre")), ((4, "initial"), (5, "post")))):
    A, B = P[a][:, 1] / unit, P[b][:, 1] / unit
    for m, n, s in pair(P[a][:, 1], P[b][:, 1]):
        x.plot([0, 1], [A[m], B[n]], color="#b3261e" if s else "#9db7d5", lw=.8, zorder=1)
    x.scatter(0 * A, A, s=13, color="#1f5fa8", zorder=2, lw=0); x.scatter(0 * B + 1, B, s=13, color="#1f5fa8", zorder=2, lw=0)
    x.set_xticks([0, 1], [f"Hydra {a[0]}\n{a[1]}-ec5", f"Hydra {b[0]}\n{b[1]}-ec5"]); x.set_xlim(-.35, 1.35)
    x.spines[["top", "right"]].set_visible(False)
ax[0].set_ylabel("correlation"); fig.tight_layout(); fig.savefig(root / "reports/figures/hydra_copies.pdf")

y = S["Initial-ec5 | " + PP]; g = .1 + .3 * u[2198:2248]; e = np.abs(y - g) > TOL; n = np.arange(1, 51)
fig, x = plt.subplots(figsize=(6.7, 2.2))
x.vlines(n[e], g[e], y[e], color="#b3261e", lw=1); x.scatter(n, g, marker="+", s=26, color="black", lw=.9, zorder=3, label="random number")
x.scatter(n[~e], y[~e], s=30, facecolors="none", edgecolors="#1f5fa8", lw=.9, label="plotted, equal"); x.scatter(n[e], y[e], s=30, facecolors="none", edgecolors="#b3261e", lw=1.1, label="plotted, higher")
for a, b, c in zip(n[e], y[e], (y - g)[e]):
    x.annotate(f"+{c:.2f}", (a, b), xytext=(4, 2), textcoords="offset points", fontsize=7.5, color="#b3261e")
x.set_xlabel("order in the file"); x.set_ylabel("correlation"); x.set_ylim(0, .95); x.legend(frameon=False, ncol=3, loc="upper left", fontsize=7.5, handletextpad=.2)
x.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(root / "reports/figures/hydra_ec5.pdf")
