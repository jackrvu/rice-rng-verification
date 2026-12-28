"""Donnarumma et al. 2021: when were Figures 10c and 10d made?

usage: python trace_rodent.py PREPRINT_V1.pdf PREPRINT_V2.pdf      (bioRxiv 10.1101/2020.03.02.967489)
1. Creation records that LaTeX kept for each part of Figure 10 in version 2.
2. The dots in version 2 against the same randn search as verify_rodent.py.
3. Daily average sparsity in version 1 (Fig. 7b) against the published Fig. 9b.
4. Horizontal dot positions in version 2 against the bars of Figs. 10a and 10b.
5. MATLAB's first two default rand values against the grid-cell setting printed in Fig. 11.
Writes results/rodent_history.json. Only the Figure 10 records are saved.
"""
import collections, csv, json, pathlib, re, sys
import numpy as np
import pymupdf
from matlab_rng import rand, randn
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 3:
    sys.exit(__doc__)
v1, v2 = (pymupdf.open(f) for f in sys.argv[1:])
text = lambda d: "\n".join(p.get_text() for p in d)
out = {"scatter_plot_in_text": {"v1": "scatter plot" in text(v1).lower(), "v2": "scatter plot" in text(v2).lower()}}

rec = []
for x in range(1, v2.xref_length()):
    m = re.search(r"/PTEX\.FileName\(([^)]*)\)/PTEX\.InfoDict (\d+)", v2.xref_object(x, compressed=True))
    if m and re.search(r"Scatter|SpeedRat067|ComplexityRat067|FIGURE10", m[1]):
        i = v2.xref_object(int(m[2]), compressed=True)
        g = lambda k: (re.search(rf"/{k}\((.*?)\)(?=/|>>)", i) or ["", ""])[1].replace("\\", "")
        rec.append(dict(file=m[1].split("/")[-1], created=g("CreationDate"), made_by=g("Creator"), source=g("Title"), converted_by=g("Producer")))
out["figure10_records"] = sorted(rec, key=lambda r: r["created"])
for r in out["figure10_records"]:
    print("1.", r)

page = next(p for p in v2 if "Figure 10. Measures" in p.get_text())
mid = lambda r: ((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)
g = page.get_drawings()
key = lambda f: tuple(round(c, 3) for c in f)
dots = [(*mid(x["rect"]), key(x["fill"])) for x in g if x["type"] == "fs" and [i[0] for i in x["items"]] == ["c"] * 4]
day = {c: i + 1 for i, (_, _, c) in enumerate(sorted((d for d in dots if 290 < d[0] < 300), key=lambda d: d[1]))}
P = collections.defaultdict(list)
for x, y, c in dots:
    if not 290 < x < 300:
        P["c" if x < 290 else "d", day[c]].append((x, y))
z = randn(20000)
w = np.lib.stride_tricks.sliding_window_view(z, 30); wc = w - w.mean(1, keepdims=True); norm = np.sqrt((wc ** 2).sum(1))
out["v2_dots"] = []
for (p, d), q in sorted(P.items()):
    y = -np.array(q)[:, 1]; y -= y.mean()
    r = wc @ y / norm / np.sqrt((y ** 2).sum()); k = int(np.argmax(np.abs(r)))
    out["v2_dots"].append(dict(panel=p, day=d, n=len(q), position=k, r=float(r[k])))
print("2. version 2:", len(out["v2_dots"]), "groups; positions", sorted({(q["panel"], q["position"]) for q in out["v2_dots"]}), "smallest r", min(q["r"] for q in out["v2_dots"]))

g1 = next(p for p in v1 if "Figure 7: Recon" in p.get_text()).get_drawings()
grid = next(sorted({round(i[1].y, 3) for i in x["items"] if abs(i[1].y - i[2].y) < 1e-3}) for x in g1 if x["type"] == "s" and abs(x["rect"].x0 - 285.43) < .1 and len(x["items"]) > 10)
bar = next(x["items"] for x in g1 if x["type"] == "s" and abs(x["rect"].x0 - 299.02) < .1 and len(x["items"]) > 10)
upper = np.array([i[1].y for i in bar[:8]]); lower = np.array([i[2].y for i in bar[:8]])
val = lambda y: .40 + (y - grid[0]) / (grid[-1] - grid[0]) * (.22 - .40)
mean = (val(upper) + val(lower)) / 2
pub = np.array([float(r["mean"]) for r in csv.DictReader(open(root / "data/rodent_fig9b_means.csv"))])
out["averages"] = dict(v1=mean.round(6).tolist(), published=pub.round(6).tolist(), largest_gap=float(np.abs(mean - pub).max()))
print("3. daily averages, version 1 against published: largest gap", out["averages"]["largest_gap"])

bars = sorted((x["rect"].x0, x["rect"].y0) for x in g if x["type"] == "s" and [i[0] for i in x["items"]] in (["qu"], ["re"]) and 15 < x["rect"].width < 25)
top = {"c": [b[1] for b in bars if b[0] < 290], "d": [b[1] for b in bars if b[0] > 290]}
out["horizontal"] = {p: float(-np.corrcoef([P[p, d][0][0] for d in range(1, 9)], top[p])[0, 1]) for p in "cd"}
print("4. horizontal position against bar height, r:", out["horizontal"])

phi = re.search(r"\((81\.\d+), (90\.\d+)\)", text(v2))
out["fig11"] = dict(printed=[float(phi[1]), float(phi[2])], matlab_default_rand_x100=(rand(2) * 100).round(4).tolist())
print("5.", out["fig11"])
json.dump(out, open(root / "results/rodent_history.json", "w"), indent=1)
