"""Donnarumma et al. 2021: checks beyond the Figure 10 dots.

usage: python check_rodent_rest.py ARTICLE.pdf SUPPLEMENT.pdf [more PDFs to scan]
1. Figure 12: can the plotted means and standard errors give the reported F[1,78] = 4.197?
2. Figure 10a against the trial-by-trial times in Supplementary Figure S3.
3. Every plotted series in each PDF against MATLAB's default rand and randn (a few minutes).
Writes results/rodent_other_checks.json.
"""
import collections, json, pathlib, re, sys
import numpy as np
import pymupdf
from scipy.stats import f as Fdist
from matlab_rng import rand, randn
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) < 3:
    sys.exit(__doc__)
art, sup = pymupdf.open(sys.argv[1]), pymupdf.open(sys.argv[2])
kind = lambda x: "".join(i[0] for i in x["items"])
out = {}

# 1. Fig. 12: axis runs 0.25 to 0.30; the error-bar path holds both bars
p = next(p for p in art if "Mean and standard error of coefficient" in p.get_text())
D = [x for x in p.get_drawings() if x["rect"].y1 < 200]
ax = next(x["rect"] for x in D if x["type"] == "s" and x["rect"].width > 190 and x["rect"].height > 100)
bars = sorted({(round(x["rect"].x0, 1), x["rect"].y0) for x in D if kind(x) == "re" and 30 < x["rect"].width < 50 and x["type"] in ("s", "fs")})
val = lambda y: .25 + (ax.y1 - y) / ax.height * .05
err = next(x["items"] for x in D if x["type"] == "s" and 90 < x["rect"].width < 110 and x["rect"].height > 90)
S = [(i[1], i[2]) for i in err if abs(i[1].x - i[2].x) < 1e-3 and abs(i[1].y - i[2].y) > 5]
m, se = [val(b[1]) for b in bars], []
for b in bars:
    ys = [q.y for a, c in S if b[0] < a.x < b[0] + 45 for q in (a, c)]
    se.append((max(ys) - min(ys)) / ax.height * .05 / 2)
def F(n1, N=80):
    n2 = N - n1
    pooled = ((n1 - 1) * n1 * se[0] ** 2 + (n2 - 1) * n2 * se[1] ** 2) / (N - 2)
    return (m[1] - m[0]) ** 2 / (pooled * (1 / n1 + 1 / n2))
best = max(F(n) for n in range(2, 79))
out["figure12"] = dict(means=m, standard_errors=se, reported_F=4.197, reported_p=float(Fdist.sf(4.197, 1, 78)), F_equal_groups=F(40),
                       largest_F_any_split_of_80=best, p_at_largest_F=float(Fdist.sf(best, 1, 78)), F_needed_for_p_05=float(Fdist.isf(.05, 1, 78)),
                       tests_with_p_in_article=len(re.findall(r"F\s*\[1,\s*78\]", " ".join(q.get_text() for q in art).replace("\u200a", " "))))
print("1.", out["figure12"])

# 2. Fig. S3 bar heights, one per trial; top axis label of each day read from the page
p = next(p for p in sup if "Time required for completing a trial" in p.get_text())
D = p.get_drawings()
H = {round(x["rect"].y1, 1): x["rect"].height for x in D if x["type"] == "s" and x["rect"].width > 300 and x["rect"].height > 50}
B = collections.defaultdict(list)
for x in D:
    if x["type"] == "s" and kind(x) in ("re", "qu") and .01 < x["rect"].height and x["rect"].width < 20:
        B[round(x["rect"].y1, 1)].append(x["rect"].height)
TOP = [90, 90, 140, 300, 160, 80, 70, 140]
q = next(q for q in art if "Measures of task demands" in q.get_text())
g = [x for x in q.get_drawings() if x["rect"].x1 < 345 and x["rect"].y1 < 215 and x["type"] == "s"]
box = max((x["rect"] for x in g if set(kind(x)) == {"l"}), key=lambda r: r.width * r.height)      # axis runs 0 to 60 s
rep = [(box.y1 - r[1].y0) / box.height * 60 for r in next(x["items"] for x in g if kind(x) == "re" * 8)]
out["trial_times"] = []
for d, (y, h) in enumerate(sorted(B.items())):
    t = np.array(h) / H[y] * TOP[d]
    out["trial_times"].append(dict(day=d + 1, trials=len(t), mean_S3=float(t.mean()), median_S3=float(np.median(t)), reported_10a=rep[d]))
    print("2.", {k: v if isinstance(v, int) else round(v, 1) for k, v in out["trial_times"][-1].items()})

# 3. scan
W, N = 12, 60000
U = {}
for k, z in dict(rand=rand(N), randn=randn(N)).items():
    w = np.lib.stride_tricks.sliding_window_view(z, W); w = w - w.mean(1, keepdims=True)
    U[k] = (w / np.sqrt((w ** 2).sum(1))[:, None]).astype(np.float32)
out["scan"] = {}
for f in sys.argv[1:]:
    n, best, hits = 0, 0., collections.Counter()
    for pg, page in enumerate(pymupdf.open(f), 1):
        G = collections.defaultdict(list)
        for j, x in enumerate(page.get_drawings()):
            r, t = x["rect"], kind(x)
            if max(r.width, r.height) < 14 and len(t) <= 12:
                G[x["type"], t, round(r.width, 1), round(r.height, 1), str(x.get("fill")), str(x.get("color"))].append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
            elif len(t) >= W and set(t) == {"l"}:
                G["line", j] = [(i[1].x, i[1].y) for i in x["items"]]
            if x["type"] == "s" and t in ("re", "qu") and r.height > 1:
                G["bars"].append((r.x0, r.y0))
        for s in G.values():
            s = np.array(s)
            for a in (0, 1):
                for i in range(0, min(len(s) - W + 1, 3000), W // 2):
                    y = s[i:i + W, a]
                    if len(np.unique(y.round(3))) < W - 2:
                        continue
                    y = y - y.mean(); y = (y / np.sqrt((y ** 2).sum())).astype(np.float32); n += 1
                    c = max((float(np.abs(M @ y).max()), k) for k, M in U.items())
                    if c[0] > .9995:
                        hits[f"page {pg}, {c[1]}, {'xy'[a]}"] += 1
                    else:
                        best = max(best, c[0])
    out["scan"][pathlib.Path(f).name] = dict(windows=n, matches=dict(hits), best_r_among_non_matches=best)
    print("3.", pathlib.Path(f).name, out["scan"][pathlib.Path(f).name], flush=True)
json.dump(out, open(root / "results/rodent_other_checks.json", "w"), indent=1)
