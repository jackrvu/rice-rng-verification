"""Escobar et al.: was the 2023 preprint's Figure 3e already partly random numbers?

usage: python verify_hydra_preprint.py PREPRINT.pdf      (bioRxiv 10.1101/2023.03.19.533365v1)
Reads the dots of Figure 3e (page 22) in drawing order. Its coordinates are coarser than the journal file's, so
values are compared to 0.001. A. Blind search: 10 consecutive dots against every 10-draw window of MATLAB rand,
offset and scale free, with 10 other seeds as controls. B. The ec5 pairs against the published ones, in order.
Writes results/hydra_preprint.json.
"""
import bisect, collections, csv, json, pathlib, sys
import numpy as np
import pymupdf
from matlab_rng import rand
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    sys.exit(__doc__)
D = next(p for p in pymupdf.open(sys.argv[1]) if "tdTomato" in p.get_text() and "Critial" in p.get_text()).get_drawings()
kind = lambda x: "".join(i[0] for i in x["items"])
ax = next(x for x in D if x["type"] == "s" and kind(x) == "l" * 7 and x["rect"].x0 < 80)
yt = sorted(i[1].y for i in ax["items"] if abs(i[1].y - i[2].y) < 1e-3)                    # ticks, 1.0 at the top
B, seen = collections.defaultdict(list), set()
for x in D:
    if x["type"] == "f" and kind(x) == "cccc" and abs(x["rect"].width - 2.7) < .15:
        cx, cy, red = (x["rect"].x0 + x["rect"].x1) / 2, (x["rect"].y0 + x["rect"].y1) / 2, x["fill"][0] > .9
        if (k := (round(cx, 2), round(cy, 2), red)) not in seen:                             # each dot is drawn twice
            seen.add(k); B["pre" if cx < 220 else "initial" if cx < 360 else "post", "ec5 pairs" if red else "other pairs"].append((yt[-1] - cy) / (yt[-1] - yt[0]))
B = {k: np.array(v) for k, v in B.items()}


def blind(v, u, W=10, tol=4e-4):
    w = np.lib.stride_tricks.sliding_window_view(u, W); wc = w - w.mean(1, keepdims=True); ss = (wc ** 2).sum(1); cov, first = set(), None
    for i in range(len(v) - W + 1):
        y = v[i:i + W] - v[i:i + W].mean(); b = wc @ y / ss; r = np.sqrt(np.maximum((y ** 2).sum() - b * b * ss, 0) / W); k = int(np.argmin(r))
        if r[k] < tol and abs(b[k]) > .03:
            cov |= set(range(i, i + W)); first = first or dict(dot=i, draw=k, scale=round(float(b[k]), 3), offset=round(float(v[i:i + W].mean() - b[k] * w[k].mean()), 3))
    return len(cov), first


def in_order(y, x, tol=1e-3):
    t = []
    for q in y:
        for j in np.flatnonzero(np.abs(x - q) < tol)[::-1]:
            k = bisect.bisect_left(t, j); t[k:k + 1] = [j]
    return len(t)


S = collections.defaultdict(list)
for r in csv.DictReader(open(root / "data/hydra_figS3_dots.csv")):
    S[r["panel"]].append(float(r["correlation_coefficient"]))
out = dict(blind={}, ec5_pairs={}, means={t: float(np.concatenate([v for k, v in B.items() if k[0] == t]).mean()) for t in ("pre", "initial", "post")},
           totals={t: int(sum(len(v) for k, v in B.items() if k[0] == t)) for t in ("pre", "initial", "post")})
for k, v in B.items():
    n, f = blind(v, rand(10000)); c = max(blind(v, rand(10000, s))[0] for s in range(1, 11))
    out["blind"][" ".join(k)] = dict(dots=len(v), inside_matches=n, other_seeds_max=c, first=f); print("A.", k, out["blind"][" ".join(k)])
rng = np.random.default_rng(0)
for t, name in (("initial", "Initial-ec5"), ("post", "Post-ec5")):
    v, f = B[t, "ec5 pairs"], np.array(S[f"{name} | tdTomato(+) vs. tdTomato(+)"])
    out["ec5_pairs"][t] = dict(preprint=len(v), published=len(f), same_in_order=in_order(v, f), shuffled_max=max(in_order(v, rng.permutation(f)) for _ in range(50)))
    print("B.", t, out["ec5_pairs"][t])
print({k: out[k] for k in ("means", "totals")})
json.dump(out, open(root / "results/hydra_preprint.json", "w"), indent=1)
