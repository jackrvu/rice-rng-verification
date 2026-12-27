"""Escobar et al. 2024, Supplemental Fig. 3: two tests against MATLAB rand, and a check of the averages.

A. Blind: every 8 consecutive dots of a box vs every 8-draw window of 10,000 draws, offset and
   scale free. Not told any claimed position or constant. Repeated for 200 other seeds.
B. Claimed recipe: the ten published (scale, draw-range) runs, but dot-to-draw pairing is redone
   here as the longest in-order alignment. The same recipe is scored on 200 other seeds.
C. Averages: mean of every plotted dot in each period vs the mean printed in the article's Results.
"""
import bisect, csv, json, pathlib
import numpy as np
from matlab_rng import rand, self_test
root = pathlib.Path(__file__).resolve().parents[1]
print(self_test())
box = {}
for r in csv.DictReader(open(root / "data/hydra_figS3_dots.csv")):
    box.setdefault(r["panel"], []).append(float(r["correlation_coefficient"]))
box = {k: np.array(v) for k, v in box.items()}
TOL, W, N = 1.5e-5, 8, 10000


def blind(y, u):
    w = np.lib.stride_tricks.sliding_window_view(u, W)
    wc = w - w.mean(1, keepdims=True); ss = (wc ** 2).sum(1)
    hits = []
    for i in range(len(y) - W + 1):
        yc = y[i:i + W] - y[i:i + W].mean()
        b = wc @ yc / ss
        rms = np.sqrt(np.maximum((yc ** 2).sum() - b * b * ss, 0) / W)
        k = int(np.argmin(rms))
        if rms[k] < TOL and abs(b[k]) > .01:
            hits.append((i, k, float(b[k]), float(y[i:i + W].mean() - b[k] * w[k].mean())))
    return hits


def covered(h):
    return len({i + j for i, *_ in h for j in range(W)})


RUNS = {"Pre-ec5 | tdTomato(-) vs. tdTomato(-)": [(0, .32, 2, 201)]}
for p in ("-", "+"):
    RUNS[f"Initial-ec5 | tdTomato(-) vs. tdTomato({p})"] = [(0, .25, 1152, 1230), (.1, .3, 1365, 1497)]
    RUNS[f"Post-ec5 | tdTomato(-) vs. tdTomato({p})"] = [(.7, .15, 1498, 1597), (.6, .09, 1700, 1897), (.4, .15, 1898, 1997),
                                                       (.54, .06, 1998, 2097), (.4, .16, 2098, 2197)]
RUNS["Initial-ec5 | tdTomato(+) vs. tdTomato(+)"] = [(.1, .3, 2198, 2247)]
RUNS["Post-ec5 | tdTomato(+) vs. tdTomato(+)"] = [(.5, .25, 2298, 2425)]


def align(y, u, runs):
    """Longest strictly in-order pairing of dots to draws, each pair within TOL."""
    gen = np.concatenate([a + b * u[s:e + 1] for a, b, s, e in runs])
    tails = []
    for v in y:
        for j in np.flatnonzero(np.abs(gen - v) < TOL)[::-1]:
            t = bisect.bisect_left(tails, j)
            tails[t:t + 1] = [j]
    return len(tails)


u0 = rand(N, 0)
others = [rand(N, s) for s in range(1, 201)]
out = {"blind": {}, "recipe": {}}
for k, y in box.items():
    h = blind(y, u0)
    out["blind"][k] = dict(dots=len(y), windows=len(h), dots_covered=covered(h),
                           examples=[dict(dot=i, draw=d, scale=b, offset=a) for i, d, b, a in h[:3]])
    print("A", k, f"{covered(h)} of {len(y)} dots inside blind 8-dot matches;", [(i, d, round(b, 4), round(a, 4)) for i, d, b, a in h[:2]])
fp = [sum(len(blind(y, u)) for y in box.values()) for u in others]
out["blind_other_seeds_total_windows"] = dict(max=max(fp), total=sum(fp))
print("A controls: matching windows over 200 other seeds:", sum(fp))
tot = lambda u: sum(align(y, u, RUNS[k]) for k, y in box.items())
for k, y in box.items():
    out["recipe"][k] = dict(dots=len(y), paired=align(y, u0, RUNS[k]))
    print("B", k, out["recipe"][k])
ct = [tot(u) for u in others]
out["recipe_total"], out["dots"] = tot(u0), sum(map(len, box.values()))
out["recipe_other_seeds"] = dict(mean=float(np.mean(ct)), max=max(ct))
print(f"B total {out['recipe_total']} of {out['dots']}; 200 other seeds: mean {np.mean(ct):.1f}, max {max(ct)}")
REPORTED = {"Pre-ec5": .194, "Initial-ec5": .249, "Post-ec5": .625}   # Results section, "CC = ..."
out["averages"] = {}
for t, m in REPORTED.items():
    v = np.concatenate([y for k, y in box.items() if k.startswith(t)])
    out["averages"][t] = dict(dots=len(v), mean=float(v.mean()), sem_over_dots=float(v.std(ddof=1) / len(v) ** .5),
                              reported_mean=m, equal_at_3_decimals=bool(round(float(v.mean()), 3) == m))
    print("C", t, out["averages"][t])
json.dump(out, open(root / "results/hydra.json", "w"), indent=1)
