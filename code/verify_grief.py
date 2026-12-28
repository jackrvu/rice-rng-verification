"""Fagundes et al. (Psychoneuroendocrinology, 2018), Table 1: do the printed spreads fit together?

usage: python verify_grief.py      (reads data/grief_table1.csv, copied from the table on PubMed Central)
The same 99 people are split twice: by grief (35/64) and by depression (46/53).
1. How many standard deviations are the same in both splits?
2. Two groups' means and SDs fix the SD of everyone together. Does it equal the printed overall SD,
   allowing for rounding of every printed number?
3. p-value for each depression comparison, using only the means and the overall SD (not the group SDs).
"""
import csv, json, math, pathlib
from scipy import stats
root = pathlib.Path(__file__).resolve().parents[1]
rows = list(csv.DictReader(open(root / "data/grief_table1.csv")))
SPLIT = dict(grief=("g", 35, 64), dep=("d", 46, 53))


def half(s):
    """half a unit in the last printed digit"""
    return .5 * 10 ** -len(s.partition(".")[2])


def overall(m1, s1, m2, s2, a, b):
    d = m1 - m2
    return math.sqrt(((a - 1) * s1 ** 2 + (b - 1) * s2 ** 2 + a * b / (a + b) * d * d) / (a + b - 1))


out = []
for r in rows:
    o = dict(variable=r["variable"], same_sd_high=r["grief_hi_sd"] == r["dep_hi_sd"], same_sd_low=r["grief_lo_sd"] == r["dep_lo_sd"])
    for s, (k, a, b) in SPLIT.items():
        t = [r[f"{s}_{c}"] for c in ("hi_mean", "hi_sd", "lo_mean", "lo_sd")]
        m1, s1, m2, s2 = map(float, t); h = [half(x) for x in t]
        d, w = abs(m1 - m2), h[0] + h[2]
        lo = overall(max(0, d - w), s1 - h[1], 0, s2 - h[3], a, b)
        hi = overall(d + w, s1 + h[1], 0, s2 + h[3], a, b)
        p = r[f"all_{k}_sd"]; P = float(p)
        o[s] = dict(implied_sd=round(overall(m1, s1, m2, s2, a, b), 3), range=[round(lo, 3), round(hi, 3)], printed_sd=P,
                    fits=lo <= P + half(p) and hi >= P - half(p))
        n = a + b; W = (n - 1) * P ** 2 - a * b / n * d * d      # within-group sum of squares from the overall SD
        o[s]["p_without_group_sds"] = round(float(2 * stats.t.sf(d / math.sqrt(W / (n - 2) * (1 / a + 1 / b)), n - 2)), 4)
        o[s]["p_printed"] = float(r[f"{s}_p"])
    out.append(o)
    print(f"{o['variable']:20s} same SDs {o['same_sd_high']!s:5} {o['same_sd_low']!s:5} | " + " | ".join(
        f"{s} {o[s]['implied_sd']:.2f} vs {o[s]['printed_sd']:.2f} {'ok ' if o[s]['fits'] else 'NO '} p {o[s]['p_without_group_sds']:.3f} (printed {o[s]['p_printed']})" for s in SPLIT))
S = dict(rows=len(out), same_sd_high=sum(o["same_sd_high"] for o in out), same_sd_low=sum(o["same_sd_low"] for o in out),
         misfit_grief=[o["variable"] for o in out if not o["grief"]["fits"]], misfit_depression=[o["variable"] for o in out if not o["dep"]["fits"]])
print(S)
json.dump(dict(summary=S, rows=out), open(root / "results/grief.json", "w"), indent=1)
