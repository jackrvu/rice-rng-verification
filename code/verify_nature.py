"""Zhou et al. 2019 (Nature), Extended Data Fig. 2a source data vs MATLAB randn.

usage: python verify_nature.py 41586_2019_1486_MOESM4_ESM.xlsx
The file is on the article page (doi.org/10.1038/s41586-019-1486-7); it is not redistributed here.
"""
import csv, hashlib, json, pathlib, sys
import numpy as np
import openpyxl
from matlab_rng import randn, self_test
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    sys.exit(__doc__)
print(self_test())
ws = openpyxl.load_workbook(sys.argv[1], data_only=True)["Sheet1"]
T, R = np.array([r[:2] for r in ws.iter_rows(min_row=3, values_only=True)
                 if all(isinstance(v, (int, float)) for v in r[:2])], float).T
W, N = 30, 20000


def best(y, z):
    w = np.lib.stride_tricks.sliding_window_view(z, W)
    c = w - w.mean(1, keepdims=True); y = y - y.mean()
    r = c @ y / np.sqrt((c ** 2).sum(1) * (y ** 2).sum())
    k = int(np.argmax(np.abs(r)))
    return k, abs(float(r[k]))


# 1. Blind: whole resistance column in blocks of 30, offset and scale free, no positions given
z = randn(N)
blocks = [(i, *best(R[i:i + W], z)) for i in range(0, len(R) - W + 1, W)]
hit = [b for b in blocks if b[2] > .999999]
assert len({k - i for i, k, _ in hit}) == 1
off = hit[0][1] - hit[0][0]
print(f"blind: {len(hit)} of {len(blocks)} blocks match, all at one alignment; best |r| in any other block {max(b[2] for b in blocks if b not in hit):.3f}")

# 2. Exact extent, using round constants 0.05 + 0.05 * z and the file's 8-decimal rounding
i = np.arange(max(0, -off), min(len(R), N - off))
ok = i[np.abs(0.05 + 0.05 * z[i + off] - R[i]) < 5.1e-9]
s, e = int(ok.min()), int(ok.max()) + 1
assert len(ok) == e - s
print(f"exact: spreadsheet rows {s+3}-{e+2} ({e-s} values) = 0.05 + 0.05*randn, draws {s+off}-{e-1+off}, equal to 8 decimals")
print(f"rows below 37 K: {(T < 37).sum()}, of which generated: {(T[s:e] < 37).sum()}")

# 3. Temperatures of those rows, compared with other rows after adding back 263 K
other = np.r_[T[:s], T[e:]]
up = np.round(T[s:e] + 263, 6)
exact = np.isin(up, np.round(other, 6))
first = 0
while first < e - s and up[first] == round(T[first], 6):
    first += 1
rest = e - s - first
tail = bool(rest) and np.array_equal(up[first:], np.round(T[-rest:], 6))
print(f"temperatures: {exact.sum()} of {e-s} equal another row's temperature minus 263 K; first {first} copy the start of the column in order, last {rest} copy its end: {tail}")

# 4. Controls: same blind test of the generated segment on 200 other seeds
ctrl = 0
for seed in range(1, 201):
    zz = randn(N, seed)
    ctrl = max(ctrl, max(best(R[j:j + W], zz)[1] for j in range(s, e - W + 1, 192)))
print(f"controls: best |r| over 200 other seeds {ctrl:.3f}")
json.dump(dict(sha256=hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(), rows_total=len(R), first_row=s + 3, last_row=e + 2,
               n=e - s, first_draw=s + off, last_draw=e - 1 + off, below_37K=int((T < 37).sum()), temps_shifted=int(exact.sum()),
               temps_from_start=first, temps_from_end=rest if tail else None, best_r_other_seeds=ctrl),
          open(root / "results/nature.json", "w"), indent=1)

import matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 9})
f, ax = plt.subplots(1, 2, figsize=(6.6, 2.8))
m = np.ones(len(R), bool); m[s:e] = False
ax[0].plot(T[m], R[m], ".", ms=2, color="#999999", label="no match"); ax[0].plot(T[s:e], R[s:e], ".", ms=3, color="#b0312b", label="matches generator")
ax[0].set_xlabel("temperature (K)"); ax[0].set_ylabel("resistance (ohm)"); ax[0].legend(frameon=False)
x = np.arange(60); ax[1].plot(x + s + 3, R[s:s + 60], "o", mfc="none", mec="#3568a8", ms=6, label="source data"); ax[1].plot(x + s + 3, .05 + .05 * z[s + off:s + off + 60], "k+", ms=5, label="0.05 + 0.05 × randn")
ax[1].set_ylim(-.12, .3); ax[1].set_xlabel("spreadsheet row"); ax[1].legend(frameon=False, ncol=2, fontsize=7, columnspacing=1, handletextpad=.3, loc="upper center")
f.tight_layout(); f.savefig(root / "reports/figures/nature.pdf")
