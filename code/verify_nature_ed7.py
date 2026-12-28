"""Zhou et al. 2019 (Nature), Extended Data Fig. 7 source data: duplicate sheets, scatter, generator search.

usage: python verify_nature_ed7.py 41586_2019_1486_MOESM8_ESM.xlsx
1. Which pairs of sheets hold identical (frequency, noise) rows?
2. Point-to-point scatter of each spectrum, 50-290 kHz, against averaging time.
3. Does the scatter match any run of MATLAB rand/randn (seeds 0-3, first 60,000 draws)?
   Sensitivity: a planted 2% randn term must be found.
"""
import hashlib, json, pathlib, sys, warnings
import numpy as np
import openpyxl
from matlab_rng import rand, randn, self_test
warnings.simplefilter("ignore")
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 2:
    sys.exit(__doc__)
print(self_test())
S = {}
for ws in openpyxl.load_workbook(sys.argv[1], data_only=True):
    S[ws["A1"].value] = np.array([r[:2] for r in ws.iter_rows(min_row=3, values_only=True) if isinstance(r[0], (int, float))], float)
K = list(S)
same = [(a, b, len(S[a])) for i, a in enumerate(K) for b in K[i + 1:] if np.array_equal(S[a], S[b])]
print("identical sheets:", same)


def scatter(y, w=25):
    """value over a local quadratic fit, minus 1"""
    P = np.linalg.pinv(np.vander(np.arange(-w, w + 1), 3))[2]
    return (y / np.convolve(y, P[::-1], "same") - 1)[500:2900]


mad = lambda x: float(1.4826 * np.median(np.abs(x - np.median(x))))
spread = {k: mad(scatter(v[:, 1])) for k, v in S.items()}
for k, v in spread.items():
    t = float(k.split("_")[1][:-1]); print(f"{k}: scatter {v:.4f}, times sqrt(seconds) {v * t ** .5:.3f}")


def best(x, z):
    n, L = len(x), 2 ** 17
    x = x - np.median(x); x[np.abs(x) > 4 * mad(x)] = 0   # drop interference spikes
    x = (x - x.mean()) / x.std()
    c = np.fft.irfft(np.fft.rfft(z, L) * np.conj(np.fft.rfft(x, L)), L)[:len(z) - n + 1]
    s, q = np.cumsum(np.r_[0, z]), np.cumsum(np.r_[0, z * z])
    m = (s[n:] - s[:-n]) / n
    return float(np.abs(c / (n * np.sqrt((q[n:] - q[:-n]) / n - m * m))).max())


G = [f(60000, s) for f in (rand, randn) for s in range(4)]
found = {k: max(best(scatter(v[:, 1]), z) for z in G) for k, v in S.items()}
planted = {k: best(scatter(v[:, 1] * (1 + .02 * G[4][10000:10000 + len(v)])), G[4]) for k, v in S.items()}
print("largest |r| with any generator run:", {k: round(v, 3) for k, v in found.items()}, "\nafter planting a 2% randn term:", {k: round(v, 3) for k, v in planted.items()})
json.dump(dict(sha256=hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest(), identical_sheets=same, scatter=spread,
               largest_r=found, planted_2pct_r=planted), open(root / "results/nature_ed7.json", "w"), indent=1)
