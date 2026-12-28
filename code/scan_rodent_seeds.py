"""Donnarumma et al. 2021: do the other figures match random numbers from other seeds or generators?

usage: python scan_rodent_seeds.py FIRST_SEED LAST_SEED ARTICLE.pdf SUPPLEMENT.pdf PREPRINT_V1.pdf PREPRINT_V2.pdf
Every plotted series of 12 or more points, in drawing order, up to eight 12-point windows per series and axis,
with exact repeats between the files dropped,
against every 12-draw window of the first 20,000 draws of: MATLAB rand and randn, NumPy RandomState randn,
NumPy default_rng random and standard_normal. (NumPy RandomState rand equals MATLAB rand for the same seed, except
seed 0.) A planted series is included as a positive control. Needs gcc. Adds to results/rodent_seed_scan.json.
"""
import collections, ctypes, json, pathlib, subprocess, sys, tempfile
import numpy as np
import pymupdf
import matlab_rng as M
here = pathlib.Path(__file__).resolve().parent
if len(sys.argv) < 4:
    sys.exit(__doc__)
lib = pathlib.Path(tempfile.mkdtemp()) / "scan.so"
subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-shared", "-fPIC", "-o", str(lib), str(here / "scan_seeds.c"), "-lm"], check=True)
C = ctypes.CDLL(str(lib))
arr = lambda t: np.ctypeslib.ndpointer(t, flags="C")
C.m_randn.argtypes = [ctypes.c_uint32, ctypes.c_int, arr(np.float64), arr(np.float64)]
C.scan.argtypes = [arr(np.float32), ctypes.c_int, arr(np.float64), ctypes.c_int, arr(np.float32), arr(np.int32)]
X = np.array(M.X, float); W, N, PER = 12, 20000, 8


def mrandn(s, n=N):
    o = np.empty(n); C.m_randn(s, n, X, o); return o


assert np.array_equal(mrandn(0), M.randn(N, 0)) and np.array_equal(mrandn(77), M.randn(N, 77))
GEN = {"MATLAB rand": lambda s: np.random.RandomState(s or 5489).random_sample(N), "MATLAB randn": mrandn,
       "NumPy RandomState randn": lambda s: np.random.RandomState(s).standard_normal(N),
       "NumPy default_rng random": lambda s: np.random.default_rng(s).random(N),
       "NumPy default_rng normal": lambda s: np.random.default_rng(s).standard_normal(N)}
kind = lambda x: "".join(i[0] for i in x["items"])
Y, tag, nseries = [], [], 0


def add(s, name):
    global nseries
    s = np.asarray(s, float); used = False
    for a in (0, 1):
        st = list(range(0, len(s) - W + 1, W))
        st = [st[i] for i in np.unique(np.linspace(0, len(st) - 1, min(PER, len(st))).astype(int))]
        for i in st:
            y = s[i:i + W, a]
            if len(np.unique(y.round(3))) >= W - 2:
                y = y - y.mean(); Y.append(y / np.sqrt((y ** 2).sum())); tag.append(name); used = True
    nseries += used


for f in sys.argv[3:]:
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
            if len(s) >= W:
                add(s, f"{pathlib.Path(f).name} page {pg}")
lo, hi = int(sys.argv[1]), int(sys.argv[2])
plant = lo + (hi - lo) // 2
add(np.c_[np.arange(24.) ** 0, 300 + 40 * GEN["NumPy default_rng normal"](plant)[5000:5024]].round(3), "planted control")
seen, keep = {}, []
for i, y in enumerate(Y):                                   # the article and preprint 2 share most figures
    k = tuple((y * np.sign(y[np.argmax(np.abs(y))])).round(2) + 0.)
    if k not in seen:
        seen[k] = 1; keep.append(i)
Y, tag = [Y[i] for i in keep], [tag[i] for i in keep]
Y = np.ascontiguousarray(np.array(Y, np.float32))
print(nseries, "series,", len(Y), "windows; seeds", lo, "to", hi, flush=True)
hits, top = collections.Counter(), {}
for g, fn in GEN.items():
    top[g] = 0.
    for s in range(lo, hi + 1):
        b, w = np.zeros(len(Y), np.float32), np.zeros(len(Y), np.int32)
        C.scan(Y, len(Y), np.ascontiguousarray(fn(s), dtype=np.float64), N, b, w)
        for i in np.flatnonzero(b > .9995):
            hits[f"{tag[i]} | {g} | seed {s}"] += 1
        rest = b[b <= .9995]; top[g] = max(top[g], float(rest.max()))
    print(g, "best r among non-matches", round(top[g], 4), flush=True)
print(dict(hits))
p = here.parent / "results/rodent_seed_scan.json"
old = json.loads(p.read_text()) if p.exists() else []
old = [o for o in old if o["seeds"] != [lo, hi]] + [dict(seeds=[lo, hi], draws=N, series=nseries, windows=len(Y), planted_seed=plant, matches=dict(hits), best_r_among_non_matches=top)]
p.write_text(json.dumps(sorted(old, key=lambda o: o["seeds"]), indent=1))
