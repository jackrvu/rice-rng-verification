"""Repeated photographs in four papers: register every pair of panels, count agreeing features, correlate the flagged pairs.

usage: python verify_images.py DIR     (DIR holds the four supplementary/article PDFs named in FILES)
Panels are compared across the listed groups. Features: SIFT, ratio test 0.75, one rotation+scale+shift (RANSAC, 3 px).
r: grey-level correlation over the overlap after that alignment. Aligning unrelated panels gives few agreeing features.
"""
import json, pathlib, sys
import cv2
import numpy as np
import pymupdf
root = pathlib.Path(__file__).resolve().parents[1]
FILES = dict(battery="sciadv.adh5131_sm.pdf", membranes="41467_2025_63639_MOESM1_ESM.pdf", plasmonic="11671_2016_1524_MOESM1_ESM.pdf", yttria="PMC11939067.1.pdf")
sift = cv2.SIFT_create(4000)


def grey(doc, x):
    p = pymupdf.Pixmap(pymupdf.csGRAY, pymupdf.Pixmap(doc, x))
    return np.frombuffer(p.samples, np.uint8).reshape(p.h, p.stride)[:, ::p.n][:, :p.w].copy()


def cut(im, x0, x1, y0, y1):
    h, w = im.shape
    return im[int(y0 * h):int(y1 * h), int(x0 * w):int(x1 * w)]


def battery(d):      # Figs. S5 (page 28) and S28 (page 50); labels and scale bars along the bottom left out
    a, b = grey(d, d[27].get_images()[0][0]), grey(d, d[49].get_images()[0][0])
    return [{"S5 A": cut(a, .103, .485, .10, .39), "S5 B": cut(a, .586, .967, .10, .39), "S5 C": cut(a, .09, .376, .515, .73)},
            {"S28 A": cut(b, .058, .328, .087, .34), "S28 B": cut(b, .394, .665, .087, .34), "S28 C": cut(b, .728, .985, .087, .34), "S28 D": cut(b, .063, .328, .46, .67)}]


def membranes(d):    # Fig. S7 (page 8), 18 surface images; instrument bar at the bottom left out
    names = dict(zip("abcdefghijklmnopqr", [f"e-TFX {i}" for i in range(1, 13)] + [f"i-TFX {i}" for i in range(1, 7)]))
    pos = sorted(((r.y0, r.x0, i[0]) for i in d[7].get_images() for r in d[7].get_image_rects(i[0])))
    rows = [sorted(pos[i:i + 3], key=lambda t: t[1]) for i in range(0, 18, 3)]
    P = {f"({k}) {names[k]}": cut(grey(d, t[2]), 0, 1, 0, .91) for k, t in zip(names, sum(rows, []))}
    return [P, P]


def plasmonic(d):    # Figs. S2A (page 3) and S2C (page 5): 4 cells x 3 magnifications; scale bars left out
    out = []
    for p, n in ((2, "S2A"), (4, "S2C")):
        im = grey(d, d[p].get_images()[0][0])
        out.append({f"{n} cell {r + 1} view {c + 1}": cut(im, x, x + .285, y, y + .185) for r, y in enumerate((.045, .292, .535, .778)) for c, x in enumerate((.066, .377, .690))})
    return out


def yttria(d):       # Fig. 5 C and D (page 6): 2 x 2 tissue sections; labels left out
    out = []
    for x, n in zip([i[0] for i in d[5].get_images()], "CD"):
        im = grey(d, x)
        out.append({f"5{n} {t}": cut(im, a, a + .47, b, b + .36) for t, a, b in (("control", .01, .01), ("pYSM", .51, .01), ("radiation", .01, .51), ("pYSM + radiation", .51, .51))})
    return out


def match(a, b):
    s = 2 if max(a.shape + b.shape) < 700 else 1
    a, b = (cv2.resize(i, None, fx=s, fy=s, interpolation=cv2.INTER_CUBIC) for i in (a, b))
    (k1, d1), (k2, d2) = sift.detectAndCompute(a, None), sift.detectAndCompute(b, None)
    if d1 is None or d2 is None or min(len(k1), len(k2)) < 10:
        return 0, 0., 0., 0.
    g = [m for m, n in cv2.BFMatcher().knnMatch(d1, d2, k=2) if m.distance < .75 * n.distance]
    if len(g) < 5:
        return 0, 0., 0., 0.
    T, ok = cv2.estimateAffinePartial2D(np.float32([k1[m.queryIdx].pt for m in g]), np.float32([k2[m.trainIdx].pt for m in g]), ransacReprojThreshold=3)
    if T is None:
        return 0, 0., 0., 0.
    size = b.shape[::-1]
    A, M = cv2.warpAffine(a, T, size), cv2.warpAffine(np.full(a.shape, 255, np.uint8), T, size) > 254
    r = float(np.corrcoef(cv2.GaussianBlur(A, (0, 0), 1.5)[M], cv2.GaussianBlur(b, (0, 0), 1.5)[M])[0, 1]) if M.sum() > 500 else 0.
    return int(ok.sum()), r, float(np.hypot(T[0, 0], T[1, 0])), float(M.mean())


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = {}
    for n, f in FILES.items():
        A, B = globals()[n](pymupdf.open(pathlib.Path(sys.argv[1]) / f))
        pairs = [(a, b) for i, a in enumerate(A) for j, b in enumerate(B) if A is not B or i < j]
        R = sorted(((*match(A[a], B[b]), a, b) for a, b in pairs), reverse=True)
        print(f"\n{n}: {len(R)} pairs")
        for r in R[:4]:
            print(f"  {r[4]} / {r[5]}: {r[0]} features agree, r = {r[1]:.2f}, scale {r[2]:.2f}, overlap {r[3]:.0%}")
        out[n] = dict(pairs=len(R), top=[dict(pair=r[4:], features=r[0], r=round(r[1], 3), scale=round(r[2], 3), overlap=round(r[3], 3)) for r in R[:5]])
    json.dump(out, open(root / "results/images.json", "w"), indent=1)
