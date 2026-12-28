"""Holcomb et al. (Journal of Neuroinflammation, 2025): do Figs. 7 and 8 share a photograph?

usage: python verify_probiotic.py 12974_2025_3419_Fig7_HTML.jpg 12974_2025_3419_Fig8_HTML.jpg
Fig. 7 (3 days after injury) and Fig. 8 (35 days) each have a grid of 12 close-ups. The middle of every
Fig. 8 close-up is searched for in every Fig. 7 close-up, at 31 sizes: 144 pairs, 1 suspected, 143 controls.
Coordinates are for the PubMed Central web copies, 792 x 992 and 669 x 643 pixels.
"""
import json, pathlib, sys
import cv2
import numpy as np
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 3:
    sys.exit(__doc__)
A, B = (cv2.imread(f) for f in sys.argv[1:])
assert A.shape[:2] == (992, 792) and B.shape[:2] == (643, 669), "not the PubMed Central web copies"
grid = lambda im, rows, xs, ys, w, h: {f"{r}{i + 1}": im[y:y + h, x:x + w] for r, y in zip(rows, ys) for i, x in enumerate(xs)}
F7 = grid(A, "opq", (382, 481, 590, 689), (704, 799, 892), 94, 88)
F8 = grid(B, "ghi", (288, 379, 480, 570), (373, 460, 547), 86, 81)


def best(a, b):
    """largest correlation of the middle of b (label left out) with any same-size patch of a; also size, position"""
    t0, top = b[25:76, 9:78], (-1, 0, 0)
    for s in np.arange(.80, 1.41, .02):
        t = cv2.resize(t0, None, fx=s, fy=s, interpolation=cv2.INTER_CUBIC)
        if t.shape[0] <= a.shape[0] and t.shape[1] <= a.shape[1]:
            m = cv2.matchTemplate(a, t, cv2.TM_CCOEFF_NORMED)
            if m.max() > top[0]:
                top = float(m.max()), round(float(s), 2), [int(v) for v in cv2.minMaxLoc(m)[3]]
    return top


R = sorted(((*best(a, b), "Fig. 7" + k, "Fig. 8" + l) for k, a in F7.items() for l, b in F8.items()), reverse=True, key=lambda r: r[0])
for r in R[:5]:
    print(f"{r[3]} / {r[4]}: r = {r[0]:.3f} at size {r[1]}")
rest = [r[0] for r in R[1:]]
print(f"other {len(rest)} pairs: median {np.median(rest):.2f}, largest {max(rest):.2f}")
json.dump(dict(best=dict(pair=R[0][3:], r=R[0][0], size=R[0][1], position=R[0][2]), other_pairs=len(rest), other_median=float(np.median(rest)),
               other_max=max(rest)), open(root / "results/probiotic.json", "w"), indent=1)
