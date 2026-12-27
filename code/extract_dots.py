"""Read the plotted dots directly from the published vector figures.

usage: python extract_dots.py HYDRA_SUPP_FIG3.pdf RODENT_PAPER.pdf
  Hydra : 13064_2024_194_MOESM4_ESM.pdf (Additional file 4, doi.org/10.1186/s13064-024-00194-2)
  Rodent: article PDF, doi.org/10.1038/s41598-020-79744-7 (Fig. 10 on page 12, Fig. 9b on page 11)
Dots are kept in the order the PDF draws them. Axis values come from tick marks and gridlines.
"""
import csv, hashlib, pathlib, sys
import numpy as np
import pymupdf
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) != 3:
    sys.exit(__doc__)
mid = lambda r: ((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2)
key = lambda c: tuple(round(v, 2) for v in c)
for f in sys.argv[1:]:
    print(hashlib.sha256(open(f, "rb").read()).hexdigest(), pathlib.Path(f).name)


def axis(ys, vals):
    m, c = np.polyfit(ys, vals, 1)
    assert np.abs(np.polyval([m, c], ys) - vals).max() < 5e-5
    return lambda y: c + m * y


# Hydra
g = pymupdf.open(sys.argv[1])[0].get_drawings()
line = [x for x in g if x["type"] == "s" and len(x["items"]) == 1 and x["items"][0][0] == "l"]
ty = sorted((mid(x["rect"])[1] for x in line if x["rect"].height < .01 and abs(x["rect"].width - 5.4) < .1), reverse=True)
tx = sorted(mid(x["rect"])[0] for x in line if x["rect"].width < .01 and abs(x["rect"].height - 5.4) < .1)
assert len(ty) == 6 and len(tx) == 7
val = axis(ty, np.arange(6) / 5)
boxes = ["Pre-ec5 | tdTomato(-) vs. tdTomato(-)"] + [f"{t} | tdTomato({p}) vs. tdTomato({q})" for t in ("Initial-ec5", "Post-ec5")
                                                    for p, q in ("--", "-+", "++")]
n = 0
with open(root / "data/hydra_figS3_dots.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["panel", "drawing_order", "x_pt", "y_pt", "correlation_coefficient"])
    for x in g:
        if x["type"] == "f" and [i[0] for i in x["items"]] == ["c"] * 4 and abs(x["rect"].width - 4.88) < .03:
            cx, cy = mid(x["rect"]); b = int(np.argmin(np.abs(np.array(tx) - cx)))
            if abs(tx[b] - cx) < 16:                      # legend dots lie outside every box
                w.writerow([boxes[b], n, f"{cx:.5f}", f"{cy:.5f}", repr(float(val(cy)))]); n += 1
print("Hydra dots", n)

# Rodent Fig. 10c-d
doc = pymupdf.open(sys.argv[2]); g = doc[11].get_drawings()


def gridlines(g, x0, y0):
    """horizontal gridline heights, bottom to top, of the axes whose top-left corner is near (x0, y0)"""
    for x in g:
        r = x["rect"]
        if x["type"] == "s" and x["color"][0] > .8 and len(x["items"]) > 5 and abs(r.x0 - x0) < 2 and abs(r.y0 - y0) < 2:
            return sorted({round(i[1].y, 3) for i in x["items"] if abs(i[1].y - i[2].y) < 1e-6}, reverse=True)
    raise SystemExit("axes not found")


ax = {"c": axis(gridlines(g, 178.3, 230.2), [.25, .3, .35, .4]),
      "d": axis(gridlines(g, 398.6, 229.5), np.linspace(.24, .42, 10))}
dots = [(mid(x["rect"]), key(x["fill"])) for x in g if x["type"] == "fs" and [i[0] for i in x["items"]] == ["c"] * 4]
legend = sorted(((p, c) for p, c in dots if 340 < p[0] < 397), key=lambda t: t[0][1])
assert len(legend) == 8
day = {c: i + 1 for i, (_, c) in enumerate(legend)}       # legend runs Day 1 (top) to Day 8
n = 0
with open(root / "data/rodent_fig10_dots.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["panel", "day", "x_pt", "y_pt", "y_value"])
    for (cx, cy), c in dots:
        if not 340 < cx < 397:
            p = "c" if cx < 340 else "d"
            w.writerow([p, day[c], f"{cx:.5f}", f"{cy:.5f}", repr(float(ax[p](cy)))]); n += 1
print("Rodent dots", n)

# Rodent Fig. 9b: daily mean coefficient sparsity (bar tops) and error bars
g = doc[10].get_drawings(); v = axis(gridlines(g, 383.5, 60.1), [.25, .3, .35, .4])
seg = next(x["items"] for x in g if x["type"] == "s" and len(x["items"]) == 23 and abs(x["rect"].x0 - 402.3) < 1 and x["rect"].y1 < 200)
with open(root / "data/rodent_fig9b_means.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["day", "mean", "error_bar_half_length"])
    for i in range(8):
        w.writerow([i + 1, repr(float(v(seg[i][1].y))), repr(float(abs(v(seg[i][1].y) - v(seg[i][2].y))))])
