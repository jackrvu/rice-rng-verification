"""Malojirao et al. (Communications Biology, 2025): repeated decimal endings in the source data.

usage: python verify_hemin.py 42003_2025_7983_MOESM3_ESM.xlsx [PMC12006456.1.pdf]
1. How many different values share their last five decimals, by sheet, against random endings?
2. Six-row western blot tables: does the ending follow the row, whatever the protein or treatment?
3. Cell survival in Fig. 7e and Supplementary Fig. 7b: how far apart are the paired values?
4. Fig. 1c: untreated values listed for three proteins.  5. Supplementary Fig. 7c: HO-1 rows.
6. With the article PDF: heights of the bars printed in Fig. 7e, against the file.
Writes results/hemin.json and reports/figures/hemin.pdf.
"""
import collections, hashlib, json, pathlib, sys
import numpy as np
import openpyxl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parents[1]
if len(sys.argv) not in (2, 3):
    sys.exit(__doc__)
W = openpyxl.load_workbook(sys.argv[1], data_only=True)
out = dict(sha256=hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest())
num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
dec = lambda v: f"{v:.10g}".partition(".")[2]
end = lambda v: dec(v)[-5:] if len(dec(v)) >= 5 else None

# 1. shared endings
V = [(s.title, c.coordinate, round(c.value, 9)) for s in W for r in s.iter_rows() for c in r if num(c.value) and end(c.value)]
T = collections.defaultdict(set)
for s, c, v in V:
    T[end(v)].add(v)
n = len({v for _, _, v in V})
rng = np.random.default_rng(0)
sim = [n - len(np.unique(rng.integers(0, 10 ** 5, n))) for _ in range(20000)]
sheet = {s: [sum(len(T[end(v)]) > 1 for t, _, v in V if t == s), sum(t == s for t, _, v in V)] for s in dict.fromkeys(t for t, _, _ in V)}
out["endings"] = dict(different_values=n, repeats=n - len(T), chance_mean=float(np.mean(sim)), chance_max_of_20000=int(max(sim)), cells_sharing_by_sheet=sheet,
                      groups={k: sorted(v) for k, v in sorted(T.items(), key=lambda t: -len(t[1])) if len(v) > 1})
print(f"1. {n} different values with five or more decimals; {n - len(T)} repeat an ending already used (random: {np.mean(sim):.2f} on average, {max(sim)} at most in 20,000)")
print("   cells whose ending is shared by a different value:", {k: f"{a}/{b}" for k, (a, b) in sheet.items()})

# 2. row position
PANELS = [("7a", "Figure 7", 5, "BFJN", "+ p21 inhibitor"), ("7b", "Figure 7", 14, "BFJ", "+ HO-1 siRNA"), ("7c", "Figure 7", 24, "BFJ", "+ added HO-1"),
          ("9c", "Figure 9", 22, "BFJNR", "+ DEF-OAC-PEG"), ("S7c", "Supplementary figure 7", 23, "BFJNRV", "+ DEF-OAC-PEG")]
rows = []
for f, s, r0, cols, six in PANELS:
    for c in cols:
        rows.append(dict(fig=f, protein=W[s][f"{c}{r0 - 1}"].value.replace(" (S1981)", "").strip(), sixth_row=six, rep1=[W[s][f"{c}{r0 + i}"].value for i in range(6)],
                         rep2=[W[s].cell(r0 + i, openpyxl.utils.column_index_from_string(c) + 1).value for i in range(6)], rep3=[W[s].cell(r0 + i, openpyxl.utils.column_index_from_string(c) + 2).value for i in range(6)]))
long = [r for r in rows if any(end(v) for v in r["rep1"][1:])]
last = collections.Counter(end(r["rep1"][5]) for r in long)
out["row_position"] = dict(panels=len(rows), panels_with_long_decimals=len(long), sixth_row_endings=dict((str(k), v) for k, v in last.items()),
                           third_replicate_values_with_5_decimals=sum(bool(end(v)) for r in rows for v in r["rep3"]), table=long)
tails = {"replicate 1": {2: ["8422"], 3: ["8913", "5913"], 4: ["8321"], 5: ["7561"], 6: ["5689"]}, "replicate 2": {2: ["6148"], 3: ["4851"], 4: ["6732"]}}
where = {}
for rep, key in (("replicate 1", "rep1"), ("replicate 2", "rep2")):
    for row, t in tails[rep].items():
        hit = [sum(bool(end(r[key][i])) and dec(r[key][i])[-4:] in t for r in long) for i in range(6)]
        where[f"{rep}, {'/'.join(t)}"] = dict(expected_row=row, tables_by_row=hit)
        print(f"   {rep}, ending {'/'.join(t)}: tables with it in rows 1-6 = {hit}")
out["row_position"]["where_each_ending_falls"] = where
print(f"2. {len(rows)} six-row blot tables, {len(long)} with long decimals. Endings in the sixth row, first replicate: {dict(last)}")

# 3. cell survival
a, b = W["Figure 7"], W["Supplementary figure 7"]
P = [(a.cell(36 + i, 1).value.strip(), b.cell(14 + i, 1).value.strip(), a.cell(36 + i, j).value, b.cell(14 + i, j).value) for i in range(5) for j in range(2, 6)]
d = [round(x - y, 6) for _, _, x, y in P]
out["survival"] = dict(pairs=[(*p, q) for p, q in zip(P, d)], equal=sum(q == 0 for q in d), whole=sum(q != 0 and q == round(q) for q in d), other=sum(q != round(q) for q in d))
print("3. survival:", {k: v for k, v in out["survival"].items() if k != "pairs"}, "differences:", d)
near = lambda x, y: abs((x - y) - round(x - y)) < 1e-6
M20 = [[sum(near(a.cell(36 + i, j).value, b.cell(14 + k, j).value) for j in range(2, 6)) for k in range(5)] for i in range(5)]
out["survival"]["matches_by_row_pairing"] = M20
print("   matches of 4, each Fig. 7e row against each Supp. 7b row:", M20)
ctl = W["Figure 9"]; q9 = [ctl.cell(14 + i, j).value for i in range(5) for j in range(2, 6)]
for name, col in (("Fig. 7e / Fig. 9b", [p[2] for p in P]), ("Supp. 7b / Fig. 9b", [p[3] for p in P])):
    k = sum(abs((x - y) - round(x - y)) < 1e-6 for x, y in zip(col, q9)); out["survival"]["control " + name] = k
    print(f"   control, {name}: {k} of 20 equal or a whole number apart")

# 4, 5
f1 = W["Figure 1"]
C = [[tuple(f1.cell(r, c + k).value for c in (2, 10, 18)) for r in range(32, 39)] for k in range(3)]
out["fig1c_same_across_three_proteins"] = [sum(len(set(t)) == 1 for t in q) for q in C]
print("4. Fig. 1c untreated values equal for p-53BP1, p-ATM and NF-kB, of 7 time points, by replicate:", out["fig1c_same_across_three_proteins"])
h = [[b.cell(r, c).value for c in (6, 7, 8)] for r in (25, 26)]
out["supp7c_HO1"] = dict(DEF_OAC_PEG=h[0], hemin=h[1])
print("5. Supp. Fig. 7c HO-1: DEF-OAC-PEG", h[0], " hemin", h[1])

# 6. printed bars
if len(sys.argv) == 3:
    import pymupdf
    Z, x0, y0 = 12, 376, 205
    p = pymupdf.open(sys.argv[2])[9].get_pixmap(matrix=pymupdf.Matrix(Z, Z), clip=pymupdf.Rect(x0, y0, 440, 310))
    im = np.frombuffer(p.samples, np.uint8).reshape(p.h, p.w, 3).astype(int)
    tick = lambda v: (301.65 - v * (301.65 - 217.51) / 120 - y0) * Z            # axis ticks at 0 and 120, from the PDF's own lines
    base = int(tick(0)) - 15
    on = (im[base].max(1) - im[base].min(1)) > 18
    e = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0])); bars = [(s, t) for s, t in zip(e[::2], e[1::2]) if t - s > 20]
    H = []
    for s, t in bars:
        tops = []
        for x in (s + 1, s + 2, t - 3, t - 2):
            y = base
            while im[y, x].min() < 235:
                y -= 1
            tops.append(y + 1)
        H.append(round((tick(0) - max(tops)) / (tick(0) - tick(100)) * 100, 1))
    M = [round(float(np.mean([a.cell(35 + i, j).value for j in range(2, 6)])), 1) for i in range(9)]
    out["fig7e_bars"] = dict(printed=H, file_mean=M)
    print("6. Fig. 7e bars, printed:", H, "\n              mean in file:", M)

# figure
tail = [("5689", "#b3261e"), ("8321", "#1f5fa8"), ("8913", "#2e7d32"), ("5913", "#2e7d32"), ("7561", "#8a5a00"), ("8422", "#6a3d9a")]
plt.rcParams.update({"font.family": "serif", "font.size": 8.5})
fig, ax = plt.subplots(figsize=(6.7, 3.5)); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(len(long) + .3, -1)
X = [28, 40, 52, 64, 76]
for x, t in zip(X, ("row 2", "row 3", "row 4", "row 5", "row 6")):
    ax.text(x, -.4, t, ha="center", weight="bold")
ax.text(83, -.4, "row 6 is hemin", weight="bold"); ax.text(0, -.4, "table", weight="bold")
ax.plot([0, 100], [0, 0], color="#173D5D", lw=.8)
prev = None
for i, r in enumerate(long):
    y = i + .7
    if prev not in (None, r["fig"]):
        ax.plot([0, 100], [i + .18] * 2, color="#cccccc", lw=.5)
    ax.text(0, y, f"{r['fig']}  {r['protein']}"); ax.text(83, y, r["sixth_row"], fontsize=7.5) if prev != r["fig"] else None
    prev = r["fig"]
    for x, v in zip(X, r["rep1"][1:]):
        s = f"{v:.10g}"; k = next(((t, c) for t, c in tail if s.endswith(t) and len(dec(v)) >= 5), None)
        if k:
            ax.text(x, y, s, ha="center", va="baseline", color=k[1], weight="bold")
        else:
            ax.text(x, y, s, ha="center", color="#777777")
fig.subplots_adjust(0, 0, 1, 1); fig.savefig(root / "reports/figures/hemin.pdf")
json.dump(out, open(root / "results/hemin.json", "w"), indent=1, ensure_ascii=False)
