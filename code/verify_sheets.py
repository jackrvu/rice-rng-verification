"""Seven papers: repeated or inconsistent values in the published source-data workbooks.

usage: python verify_sheets.py DIR     (DIR holds the files named below; prostate file from the paper's data zip)
Each check prints the finding and a control: the same test on the rest of the file, on other columns, or by simulation.
"""
import collections, hashlib, itertools, json, pathlib, sys, warnings
import numpy as np
import openpyxl
import pymupdf
warnings.simplefilter("ignore")
root = pathlib.Path(__file__).resolve().parents[1]
num = lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)
sha = {}


def book(f):
    p = pathlib.Path(sys.argv[1]) / f
    sha[f] = hashlib.sha256(p.read_bytes()).hexdigest()
    return openpyxl.load_workbook(p, data_only=True)


def pfas():
    """Cheng et al. 2024, Fig. 3a: is any stretch of the X-ray scans repeated?"""
    w = book("41467_2024_49809_MOESM5_ESM.xlsx")["Fig. 3a"]
    out = {}
    for c, n in ((2, "Before REM"), (3, "After REM")):
        v = np.array([w.cell(r, c).value for r in range(2, w.max_row + 1) if num(w.cell(r, c).value)], float)
        s = {k: int((v[k:] == v[:-k]).sum()) for k in range(1, len(v) - 1)}
        k = max(s, key=s.get)
        out[n] = dict(points=len(v), best_shift=k, equal=s[k], next_best=max(x for j, x in s.items() if j != k), first=int(np.argmax(v[k:] == v[:-k])))
    return out


def hemin():
    """Malojirao et al. 2025: five-digit decimal endings shared by different values; viability in two experiments"""
    w = book("42003_2025_7983_MOESM3_ESM.xlsx")
    V = [(s.title, c.coordinate, c.value) for s in w for r in s.iter_rows() for c in r if num(c.value)]
    end = lambda v: f"{v:.10g}".partition(".")[2]
    T = collections.defaultdict(set)
    n = collections.Counter()
    for s, c, v in V:
        if len(end(v)) >= 5:
            T[end(v)[-5:]].add(round(v, 9)); n[s] += 1
    distinct = len({round(v, 9) for s, c, v in V if len(end(v)) >= 5})
    shared = {k: sorted(x) for k, x in T.items() if len(x) > 1}
    rng = np.random.default_rng(0)
    sim = [distinct - len(np.unique(rng.integers(0, 10 ** 5, distinct))) for _ in range(2000)]
    where = lambda k: sorted(s + "!" + c for s, c, v in V if len(end(v)) >= 5 and end(v)[-5:] == k)
    a, b = w["Figure 7"], w["Supplementary figure 7"]
    pair = [(a.cell(37 + i, j).value, b.cell(15 + i, j).value) for i in range(4) for j in range(2, 6)]
    f1 = w["Figure 1"]
    ctrl = [tuple(f1.cell(r, c).value for r in range(32, 39)) for c in (3, 11, 19)]
    ctrl2 = [tuple(f1.cell(r, c).value for r in range(32, 39)) for c in (2, 10, 18)]
    return dict(distinct_values_with_5_decimals=distinct, values_sharing_an_ending=sum(map(len, shared.values())), extra_matches=distinct - len(T),
                extra_matches_by_chance=dict(mean=float(np.mean(sim)), largest_of_2000=int(max(sim))),
                largest_groups={k: dict(values=v, cells=where(k)) for k, v in sorted(shared.items(), key=lambda t: -len(t[1]))[:6]},
                viability=dict(pairs=len(pair), equal=sum(x == y for x, y in pair), differ_by_whole_number=sum(x != y and abs((x - y) - round(x - y)) < 1e-6 for x, y in pair)),
                fig1c_dmso_replicates_equal_across_53BP1_ATM_NFkB=[sum(len({t[i] for t in C}) == 1 for i in range(7)) for C in (ctrl2, ctrl)])


def etv():
    """Ziojla et al. 2025: Fig. 3B/3C volcano data; Fig. 2B-D growth columns"""
    w = book("41467_2025_56591_MOESM6_ESM.xlsx"); d = book("41467_2025_56591_MOESM4_ESM.xlsx")
    vol = lambda s: {r[0]: r[1] for r in w[s].iter_rows(min_row=7, values_only=True) if r[0] and num(r[1])}
    A, B, C = vol("Fig.3A"), vol("Fig.3B"), vol("Fig3.C")
    tab = lambda s: {str(r[4]).split(" ")[0]: float(r[2]) for r in d[s].iter_rows(min_row=2, values_only=True) if r[4] and r[2]}
    same = lambda X, Y: (sum(abs(X[g] - Y[g]) < 6e-4 for g in X if g in Y), sum(g in Y for g in X))
    s = w["Fig2B-G"]; g = {}
    for name, r0 in (("confluency", 7), ("cell number", 23), ("cell spreading", 39)):
        col = lambda c: tuple(s.cell(r, c).value for r in range(r0, r0 + 12))
        g[name] = {lab: sum(col(c) == col(c + 8) for c in range(a, a + 8)) for lab, a in (("WT", 10), ("WT ", 18), ("KO", 34), ("tKO", 58))}
    return dict(genes=len(C), fig3C_equals_fig3B=same(C, B), fig3A_equals_fig3B=same(A, B), fig3C_equals_table_tKOvsKO=same(C, tab("tKOvsKO")), fig3C_equals_table_tKOvsWT=same(C, tab("tKOvsWT")), repeated_8_column_blocks=g)


def oxygen():
    """Lee et al. 2023, Supplementary Fig. 28: currents of implanted devices, hour by hour"""
    w = book("41467_2023_42697_MOESM4_ESM.xlsx")
    G = {s: np.array([r[:10] for r in w["Figure s28" + s].iter_rows(min_row=5, values_only=True) if num(r[0])], float) for s in "bcd"}
    out = {}
    for a, b in itertools.combinations("bcd", 2):
        X, Y = G[a][:, 1:9], G[b][:, 1:9]
        E = [(i, int(np.argmax(m)), int(m.max())) for i, m in enumerate((X[:, None] == Y[None]).sum(2)) if m.max() >= 5]
        out[f"{a}/{b}"] = dict(hours=len(X), hours_repeated=len(E), values_equal=sum(e[2] for e in E), of=8 * len(E), shifts=dict(collections.Counter(str(i - j) for i, j, _ in E)))
    return out


def protac():
    """Guo et al. 2020, Fig. 3h: replicates equal to the average of the other two"""
    w = book("41467_2020_17997_MOESM9_ESM.xlsx")

    def hit(t):
        for i in range(3):
            o = [t[j] for j in range(3) if j != i]; d = len(f"{t[i]:.10g}".partition(".")[2])
            if o[0] != o[1] and d >= 3 and abs(t[i] - sum(o) / 2) <= .5001 * 10 ** -d + 1e-12:
                return True
        return False
    s = w["Figure 3h"]
    T = [[s.cell(r, c + k).value for k in range(3)] for r in range(8, 14) for c in (4, 7, 10, 13)]
    T = [t for t in T if all(map(num, t))]
    rest = n = 0
    for x in w:
        if x.title == "Figure 3h":
            continue
        for r in x.iter_rows(values_only=True):
            for i in range(len(r) - 2):
                t = r[i:i + 3]
                if all(map(num, t)) and all(len(f"{v:.10g}".partition(".")[2]) >= 3 for v in t):
                    n += 1; rest += hit(t)
    return dict(triplets=len(T), one_is_the_average=sum(map(hit, T)), control_other_sheets=dict(triplets=n, hits=rest))


def prostate():
    """Stanford et al. 2024, Data S8 sheet C: replicates that differ by a whole number"""
    w = book("adg7887_Data_S8.xlsx"); out = {}
    for s in w:
        n = k = 0
        for r in s.iter_rows(values_only=True):
            v = [x for x in r[3:] if num(x)]
            for i in range(0, len(v) - 2, 3):
                for x, y in itertools.combinations(v[i:i + 3], 2):
                    if x != y and min(len(f"{q:.10g}".partition(".")[2]) for q in (x, y)) >= 3:
                        n += 1; k += abs((x - y) - round(x - y)) < 1e-6
        out[s.title] = dict(replicate_pairs=n, differ_by_whole_number=k)
    return out


def blade():
    """Zhao et al. 2025: Tables S2-S4 print the same C, N, O for membranes whose own spectra (Fig. S16) differ"""
    w = book("41467_2025_65493_MOESM3_ESM.xlsx"); S = {}
    for s in "bcd":
        R = list(w["Figure S16" + s].iter_rows(values_only=True))
        for c in (1, 3, 5, 7):
            S[R[0][c - 1]] = np.array([r[c] for r in R[2:] if num(r[c])], float)
    same = {f"{a} / {b}": f"{int((S[a][:min(len(S[a]), len(S[b]))] == S[b][:min(len(S[a]), len(S[b]))]).sum())} of {min(len(S[a]), len(S[b]))}" for a, b in
            (("2 mm/s", "30 s"), ("2 mm/s", "100 μm"), ("5 mm/s", "60 s"), ("5 mm/s", "200 μm"), ("10 mm/s", "120 s"), ("20 mm/s", "180 s"), ("20 mm/s", "250 μm"))}
    f = "41467_2025_65493_MOESM1_ESM.pdf"; p = pathlib.Path(sys.argv[1]) / f; sha[f] = hashlib.sha256(p.read_bytes()).hexdigest()
    d = pymupdf.open(p); rows = {}
    for i in (57, 58, 59):
        t = [x.strip() for x in d[i].get_text().split("\n") if x.strip()]
        for j, x in enumerate(t):
            if x.startswith("DBAIP membranes ("):
                v = [float(q) for q in " ".join(t[j + 1:j + 6]).split() if q.replace(".", "").isdigit()][:5]
                rows[x[17:-1]] = dict(C=v[0], N=v[1], O=v[2], O_over_N_printed=v[3], O_over_N_from_printed_O_and_N=round(v[2] / v[1], 2))
    return dict(spectra_equal_points=same, tables=rows)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    out = {}
    for f in (pfas, hemin, etv, oxygen, protac, prostate, blade):
        out[f.__name__] = f(); print(f"\n{f.__name__}: {f.__doc__}\n", json.dumps(out[f.__name__], ensure_ascii=False)[:2600])
    json.dump(dict(sha256=sha, **out), open(root / "results/sheets.json", "w"), indent=1, ensure_ascii=False, default=int)
