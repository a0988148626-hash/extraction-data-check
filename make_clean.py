"""Add quality flags to the Liu et al. (2022) log D table. Original values are never changed."""
import csv, os, sys, collections as C
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(HERE)
from xlsx_read import load

S = load(os.path.join(HERE, "data", "au2c00122_si_002.xlsx"))
h = S["training set"][0]
i = {c: k for k, c in enumerate(h)}
rows = [("train", r) for r in S["training set"][1:]] + [("validation", r) for r in S["validation set"][1:]]
EL = {57:"La",58:"Ce",59:"Pr",60:"Nd",62:"Sm",63:"Eu",64:"Gd",65:"Tb",66:"Dy",67:"Ho",68:"Er",69:"Tm",70:"Yb",71:"Lu"}

# ligand id: every structural column before the condition columns
lig_ids = {}
lig = [lig_ids.setdefault(tuple(r[:i["ligand c.c./mM"]]), len(lig_ids) + 1) for _, r in rows]
el = [EL[int(r[i["Atomic Number_metal "]])] for _, r in rows]
ref = [int(r[i["reference"]]) for _, r in rows]
y = [r[i["log_D"]] for _, r in rows]

# Stamberga 2020 (reference 45), Table 1: D for La, Sm, Pr, Nd, ligands 4-15 (Sm of 9 is ">3e3")
TABLE = """4 0.78 40.9 4.64 11.7
5 0.14 2.66 0.61 0.60
6 0.66 8.37 1.50 2.66
7 0.73 61.9 4.89 10.4
8 0.34 38.5 2.84 5.86
9 3.69 3000 22.3 70.5
10 0.34 23.2 2.01 3.61
11 1.93 21.5 4.65 5.56
12 0.08 11.1 0.53 1.44
13 0.05 1.52 0.37 0.28
14 0.00 0.67 0.03 0.10
15 0.04 4.21 0.23 0.58"""
groups = C.defaultdict(dict)
for k, (_, r) in enumerate(rows):
    if ref[k] == 45 and r[i["ligand c.c./mM"]] == 100 and r[i["acid c.c./M"]] == 3 and r[i["aicd dipole"]] == 1.05:
        groups[lig[k]][el[k]] = k
paper, used = {}, set()
for line in TABLE.split("\n"):
    n, *v = line.split()
    d = dict(zip(("La", "Sm", "Pr", "Nd"), map(float, v)))
    best = min(groups, key=lambda g: sum(abs(10 ** y[groups[g][e]] - d[e]) / d[e] for e in ("Sm", "Nd")))
    assert best not in used, "two paper ligands matched one group"
    used.add(best)
    for e, val in d.items():
        paper[groups[best][e]] = (">3000" if (n, e) == ("9", "Sm") else v[("La","Sm","Pr","Nd").index(e)], n)

flags = [[] for _ in rows]
healy1 = {lig[k] for k in range(len(rows)) if ref[k] == 2 and el[k] == "Ce" and y[k] > 3}
assert len(healy1) == 1
for k, (_, r) in enumerate(rows):
    if y[k] <= -3.999 and ref[k] == 45:
        flags[k].append("floor_minus4")
    if ref[k] == 2 and lig[k] in healy1:
        if r[i["aicd dipole"]] == 2.17 and el[k] == "Ce":
            flags[k].append("detection_limit")
        if r[i["aicd dipole"]] == 1.05 and y[k] <= -1:
            flags[k].append("low_D_uncertain")
    if paper.get(k, ("",))[0] == ">3000":
        flags[k].append("lower_bound_only")
    if ref[k] == 45 and y[k] > -3.999 and 10 ** y[k] < 0.35:
        flags[k].append("rounded_low_D")
    if ref[k] == 1 and r[i["temperature"]] == 273:
        flags[k].append("temperature_unverified")
    if ref[k] == 42:
        flags[k].append("wrong_medium")
    if ref[k] == 23 and r[i["acid c.c./M"]] in (3.5, 4.0):
        flags[k].append("third_phase")
    if ref[k] == 39:
        flags[k].append("modifier_omitted")

EXCLUDE = {"floor_minus4", "detection_limit", "lower_bound_only", "wrong_medium"}
out = os.path.join(HERE, "liu2022_flagged.csv")
with open(out, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["row_id", "split", "ligand_id", "element", "use_as_value", "flags", "paper_ligand_no", "paper_D"] + h)
    for k, (split, r) in enumerate(rows):
        pv, pn = paper.get(k, ("", ""))
        w.writerow([k + 1, split, lig[k], el[k], int(not EXCLUDE & set(flags[k])), ";".join(flags[k]), pn, pv] + r)

agree = sum(v[0] != ">3000" and y[k] > -3.999 and abs(10 ** y[k] - float(v[0])) <= 0.101 for k, v in paper.items())
print("rows", len(rows), "ligands", len(lig_ids), "paper values", len(paper), "agree", agree)
print("flags", C.Counter(x for f in flags for x in f))
print("excluded", sum(bool(EXCLUDE & set(f)) for f in flags))
