"""Compare dataset values with printed tables of two sources."""
import csv, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
R = list(csv.DictReader(open(os.path.join(HERE, "..", "liu2022_flagged.csv"), encoding="utf-8-sig")))
ref = lambda r: int(float(r["reference"]))
Y = lambda r: float(r["log_D"])

# Stamberga et al. 2020, Table 1 (values joined to rows by make_clean.py)
S = [r for r in R if r["paper_D"]]
ok = [r for r in S if r["paper_D"] != ">3000" and Y(r) > -3.999 and abs(10 ** Y(r) - float(r["paper_D"])) <= 0.101]
print("Stamberga", len(ok), "of", len(S))

# Healy et al. 2019, Table 1: separation factors, pairs in this order
pairs = [p.split("/") for p in "La/Ce Ce/Pr Pr/Nd Nd/Sm Sm/Eu Eu/Gd Gd/Tb Tb/Dy La/Lu".split()]
paper = {("1", "HNO3"): [0.6, 8.1, 6.6, 7.5, 1.9, 2.5, 1.6, 1.7, 17326], ("1", "HCl"): [2.2, 2.7, 3.1, 4.9, 1.4, 0.7, 1.1, 2.8, 149],
         ("2", "HNO3"): [1.2, 1.3, 1.1, 2.1, 1.7, 2.3, 1.4, 1.8, 495], ("2", "HCl"): [1.8, 1.5, 1.2, 2.3, 1.8, 2.4, 1.4, 1.8, 660]}
H = [r for r in R if ref(r) == 2]
ids = list(dict.fromkeys(r["ligand_id"] for r in H))
g = {}
for r in H:
    acid = "HNO3" if float(r["aicd dipole"]) > 2 else "HCl"
    g.setdefault((r["ligand_id"], acid), {})[r["element"]] = 10 ** Y(r)
lig1 = next(r["ligand_id"] for r in H if r["element"] == "Ce" and Y(r) > 3)
lig2 = min((l for l in ids if l != lig1), key=lambda l: abs(np.log10(g[l, "HNO3"]["La"] / g[l, "HNO3"]["Lu"] / 495)))
n = good = 0
for (l, acid), vals in paper.items():
    d = g[{"1": lig1, "2": lig2}[l], acid]
    for (a, b), v in zip(pairs, vals):
        if a in d and b in d:
            x = d[a] / d[b]; n += 1; w = abs(x / v - 1) <= 0.2; good += w
            if not w: print("  differs", l, acid, a, b, round(x, 2), "paper", v)
print("Healy", good, "of", n)

D = np.array([10 ** Y(r) for r in R])
import json
A = json.load(open(os.path.join(HERE, "audit.json")))
coarse = [r for r, d in zip(R, D) if A[str(ref(r))]["decimals"] is not None and r["flags"] != "floor_minus4"
          and 0.5 * 10.0 ** -A[str(ref(r))]["decimals"] / d > 0.1]
print("rows whose reporting step allows >10% error:", len(coarse), "sources", len({ref(r) for r in coarse}))

# values read from plots or tables of three further sources (readings.csv)
for s in (31, 42, 39):
    diff = []
    for q in csv.DictReader(open(os.path.join(HERE, "readings.csv"), encoding="utf-8")):
        if int(q["source"]) != s:
            continue
        m = [r for r in R if ref(r) == s and r["ligand_id"] == q["ligand_id"] and r["element"] == q["element"]
             and abs(float(r["acid c.c./M"]) - float(q["dataset_acid_M"])) < 1e-6]
        assert len(m) == 1, q
        diff.append(abs(Y(m[0]) - np.log10(float(q["D_in_publication"]))))
    print("source", s, "values", len(diff), "max |log D difference|", round(max(diff), 3), "median", round(float(np.median(diff)), 3))
