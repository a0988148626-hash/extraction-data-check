"""Effect of flagged log D values on random and grouped cross-validation; rounding audit per source."""
import csv, json, math, os, collections as C
import numpy as np
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "..", "liu2022_flagged.csv"), encoding="utf-8-sig", newline="") as f:
    rd = csv.reader(f); h = next(rd); R = list(rd)
i = {c: k for k, c in enumerate(h)}
y = np.array([float(r[i["log_D"]]) for r in R])
ref = np.array([int(float(r[i["reference"]])) for r in R])
lig = np.array([int(r[i["ligand_id"]]) for r in R])
Z = np.array([float(r[i["Atomic Number_metal "]]) for r in R])
use = np.array([r[i["use_as_value"]] == "1" for r in R])
start = i["paper_D"] + 1
X = np.array([[float(r[k]) for k in range(start, len(h)) if h[k] not in ("log_D", "reference")] for r in R])
X = X[:, X.std(0) > 0]

# rounding audit: fewest decimals d (0-3) such that every D < 100 in a source is a multiple of 10^-d
D = 10.0 ** y
audit = {}
for s in sorted(set(ref)):
    m = (ref == s) & (D < 100) & (y > -3.999)
    fr = {d: float(np.mean(np.abs(D[m] - np.round(D[m], d)) <= 2e-6 * np.maximum(D[m], 1))) if m.any() else 0 for d in (0, 1, 2, 3)}
    dec = next((d for d in (0, 1, 2, 3) if fr[d] >= 0.98), None)
    audit[int(s)] = dict(n=int((ref == s).sum()), decimals=dec, frac={k: round(v, 3) for k, v in fr.items()},
                         minus4=int(((ref == s) & (y <= -3.999)).sum()), low_rounded=int((m & (D < 0.35)).sum()))
json.dump(audit, open(os.path.join(HERE, "audit.json"), "w"), indent=1)
print("decimals per source", C.Counter(v["decimals"] for v in audit.values()))
print("columns", X.shape, flush=True)

def folds(kind, seed):
    if kind == "random":
        yield from KFold(5, shuffle=True, random_state=seed).split(y); return
    g = lig if kind == "ligand" else ref
    u = np.random.default_rng(seed).permutation(np.unique(g))
    for part in np.array_split(u, 5):
        te = np.isin(g, part)
        yield np.where(~te)[0], np.where(te)[0]

def metrics(p, m):
    e = p[m] - y[m]
    return dict(mae=float(np.abs(e).mean()), rmse=float(np.sqrt((e**2).mean())),
                r2=float(1 - (e**2).sum() / ((y[m] - y[m].mean())**2).sum()))

out = []
for kind in ("random", "ligand", "source"):
    for seed in range(5):
        P = {k: np.zeros(len(y)) for k in ("all", "clean", "median")}
        for tr, te in folds(kind, seed):
            for name, t in (("all", tr), ("clean", tr[use[tr]])):
                m = RandomForestRegressor(n_estimators=200, max_features=0.2, random_state=seed, n_jobs=-1).fit(X[t], y[t])
                P[name][te] = m.predict(X[te])
            t = tr[use[tr]]
            med = {z: np.median(y[t][Z[t] == z]) for z in np.unique(Z)}
            P["median"][te] = [med[z] for z in Z[te]]
        out.append(dict(split=kind, seed=seed, train_all_test_all=metrics(P["all"], np.ones(len(y), bool)),
                        train_all_test_clean=metrics(P["all"], use), train_clean_test_clean=metrics(P["clean"], use),
                        median_test_clean=metrics(P["median"], use)))
        np.save(os.path.join(HERE, f"pred_{kind}_{seed}.npy"), np.vstack([P["all"], P["clean"], P["median"]]))
        json.dump(out, open(os.path.join(HERE, "results.json"), "w"), indent=1)
        print(kind, seed, {k: round(v["mae"], 3) for k, v in out[-1].items() if isinstance(v, dict)}, flush=True)
