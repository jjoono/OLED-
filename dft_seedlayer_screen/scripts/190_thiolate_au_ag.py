"""Thiol / thiolate anchors on Au vs Ag: does S-H cleavage make thiols the Au seed anchor?

    QC_THREADS=12 python scripts/190_thiolate_au_ag.py           -> runs/thiolate_au_ag.json
    QC_THREADS=12 python scripts/190_thiolate_au_ag.py --report

Same level as 189 (PBE0-D3(BJ)/def2-SVP, def2 ECP on Ag/Au, no CP), but every
species is fully relaxed (all atoms, BFGS on analytic DFT + D3 gradients),
because S-H cleavage changes the S environment.

Quantities per metal M and thiol RSH (R = Me, Ph):
  E_b(intact)   RSH + M     -> RSH...M          (coordinated thiol, comparable to Me2S)
  BDE           RS. + M     -> RS-M             (homolytic, radical anchor)
  dE_diss       RSH + M     -> RS-M + 1/2 H2    (dissociative adsorption; the route a thiol
                                                  deposited on a metal actually takes)
All reported as positive = binding / favourable.

A single M atom has an unpaired 5s/6s electron and so pairs with RS. as a full
covalent bond, which overstates thiolate binding relative to an extended
surface. The M2 dimer (closed shell) is the opposite limit: RS. must bind
without a free electron to pair with. Both limits are reported, and the
thioether (Me2S) is redone on M2 so thiol and thioether are compared within
the same limit.
"""
import json, os, sys, time
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path.insert(0, HERE)
import qclocal as q
from pyscf import lib
lib.num_threads(int(os.environ.get("QC_THREADS", "12")))
q.Z.update({"Au": 79})
OUT = os.path.join(ROOT, "runs", "thiolate_au_ag.json")
GEO = os.path.join(ROOT, "structures", "thiolate"); os.makedirs(GEO, exist_ok=True)
EV = 27.211386; BOHR = 0.52917721092
H0 = 2.0   # initial inverse Hessian, A^2/Ha, all-atom (stiffer bonds than the 3-DOF metal case)


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def save(key, val):
    d = load(); d[key] = val; json.dump(d, open(OUT, "w"), indent=1)


def gfn2(smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from ase import Atoms
    from ase.optimize import BFGS
    from tblite.ase import TBLite
    m = Chem.AddHs(Chem.MolFromSmiles(smiles)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    S = [a.GetSymbol() for a in m.GetAtoms()]; X = m.GetConformer().GetPositions()
    a = Atoms(S, positions=X); a.calc = TBLite(method="GFN2-xTB", verbosity=0)
    BFGS(a, logfile=None).run(fmax=0.01, steps=500)
    return S, a.positions.copy()


def eg(S, X, mult, dm0=None):
    m = q.mol(S, X, mult)
    mf, e = q.scf(m, conv=1e-8, dm0=dm0)
    g = mf.nuc_grad_method().kernel() / BOHR
    from dftd3.interface import RationalDampingParam, DispersionModel
    r = DispersionModel(np.array([q.Z[s] for s in S]), np.asarray(X) / BOHR).get_dispersion(
        RationalDampingParam(method="pbe0"), grad=True)
    return e + r["energy"], g + r["gradient"] / BOHR, mf


def write_xyz(name, S, X, note=""):
    open(os.path.join(GEO, name.replace(" ", "_").replace("/", "-").replace(".", "rad") + ".xyz"), "w").write(
        f"{len(S)}\n{name} PBE0-D3/def2-SVP {note}\n" + "".join(f"{s} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n" for s, x in zip(S, X)))


def opt(name, S, X0, mult):
    """Full relaxation with per-step checkpoint (resumes from the last geometry)."""
    d = load()
    if name in d:
        return d[name]
    part = d.get(f"{name} partial")
    X0 = np.array(part["X"]) if part else np.asarray(X0, float)
    n0 = part["n"] if part else 0
    t0 = time.time(); c = {"dm": None, "mf": None, "n": n0}
    def f(x):
        X = x.reshape(-1, 3)
        e, g, mf = eg(S, X, mult, c["dm"]); c["dm"] = mf.make_rdm1(); c["mf"] = mf; c["n"] += 1
        save(f"{name} partial", {"X": X.tolist(), "E": float(e), "n": c["n"], "gmax": float(np.abs(g).max())})
        return e, g.ravel()
    if len(S) == 1:
        e, g, mf = eg(S, X0, mult); X = X0; c["mf"] = mf; gmax = 0.0
    else:
        r = minimize(f, X0.ravel(), jac=True, method="BFGS",
                     options={"gtol": 5e-4, "maxiter": 300, "hess_inv0": H0 * np.eye(X0.size)})
        X = r.x.reshape(-1, 3); e = float(r.fun); gmax = float(np.abs(r.jac).max())
    mf = c["mf"]
    res = {"E": float(e), "S": S, "X": np.asarray(X).tolist(), "mult": mult, "steps": c["n"],
           "gmax": round(gmax, 5), "seconds": round(time.time() - t0),
           "q_mulliken": [round(float(v), 3) for v in q.mulliken(mf)]}
    save(name, res); write_xyz(name, S, X, f"E={e:.6f}")
    print(name, {k: res[k] for k in ("E", "steps", "gmax", "seconds")}, flush=True)
    return res


def unit(v):
    return v / np.linalg.norm(v)


def builders(S, X):
    """From RSH: index of S, its H, and C; lone-pair direction for intact coordination."""
    iS = S.index("S")
    iH = next(j for j in range(len(S)) if S[j] == "H" and np.linalg.norm(X[j] - X[iS]) < 1.5)
    iC = next(j for j in range(len(S)) if S[j] == "C" and np.linalg.norm(X[j] - X[iS]) < 1.9)
    b1, b2 = unit(X[iC] - X[iS]), unit(X[iH] - X[iS])
    lp = unit(-(b1 + b2) + unit(np.cross(b1, b2)))   # sp3-like lone pair, out of the C-S-H plane
    return iS, iH, iC, lp


def main():
    out = {}
    H2 = opt("H2", ["H", "H"], [[0, 0, 0], [0, 0, 0.75]], 1)
    for M in ("Ag", "Au"):
        opt(f"{M} atom", [M], [[0, 0, 0]], 2)
        opt(f"{M}2", [M, M], [[0, 0, 0], [0, 0, 2.56]], 1)
    for R, smi in (("Me", "CS"), ("Ph", "Sc1ccccc1")):
        S, X = gfn2(smi)
        rsh = opt(f"{R}SH", S, X, 1)
        S, X = rsh["S"], np.array(rsh["X"])
        iS, iH, iC, lp = builders(S, X)
        keep = [j for j in range(len(S)) if j != iH]
        SR, XR = [S[j] for j in keep], X[keep]
        sh = unit(X[iH] - X[iS])
        opt(f"{R}S.", SR, XR, 2)
        for M in ("Ag", "Au"):
            opt(f"{R}SH...{M}", S + [M], np.vstack([X, X[iS] + 2.55 * lp]), 2)
            opt(f"{R}S-{M}", SR + [M], np.vstack([XR, X[iS] + 2.30 * sh]), 1)
            if R == "Me":
                opt(f"{R}S-{M}2", SR + [M, M], np.vstack([XR, X[iS] + 2.30 * sh, X[iS] + 4.85 * sh]), 2)
                opt(f"{R}SH...{M}2", S + [M, M], np.vstack([X, X[iS] + 2.55 * lp, X[iS] + 5.10 * lp]), 1)
    # thioether reference, fully relaxed, on M and M2
    S, X = gfn2("CSC")
    dms = opt("Me2S", S, X, 1)
    S, X = dms["S"], np.array(dms["X"])
    iS = S.index("S"); nb = [j for j in range(len(S)) if S[j] == "C"]
    b1, b2 = unit(X[nb[0]] - X[iS]), unit(X[nb[1]] - X[iS]); lp = unit(-(b1 + b2) + unit(np.cross(b1, b2)))
    for M in ("Ag", "Au"):
        opt(f"Me2S...{M}", S + [M], np.vstack([X, X[iS] + 2.55 * lp]), 2)
        opt(f"Me2S...{M}2", S + [M, M], np.vstack([X, X[iS] + 2.55 * lp, X[iS] + 5.10 * lp]), 1)


def report():
    d = load(); E = lambda k: d[k]["E"]
    def sm(k):   # S to nearest metal, and that metal's Mulliken charge
        S, X = d[k]["S"], np.array(d[k]["X"]); iS = S.index("S")
        im = min((j for j in range(len(S)) if S[j] in ("Ag", "Au")), key=lambda j: np.linalg.norm(X[j] - X[iS]))
        return np.linalg.norm(X[im] - X[iS]), d[k]["q_mulliken"][im]
    print("| species | Ag | Au | Au-Ag |")
    print("|---|---|---|---|")
    rows = []
    for R in ("Me", "Ph"):
        rows += [(f"{R}SH intact E_b (M1)", lambda M, R=R: E(f"{R}SH") + E(f"{M} atom") - E(f"{R}SH...{M}")),
                 (f"{R}S. BDE (M1)", lambda M, R=R: E(f"{R}S.") + E(f"{M} atom") - E(f"{R}S-{M}")),
                 (f"{R}SH -> {R}S-M + 1/2 H2 (M1)", lambda M, R=R: E(f"{R}SH") + E(f"{M} atom") - E(f"{R}S-{M}") - 0.5 * E("H2"))]
    rows += [("MeSH intact E_b (M2)", lambda M: E("MeSH") + E(f"{M}2") - E(f"MeSH...{M}2")),
             ("MeS. BDE (M2)", lambda M: E("MeS.") + E(f"{M}2") - E(f"MeS-{M}2")),
             ("MeSH -> MeS-M2 + 1/2 H2", lambda M: E("MeSH") + E(f"{M}2") - E(f"MeS-{M}2") - 0.5 * E("H2")),
             ("Me2S E_b (M1, relaxed)", lambda M: E("Me2S") + E(f"{M} atom") - E(f"Me2S...{M}")),
             ("Me2S E_b (M2)", lambda M: E("Me2S") + E(f"{M}2") - E(f"Me2S...{M}2"))]
    res = {}
    for lab, fn in rows:
        try:
            a, b = fn("Ag") * EV, fn("Au") * EV
        except KeyError:
            print(f"| {lab} | (pending) | | |"); continue
        res[lab] = {"Ag": round(a, 3), "Au": round(b, 3)}
        print(f"| {lab} | {a:.2f} | {b:.2f} | {b - a:+.2f} |")
    for M in ("Ag", "Au"):
        for k in (f"MeSH...{M}", f"MeS-{M}", f"PhSH...{M}", f"PhS-{M}", f"Me2S...{M}", f"MeSH...{M}2", f"MeS-{M}2", f"Me2S...{M}2"):
            if k in d:
                r, qm = sm(k); print(f"  {k}: S-M {r:.3f} A, q(M) {qm:+.2f}")
    json.dump(res, open(os.path.join(ROOT, "runs", "thiolate_au_ag_summary.json"), "w"), indent=1)


if __name__ == "__main__":
    report() if "--report" in sys.argv else main()
