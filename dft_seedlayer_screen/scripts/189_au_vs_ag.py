"""Do the Ag seed descriptors carry over to Au?  Same level, same sites, M = Ag, Au.

    QC_THREADS=12 python scripts/189_au_vs_ag.py            -> runs/au_vs_ag.json
    QC_THREADS=12 python scripts/189_au_vs_ag.py --report

Level: PBE0-D3(BJ)/def2-SVP (def2 ECP on Ag and Au), whole molecule, substrate
frozen at the geometry of the Ag reference structure, metal atom relaxed
(3 DOF, BFGS on analytic UKS + D3 gradients). Ag is re-relaxed with the same
code so the Ag/Au comparison is internal; the Ag values should match the
published E_b column (pyridine 0.34, benzene 0.21, HATCN aza 1.63, ...).

Systems: the small-molecule motifs of the Ag table (pi, pyridine N, nitrile,
amine, P=O, chelate, acceptor, oxide) plus two soft S donors (thioether,
thiophene) that are classic Au anchors. Also M2 bond energies and atomic IP/EA,
which set the competition between metal-metal and metal-substrate binding.
Each system is checkpointed, so a killed job resumes.
"""
import json, os, sys, time
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path.insert(0, HERE)
import qclocal as q
from pathgeom import read_xyz
from pyscf import lib
lib.num_threads(int(os.environ.get("QC_THREADS", "12")))
q.Z.update({"Au": 79, "Cl": 17})
OUT = os.path.join(ROOT, "runs", "au_vs_ag.json")
ST = os.path.join(ROOT, "structures")
GEO = os.path.join(ST, "au_vs_ag"); os.makedirs(GEO, exist_ok=True)
EV = 27.211386; BOHR = 0.52917721092

SYSTEMS = [  # name, Ag reference structure (substrate + Ag start), start rule
    ("pyridine N", "pyridine_Ag_pbe0.xyz", None),
    ("benzene pi", "benzene_Ag1_deep.xyz", None),
    ("PhCN nitrile", "PhCN_Ag_pbe0.xyz", None),
    ("TPA amine/pi", "TPA_Ag_pbe0.xyz", None),
    ("Ph3PO P=O", "Ph3PO_Ag_pbe0.xyz", None),
    ("Me2S thioether", None, "Me2S"),
    ("thiophene S", None, "thiophene"),
    ("F4TCNQ nitrile", "F4TCNQ_Ag1_deep.xyz", None),
    ("HATCN aza pocket", "HATCN_Ag1_deep.xyz", None),
    ("HATCN nitrile", "HATCN_Ag1_deep.xyz", "nitrile"),
    ("Bphen chelate", "Bphen_Ag_pbe0.xyz", None),
    ("Mo3O9 bridging O", "Mo3O9_Ag1_deep.xyz", None),
]


def load():
    return json.load(open(OUT)) if os.path.exists(OUT) else {}


def save(key, val):
    d = load(); d[key] = val; json.dump(d, open(OUT, "w"), indent=1)


def gfn2_opt(smiles):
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


def substrate(ref, rule):
    if ref is None:
        smi = {"Me2S": "CSC", "thiophene": "c1ccsc1"}[rule]
        f = os.path.join(GEO, f"{rule}.xyz")
        if os.path.exists(f):
            S, X = read_xyz(f); X = np.asarray(X, float)
        else:
            S, X = gfn2_opt(smi)
            open(f, "w").write(f"{len(S)}\n{rule} GFN2\n" + "".join(f"{s} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n" for s, x in zip(S, X)))
        i = S.index("S"); nb = [j for j in range(len(S)) if S[j] != "H" and j != i and np.linalg.norm(X[j] - X[i]) < 1.9]
        u = -sum((X[j] - X[i]) / np.linalg.norm(X[j] - X[i]) for j in nb); u /= np.linalg.norm(u)
        if rule == "Me2S":   # sp3 lone pair: tilt out of the C-S-C plane
            n = np.cross(X[nb[0]] - X[i], X[nb[1]] - X[i]); n /= np.linalg.norm(n); u = u + n; u /= np.linalg.norm(u)
        return S, X, X[i] + 2.45 * u
    S, X = read_xyz(os.path.join(ST, ref)); X = np.asarray(X, float)
    k = S.index("Ag"); M0 = X[k].copy()
    S = S[:k] + S[k + 1:]; X = np.delete(X, k, axis=0)
    if rule == "nitrile":   # atop a nitrile N, along C#N
        for i, s in enumerate(S):
            if s == "N" and sum(1 for j, t in enumerate(S) if t != "H" and j != i and np.linalg.norm(X[j] - X[i]) < 1.6) == 1:
                c = min((j for j in range(len(S)) if j != i), key=lambda j: np.linalg.norm(X[j] - X[i]))
                u = X[i] - X[c]; u /= np.linalg.norm(u); M0 = X[i] + 2.10 * u; break
    return S, X, M0


FRAG_MAX = int(os.environ.get("FRAG_MAX", "32"))   # larger molecules: 5 A fragment (149) for PBE0, D3 on whole


def frag_of(S, X, start):
    if len(S) <= FRAG_MAX:
        return S, X
    import importlib.util
    os.environ.setdefault("FRAG_RCUT", "5.0")
    sp = importlib.util.spec_from_file_location("f149", os.path.join(HERE, "149_fragment_pbe0.py"))
    f149 = importlib.util.module_from_spec(sp); sp.loader.exec_module(f149)
    FS, FX, _ = f149.fragment(S, X, np.asarray(start, float))
    return FS, np.asarray(FX, float)


def energy_grad(S, X, M, pos, dm0=None, frag=None):
    FS, FX = frag if frag else (S, X)
    m = q.mol(FS + [M], np.vstack([FX, pos]), 2)   # closed-shell substrate + one s1 metal: doublet
    mf, e = q.scf(m, conv=1e-7, dm0=dm0)   # 1e-7 Ha: energy error << 1 meV, gradients fine
    g = mf.nuc_grad_method().kernel()[-1] / BOHR             # Ha/Angstrom on the metal
    from dftd3.interface import RationalDampingParam, DispersionModel
    mod = DispersionModel(np.array([q.Z[s] for s in S + [M]]), np.vstack([X, pos]) / BOHR)
    r = mod.get_dispersion(RationalDampingParam(method="pbe0"), grad=True)
    return e + r["energy"], g + r["gradient"][-1] / BOHR, mf


H0 = float(os.environ.get("RELAX_H0", "5.0"))   # initial inverse Hessian, A^2/Ha (k ~ 0.2 Ha/A^2 for M-adsorbate);
# scipy's default identity gives 0.006 A first steps at 0.006 Ha/A and crawls along soft surface modes


def _hinv_from_hist(hist):
    """Rebuild the BFGS inverse Hessian from saved (pos, grad) evaluations so a resumed run keeps its curvature."""
    H = H0 * np.eye(3)
    for (x0, g0), (x1, g1) in zip(hist[:-1], hist[1:]):
        sk, yk = np.asarray(x1) - np.asarray(x0), np.asarray(g1) - np.asarray(g0)
        sy = float(sk @ yk)
        if sy <= 1e-10:
            continue
        r = 1.0 / sy; I = np.eye(3)
        H = (I - r * np.outer(sk, yk)) @ H @ (I - r * np.outer(yk, sk)) + r * np.outer(sk, sk)
    w, v = np.linalg.eigh(0.5 * (H + H.T))   # tiny, noisy steps can wreck conditioning: clamp to a sane range
    Hc = (v * np.clip(w, 0.2, 50.0)) @ v.T
    return 0.5 * (Hc + Hc.T)   # scipy demands exact symmetry


def relax(S, X, M, start, frag=None, ckey=None, prev=None):
    hist = list((prev or {}).get("hist", []))
    cache = {"dm": None, "mf": None, "n": (prev or {}).get("n", 0)}
    def f(p):
        e, g, mf = energy_grad(S, X, M, p, cache["dm"], frag); cache["dm"] = mf.make_rdm1(); cache["mf"] = mf; cache["n"] += 1
        hist.append(([float(v) for v in p], [float(v) for v in g]))
        if ckey:
            save(ckey, {"pos": [float(v) for v in p], "E": float(e), "n": cache["n"], "hist": hist[-12:],
                        "gmax": float(np.abs(g).max())})
        return e, g
    opts = {"gtol": 5e-4, "maxiter": 40}   # 5e-4 Ha/A (0.014 eV/A) on 3 DOF
    opts["hess_inv0"] = _hinv_from_hist(hist) if len(hist) >= 2 else H0 * np.eye(3)
    r = minimize(f, np.asarray(start, float), jac=True, method="BFGS", options=opts)
    return r.x, float(r.fun), cache["mf"], cache["n"], float(np.abs(r.jac).max())


_ref = {}
def ref_energy(S, X, M):
    if "Mmol" not in _ref or _ref.get("key") != id(X):
        mf, e = q.scf(q.mol(S, X, 1)); _ref.update(key=id(X), Mmol=e + q.d3bj(S, X))
    return _ref["Mmol"]


def atom(M):
    d = load().get(f"atom {M}")
    if d:
        return d
    e0 = q.scf(q.mol([M], [[0, 0, 0]], 2))[1]
    from pyscf import gto
    def ion(ch):
        m = gto.M(atom=[(M, (0, 0, 0))], basis="def2-svp", ecp="def2-svp", charge=ch, spin=0, verbose=0)
        return q.scf(m)[1]
    ep, em = ion(+1), ion(-1)
    d = {"E": e0, "IP_eV": round((ep - e0) * EV, 3), "EA_eV": round((e0 - em) * EV, 3)}
    save(f"atom {M}", d); return d


def dimer(M):
    d = load().get(f"dimer {M}2")
    if d:
        return d
    def e2(r):
        x = np.array([[0, 0, 0], [0, 0, r]]); return q.scf(q.mol([M, M], x, 1))[1] + q.d3bj([M, M], x)
    rs = np.arange(2.30, 2.81, 0.05); es = [e2(r) for r in rs]; i = int(np.argmin(es))
    c = np.polyfit(rs[max(0, i - 2):i + 3], es[max(0, i - 2):i + 3], 2); r_eq = -c[1] / (2 * c[0])
    e_eq = e2(r_eq)
    d = {"r_eq_A": round(float(r_eq), 3), "De_eV": round((2 * atom(M)["E"] - e_eq) * EV, 3)}
    save(f"dimer {M}2", d); return d


def main():
    for M in ("Ag", "Au"):
        print(M, "atom", atom(M), "dimer", dimer(M), flush=True)
    skip = [t.strip() for t in os.environ.get("SKIP_SITES", "").split(",") if t.strip()]   # defer slow secondary sites
    for name, ref, rule in SYSTEMS:
        if name in skip:
            print("skipping", name, flush=True); continue
        S, X, start = substrate(ref, rule)
        e_mol = None
        for M in ("Ag", "Au"):
            key = f"{name} | {M}"
            if key in load():
                continue
            t0 = time.time()
            frag = frag_of(S, X, start)
            if e_mol is None:
                e_mol = load().get(f"{name} | mol")
            if e_mol is None:
                mf, e = q.scf(q.mol(frag[0], frag[1], 1)); e_mol = e + q.d3bj(S, X)
                save(f"{name} | mol", float(e_mol))
            part = load().get(f"{key} partial")
            if part and part.get("hist"):   # resume from the lowest-energy point seen, with rebuilt curvature
                st0 = np.array(part["pos"])
            else:
                st0 = np.array(part["pos"]) if part else start
            pos, e_cx, mf, n, gmax = relax(S, X, M, st0, frag if len(frag[0]) != len(S) else None, f"{key} partial", part)
            eb = (e_mol + atom(M)["E"] - e_cx) * EV
            dist = sorted((float(np.linalg.norm(X[i] - pos)), S[i]) for i in range(len(S)))[:3]
            res = {"E_b": round(eb, 3), "q_M_mulliken": round(float(q.mulliken(mf)[-1]), 3),
                   "nearest": [(s, round(r, 3)) for r, s in dist], "steps": n, "gmax_Ha_per_A": round(gmax, 4),
                   "seconds": round(time.time() - t0),
                   "pbe0_atoms": len(frag[0]), "fragment": len(frag[0]) != len(S)}
            save(key, res)
            open(os.path.join(GEO, f"{name.replace(' ', '_').replace('/', '-')}_{M}.xyz"), "w").write(
                f"{len(S)+1}\n{name} {M} relaxed, PBE0-D3/def2-SVP, substrate frozen, E_b={eb:.3f}\n" +
                "".join(f"{s} {x[0]:.6f} {x[1]:.6f} {x[2]:.6f}\n" for s, x in zip(S + [M], np.vstack([X, pos]))))
            print(key, res, flush=True)


def report():
    d = load()
    print("| site | E_b Ag | E_b Au | Au/Ag | q(Ag) | q(Au) | nearest Au |")
    for name, _, _ in SYSTEMS:
        a, b = d.get(f"{name} | Ag"), d.get(f"{name} | Au")
        if a and b:
            print(f"| {name} | {a['E_b']:.2f} | {b['E_b']:.2f} | {b['E_b']/a['E_b']:.2f} | {a['q_M_mulliken']:+.2f} | "
                  f"{b['q_M_mulliken']:+.2f} | {b['nearest'][0][0]} {b['nearest'][0][1]} |")
    for M in ("Ag", "Au"):
        print(M, d.get(f"atom {M}"), d.get(f"dimer {M}2"))


if __name__ == "__main__":
    report() if "--report" in sys.argv else main()
