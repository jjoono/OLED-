"""Checkpointed block Davidson for the anion TDA of script 187 (NDP-9).

    QC_THREADS=12 QC_MEM_MB=9000 python scripts/188_anion_td_davidson.py NAME
    -> runs/design/tddft.json, key "anion_n12_lowest"

Why: a restarted PySCF Davidson with max_cycle=1 only re-diagonalises in the
span of x0 and never expands (187's chunks 1 and 2 returned identical roots),
and one matvec block of 12 vectors costs ~30 min for NDP-9, so the full run
does not fit a 2 h job slot. Here the subspace V and A.V are saved after every
block, so a killed job loses at most one block.

Equivalent to 182/166: TDA-PBE0/def2-SVP on the lowest anion UKS solution
(187 reference chkfile), 12 roots, residual tolerance 1e-4, and at most
4 Davidson cycles counted as in PySCF's lr_eigh (cycle 1 = the initial block;
here the initial block is 187's cycle-1 Ritz vectors, which already contain one
PySCF cycle, so this is if anything one expansion further converged).
"""
import json, os, sys, time
import numpy as np
from pyscf import gto, dft, lib, tdscf
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path.insert(0, HERE)
from pathgeom import read_xyz
OUT = os.path.join(ROOT, "runs", "design", "tddft.json")
DMD = os.path.join(ROOT, "runs", "design", "anion_dm")
HA = 27.211386; NST = 12; TOL = 1e-4; MAXC = 4; VIS = (1.65, 3.10)


def orth(T, V):
    for _ in range(2):
        if V is not None and len(V):
            T = T - (T @ V.T) @ V
    keep = []
    for t in T:
        for k in keep:
            t = t - (t @ k) * k
        n = np.linalg.norm(t)
        if n > 1e-6:
            keep.append(t / n)
    return np.array(keep)


def main(name):
    lib.num_threads(int(os.environ.get("QC_THREADS", "4")))
    S, X = read_xyz(os.path.join(ROOT, "structures", "design", f"{name}.xyz"))
    m = gto.Mole(); m.atom = [(s, tuple(x)) for s, x in zip(S, np.asarray(X, float))]; m.unit = "Angstrom"
    m.basis = "def2-svp"; m.charge = -1; m.spin = 1; m.verbose = 0
    m.max_memory = int(os.environ.get("QC_MEM_MB", "3500")); m.build()
    mf = dft.UKS(m).density_fit(); mf.xc = "pbe0"; mf.grids.level = 3
    mf.with_df._cderi = os.path.join(DMD, f"{name}_cderi.h5")
    mf.__dict__.update(lib.chkfile.load(os.path.join(DMD, f"{name}_ref.chk"), "scf"))
    mf.converged = True; mf.grids.build()
    td = tdscf.TDA(mf); td.nstates = NST
    vind, hdiag = td.gen_vind(mf); precond = td.get_precond(hdiag)
    ck = os.path.join(DMD, f"{name}_dav.npz"); log = os.path.join(DMD, f"{name}_dav.json")
    if os.path.exists(ck):
        z = np.load(ck); V, AV, cyc = z["V"], z["AV"], int(z["cyc"])
    else:
        t0 = time.time()
        V = orth(np.load(os.path.join(DMD, f"{name}_tdvec.npy")), None)
        AV = np.asarray(vind(V)); cyc = 1
        np.savez(ck, V=V, AV=AV, cyc=cyc); print(name, "block", cyc, V.shape, f"{time.time()-t0:.0f}s", flush=True)
    hist = json.load(open(log)) if os.path.exists(log) else []
    while True:
        H = V @ AV.T; H = 0.5 * (H + H.T)
        w, c = np.linalg.eigh(H); idx = np.where(w > 1e-3)[0][:NST]; w, c = w[idx], c[:, idx]
        Xr = c.T @ V; R = c.T @ AV - w[:, None] * Xr
        rn = np.linalg.norm(R, axis=1); conv = rn < TOL
        hist.append({"cycle": cyc, "nV": int(len(V)), "eV": [round(float(x) * HA, 4) for x in w],
                     "res": [float(f"{r:.2e}") for r in rn]}); json.dump(hist, open(log, "w"), indent=1)
        print(name, "cycle", cyc, "eV", hist[-1]["eV"][:6], "max res", f"{rn.max():.2e}", flush=True)
        if conv.all() or cyc >= MAXC:
            break
        t0 = time.time()
        T = orth(np.array([precond(R[i], w[i]) for i in range(len(w)) if not conv[i]]), V)
        AT = np.asarray(vind(T)); V = np.vstack([V, T]); AV = np.vstack([AV, AT]); cyc += 1
        np.savez(ck, V=V, AV=AV, cyc=cyc); print(name, "block", cyc, T.shape, f"{time.time()-t0:.0f}s", flush=True)
    nocca = int((mf.mo_occ[0] > 0).sum()); noccb = int((mf.mo_occ[1] > 0).sum()); nmo = mf.mo_occ[0].size
    td.e = w; td.converged = conv
    td.xy = [((x[:nocca * (nmo - nocca)].reshape(nocca, nmo - nocca),
               x[nocca * (nmo - nocca):].reshape(noccb, nmo - noccb)), (0, 0)) for x in Xr]
    f = td.oscillator_strength()
    st = [{"eV": round(float(a) * HA, 3), "nm": round(1239.84 / (float(a) * HA), 1), "f": round(float(b), 4)}
          for a, b in zip(w, f)]
    bright = [s for s in st if s["f"] > 0.02]
    meta = json.load(open(os.path.join(DMD, f"{name}.json")))
    row = {"states": st, "first_bright_eV": bright[0]["eV"] if bright else None,
           "first_bright_f": bright[0]["f"] if bright else None,
           "vis_sum_f": round(sum(s["f"] for s in st if VIS[0] <= s["eV"] <= VIS[1]), 3),
           "E_default": meta["a"]["E"], "E_cross": meta["b"]["E"],
           "shift_default_minus_cross_eV": round((meta["a"]["E"] - meta["b"]["E"]) * HA, 3),
           "davidson_cycles": cyc, "max_residual": float(rn.max()), "all_converged": bool(conv.all()),
           "note": "checkpointed block Davidson (188) from 187 cycle-1 vectors"}
    d = json.load(open(OUT)); d.setdefault(name, {})["anion_n12_lowest"] = row; json.dump(d, open(OUT, "w"), indent=1)
    print(name, "anion_n12_lowest", {k: v for k, v in row.items() if k != "states"}, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
