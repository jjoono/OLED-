"""Script 182's protocol split into resumable stages (each fits a 2 h job slot).

    QC_THREADS=12 QC_MEM_MB=9000 python scripts/187_anion_td_staged.py NAME scf
    QC_THREADS=12 QC_MEM_MB=9000 python scripts/187_anion_td_staged.py NAME td
    -> runs/design/tddft.json, key "anion_n12_lowest" (same as 182)

scf: anion UKS at the neutral design geometry from (a) the default guess with
     level shift and (b) the density of the relaxed T30 anion; each density is
     saved to runs/design/anion_dm/NAME_{a,b}.npy with its energy, so a killed
     job resumes at the missing one. Only one UKS object lives at a time.
td:  restart UKS from the lower density, then TDA-PBE0/def2-SVP, 12 roots,
     conv_tol 1e-4, max_cycle 4 -- identical settings to 182.
"""
import gc, importlib.util, json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path.insert(0, HERE)
OUT = os.path.join(ROOT, "runs", "design", "tddft.json")
DMD = os.path.join(ROOT, "runs", "design", "anion_dm"); os.makedirs(DMD, exist_ok=True)
HA = 27.211386
_s = importlib.util.spec_from_file_location("t182", os.path.join(HERE, "182_anion_td_lowest.py"))
t182 = importlib.util.module_from_spec(_s); _s.loader.exec_module(t182)
t166 = t182.t166


def free(mf):
    try:
        mf.with_df.reset(); mf.with_df._cderi_to_save = None
    except Exception:
        pass
    del mf; gc.collect()


def main(name, stage):
    from pyscf import lib, tdscf
    from pathgeom import read_xyz
    lib.num_threads(int(os.environ.get("QC_THREADS", "4")))
    S, X = read_xyz(os.path.join(ROOT, "structures", "design", f"{name}.xyz")); X = np.asarray(X, float)
    meta_f = os.path.join(DMD, f"{name}.json")
    meta = json.load(open(meta_f)) if os.path.exists(meta_f) else {}
    if stage == "scf":
        for tag in ("a", "b"):
            if tag in meta:
                continue
            t0 = time.time()
            if tag == "a":
                mf = t182.uks(S, X)
            else:
                S2, XI = read_xyz(os.path.join(ROOT, "structures", "electrical", f"{name}_T30_an.xyz"))
                assert list(S) == list(S2)
                g = t182.uks(S, np.asarray(XI, float)); dm0 = g.make_rdm1(); free(g)
                mf = t182.uks(S, X, dm0)
            np.save(os.path.join(DMD, f"{name}_{tag}.npy"), mf.make_rdm1())
            meta[tag] = {"E": float(mf.e_tot), "converged": bool(mf.converged), "s": round(time.time() - t0)}
            json.dump(meta, open(meta_f, "w"), indent=1); free(mf)
            print(name, "scf", tag, meta[tag], flush=True)
        return
    # td: reference SCF stored in a chkfile and the DF tensor on disk, so a
    # killed job does not repeat them; the Davidson runs in chunks of TD_CHUNK
    # cycles, restarting from the saved Ritz vectors (x0), up to 4 cycles in
    # total as in 182. A restarted Davidson is variational, so the chunked
    # result is an upper bound at least as tight as the uninterrupted one.
    from pyscf import gto, dft, lib as plib
    best = min(("a", "b"), key=lambda t: meta[t]["E"])
    chk = os.path.join(DMD, f"{name}_ref.chk"); cde = os.path.join(DMD, f"{name}_cderi.h5")
    vec = os.path.join(DMD, f"{name}_tdvec.npy"); st_f = os.path.join(DMD, f"{name}_td.json")
    t0 = time.time()
    m = gto.Mole(); m.atom = [(s_, tuple(x)) for s_, x in zip(S, X)]; m.unit = "Angstrom"
    m.basis = "def2-svp"; m.charge = -1; m.spin = 1; m.verbose = 4
    m.output = os.path.join(DMD, f"{name}_td.log"); m.max_memory = int(os.environ.get("QC_MEM_MB", "3500")); m.build()
    mf = dft.UKS(m).density_fit(); mf.xc = "pbe0"; mf.grids.level = 3; mf.conv_tol = 1e-8; mf.max_cycle = 100
    if os.path.exists(cde):
        mf.with_df._cderi = cde
    else:
        mf.with_df._cderi_to_save = cde
    if os.path.exists(chk) and "ref_E" in meta:
        mf.__dict__.update(plib.chkfile.load(chk, "scf")); mf.converged = True; mf.grids.build()
    else:
        mf.chkfile = chk; mf.kernel(np.load(os.path.join(DMD, f"{name}_{best}.npy")))
        if not mf.converged:
            mf = mf.newton(); mf.kernel(mf.make_rdm1())
        meta["ref_E"] = float(mf.e_tot); meta["ref_from"] = best; json.dump(meta, open(meta_f, "w"), indent=1)
    print(name, "td reference", meta["ref_E"], f"{time.time()-t0:.0f}s", flush=True)
    prog = json.load(open(st_f)) if os.path.exists(st_f) else {"cycles": 0}
    chunk = int(os.environ.get("TD_CHUNK", "2"))
    while prog["cycles"] < 4 and not prog.get("all_converged"):
        t1 = time.time()
        td = tdscf.TDA(mf); td.nstates = 12; td.conv_tol = 1e-4
        td.max_cycle = min(chunk, 4 - prog["cycles"])
        x0 = np.load(vec) if os.path.exists(vec) else None
        td.kernel(x0=None if x0 is None else list(x0))
        np.save(vec, np.array([np.hstack((xa.ravel(), xb.ravel())) for (xa, xb), _ in td.xy]))
        prog["cycles"] += td.max_cycle; prog["all_converged"] = bool(np.all(td.converged))
        prog["e_eV"] = [round(float(x) * HA, 4) for x in td.e]
        prog["f"] = [round(float(y), 4) for y in td.oscillator_strength()]
        json.dump(prog, open(st_f, "w"), indent=1)
        print(name, "td chunk", prog, f"{time.time()-t1:.0f}s", flush=True)
    st = [{"eV": round(x, 3), "nm": round(1239.84 / x, 1), "f": y} for x, y in zip(prog["e_eV"], prog["f"])]
    row = {"states": st, **t166.summarise(st, True), "E_default": meta["a"]["E"], "E_cross": meta["b"]["E"],
           "shift_default_minus_cross_eV": round((meta["a"]["E"] - meta["b"]["E"]) * HA, 3),
           "E_td_reference": meta["ref_E"], "davidson_cycles": prog["cycles"],
           "all_converged": prog.get("all_converged"), "note": "chunked Davidson (187), restarted from Ritz vectors"}
    d = json.load(open(OUT)); d.setdefault(name, {})["anion_n12_lowest"] = row; json.dump(d, open(OUT, "w"), indent=1)
    print(name, "anion_n12_lowest", {k: v for k, v in row.items() if k != "states"}, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
