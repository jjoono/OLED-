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
    best = min(("a", "b"), key=lambda t: meta[t]["E"])
    t0 = time.time()
    mf = t182.uks(S, X, np.load(os.path.join(DMD, f"{name}_{best}.npy")))
    td = tdscf.TDA(mf); td.nstates = 12; td.conv_tol = 1e-4; td.max_cycle = 4; td.kernel()
    e = np.array(td.e) * HA; f = np.array(td.oscillator_strength())
    st = [{"eV": round(float(x), 3), "nm": round(1239.84 / float(x), 1), "f": round(float(y), 4)} for x, y in zip(e, f)]
    row = {"states": st, **t166.summarise(st, True), "E_default": meta["a"]["E"], "E_cross": meta["b"]["E"],
           "shift_default_minus_cross_eV": round((meta["a"]["E"] - meta["b"]["E"]) * HA, 3),
           "E_td_reference": float(mf.e_tot), "seconds_td": round(time.time() - t0)}
    d = json.load(open(OUT)); d.setdefault(name, {})["anion_n12_lowest"] = row; json.dump(d, open(OUT, "w"), indent=1)
    print(name, "anion_n12_lowest", {k: v for k, v in row.items() if k != "states"}, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
