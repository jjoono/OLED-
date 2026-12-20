"""Gaussian input package for the seed-layer summary table (+ NDP-9).

    python scripts/191_gaussian_seed_table_package.py   -> gaussian_seed_table/

One folder per material with
  <M>_Ag1_sp.gjf     single point on the exact complex geometry behind the table
                     -> E(complex), Mulliken q(Ag1)
  <M>_mol_sp.gjf     the molecule at the same (frozen) geometry -> E(molecule)
  opt/<M>_Ag1_opt.gjf  Ag-only relaxation (substrate frozen, code -1) started from
                     that geometry: shows how the site was obtained; converges in
                     a few steps for the PBE0-relaxed sites
  <M>_Ag1.xyz        the complex geometry
  original/          the Gaussian inputs that were actually run in the campaign
                     (stage-1 relaxation, site survey, E_b single points, Ag2, charges)
plus 00_Ag_atom/, RUN_ALL.bat and harvest_gaussian.py.
"""
import os, sys, shutil, importlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, ".."); sys.path.insert(0, HERE)
from pathgeom import read_xyz
ST = os.path.join(ROOT, "structures")
OUT = os.path.join(ROOT, "gaussian_seed_table")
GEN = os.environ.get("GEN_DIR")   # regenerated stage-1 / site-survey inputs (126, 131 write())

ROUTE_SP = "#P PBE1PBE/Def2SVP EmpiricalDispersion=GD3BJ SP SCF=(XQC,MaxCycle=128,VShift=300) NoSymm"
ROUTE_OPT = "#P PBE1PBE/Def2SVP EmpiricalDispersion=GD3BJ Opt=(MaxCycles=80) SCF=(XQC,MaxCycle=128,VShift=300) NoSymm"

# key, folder, complex source, Ag position (None: Ag is in the xyz), originals (relative to ROOT or GEN)
MATS = [
    ("HATCN", "01_HATCN", "HATCN_Ag1_deep.xyz", None,
     ["GEN:site_spread/HATCN/HATCN_1atop.gjf", "GEN:relax_sites/HATCN/HATCN_site.gjf",
      "eb_jobs/HATCN/HATCN_mol.gjf", "cluster_growth/HATCN_Ag2/HATCN_Ag2.gjf",
      "charge_jobs/HATCN_Ag1_svp/HATCN_Ag1_svp.gjf", "charge_jobs/HATCN_Ag2_svp/HATCN_Ag2_svp.gjf"]),
    ("F4TCNQ", "02_F4TCNQ", "F4TCNQ_Ag1_deep.xyz", None,
     ["GEN:relax_sites/F4TCNQ/F4TCNQ_site.gjf", "eb_jobs/F4TCNQ/F4TCNQ_mol.gjf",
      "cluster_growth/F4TCNQ_Ag2/F4TCNQ_Ag2.gjf",
      "charge_jobs/F4TCNQ_Ag1_svp/F4TCNQ_Ag1_svp.gjf", "charge_jobs/F4TCNQ_Ag2_svp/F4TCNQ_Ag2_svp.gjf"]),
    ("F6-TCNNQ", "03_F6-TCNNQ", "common/F6-TCNNQ.xyz", ("common_survey_xtb.json", "F6-TCNNQ", "lpF14"), []),
    ("p-bPPhenB", "04_p-bPPhenB", "pbPPhenB_Ag_chelate_pbe0.xyz", None,
     ["GEN:relax_sites/pbPPhenB/pbPPhenB_site.gjf", "eb_jobs/pbPPhenB/pbPPhenB_mol.gjf"]),
    ("Bphen", "05_Bphen", "Bphen_Ag_pbe0.xyz", None,
     ["GEN:relax_sites/Bphen/Bphen_site.gjf", "eb_jobs/Bphen/Bphen_mol.gjf"]),
    ("B3PyMPM", "06_B3PyMPM", "B3PyMPM_Ag_pbe0.xyz", None,
     ["GEN:relax_sites/B3PyMPM/B3PyMPM_site.gjf", "eb_jobs/B3PyMPM/B3PyMPM_mol.gjf"]),
    ("NPB", "07_NPB", "common/NPB.xyz", ("common_survey_xtb.json", "NPB", "bridge6"), []),
    ("MoOx (Mo3O9)", "08_MoOx_Mo3O9", "Mo3O9_Ag1_deep.xyz", None,
     ["oxide_sites/Mo3O9/Mo3O9_bridgeO_out.gjf", "GEN:relax_sites/Mo3O9/Mo3O9_site.gjf",
      "eb_jobs/Mo3O9/Mo3O9_mol.gjf", "cluster_growth/Mo3O9_Ag2/Mo3O9_Ag2.gjf",
      "charge_jobs/Mo3O9_Ag1_svp/Mo3O9_Ag1_svp.gjf", "charge_jobs/Mo3O9_Ag2_svp/Mo3O9_Ag2_svp.gjf"]),
    ("NDP-9", "09_NDP-9", "ndp9/NDP9.xyz", ("ndp9_direct.json", "survey", "atop10"), []),
]


def gjf(path, title, route, charge_mult, S, X, chk, freeze=None, nproc=8, mem=48):
    lines = [f"%Chk={chk}.chk", f"%NProcShared={nproc}", f"%Mem={mem}GB", route, "", title, "", charge_mult]
    for i, (s, x) in enumerate(zip(S, X)):
        if freeze is None:
            lines.append(f" {s:<2s}  {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}")
        else:
            lines.append(f" {s:<2s} {freeze(i, s):>2d} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}")
    open(path, "w", newline="\r\n").write("\n".join(lines) + "\n\n")


def complex_geom(src, agpos):
    S, X = read_xyz(os.path.join(ST, src)); X = np.asarray(X, float); S = list(S)
    if agpos:
        import json
        f, k, site = agpos
        d = json.load(open(os.path.join(ROOT, "runs", f)))
        pos = d[k]["sites"][site]["pos"]
        S, X = S + ["Ag"], np.vstack([X, pos])
    if "Ag" in S and S.index("Ag") != len(S) - 1:   # put Ag last
        i = S.index("Ag"); S = S[:i] + S[i + 1:] + ["Ag"]; X = np.vstack([np.delete(X, i, 0), X[i]])
    return S, X


def main():
    os.makedirs(OUT, exist_ok=True)
    d0 = os.path.join(OUT, "00_Ag_atom"); os.makedirs(d0, exist_ok=True)
    gjf(os.path.join(d0, "Ag_atom_sp.gjf"), "Ag atom, doublet", ROUTE_SP, "0 2", ["Ag"], [[0, 0, 0]], "Ag_atom_sp")
    os.makedirs(os.path.join(d0, "original"), exist_ok=True)
    shutil.copy(os.path.join(ROOT, "eb_jobs", "Ag_atom", "Ag_atom.gjf"), os.path.join(d0, "original", "Ag_atom.gjf"))
    for key, fold, src, agpos, originals in MATS:
        d = os.path.join(OUT, fold); os.makedirs(d, exist_ok=True)
        S, X = complex_geom(src, agpos)
        tag = fold.split("_", 1)[1]
        n = len(S)
        big = n >= 60
        npc, mem = (16, 96) if big else (8, 48)
        open(os.path.join(d, f"{tag}_Ag1.xyz"), "w").write(
            f"{n}\n{key} + Ag1, geometry used for the table (Ag last)\n"
            + "".join(f"{s} {x[0]:.8f} {x[1]:.8f} {x[2]:.8f}\n" for s, x in zip(S, X)))
        gjf(os.path.join(d, f"{tag}_Ag1_sp.gjf"), f"{key} + Ag1 single point at the table geometry",
            ROUTE_SP, "0 2", S, X, f"{tag}_Ag1_sp", nproc=npc, mem=mem)
        gjf(os.path.join(d, f"{tag}_mol_sp.gjf"), f"{key} molecule at the geometry it has in the complex",
            ROUTE_SP, "0 1", S[:-1], X[:-1], f"{tag}_mol_sp", nproc=npc, mem=mem)
        os.makedirs(os.path.join(d, "opt"), exist_ok=True)
        gjf(os.path.join(d, "opt", f"{tag}_Ag1_opt.gjf"), f"{key} Ag-only relaxation, substrate frozen (-1), Ag free (0)",
            ROUTE_OPT, "0 2", S, X, f"{tag}_Ag1_opt", freeze=lambda i, s: 0 if s == "Ag" else -1, nproc=npc, mem=mem)
        if originals:
            od = os.path.join(d, "original"); os.makedirs(od, exist_ok=True)
            for o in originals:
                p = os.path.join(GEN, o[4:]) if o.startswith("GEN:") else os.path.join(ROOT, o)
                if os.path.exists(p):
                    shutil.copy(p, os.path.join(od, os.path.basename(p)))
                else:
                    print("  missing original", o)
        print(f"{key:14s} {n:3d} atoms -> {fold}")
    open(os.path.join(OUT, "RUN_ALL.bat"), "w", newline="\r\n").write(BAT)
    open(os.path.join(OUT, "harvest_gaussian.py"), "w").write(HARVEST)


BAT = r"""@echo off
rem Runs every *.gjf in the numbered material folders with g16 (original\ copies are not run).
rem A job whose .out already ends in Normal termination is skipped, so it can be restarted.
setlocal enabledelayedexpansion
for /d %%d in (0*) do (
  for %%f in ("%%d\*.gjf") do (
    set done=0
    if exist "%%~dpnf.out" findstr /c:"Normal termination" "%%~dpnf.out" >nul && set done=1
    if !done!==0 (
      pushd "%%~dpf"
      echo running %%~nxf
      g16 "%%~nxf" "%%~nf.out"
      popd
    )
  )
)
"""

HARVEST = r'''"""Read the Gaussian outputs back: E_b and Mulliken q(Ag1) per material.

    python harvest_gaussian.py            (run inside gaussian_seed_table/)

E_b = E(molecule) + E(Ag atom) - E(complex), all from the last "SCF Done" line.
With EmpiricalDispersion=GD3BJ Gaussian 16 adds the D3 energy to the nuclear
repulsion, so "SCF Done" already includes it.
"""
import glob, os, re
HA = 27.211386
E_RE = re.compile(r"SCF Done:\s+E\(\S+\)\s*=\s*(-?\d+\.\d+)")


def last_e(p):
    if not p or not os.path.exists(p):
        return None
    t = open(p, errors="replace").read()
    e = E_RE.findall(t)
    return float(e[-1]) if e and "Normal termination" in t else None


def mulliken_last_atom(p):
    t = open(p, errors="replace").read()
    heads = [m.end() for m in re.finditer(r"Mulliken charges( and spin densities)?:", t)]
    if not heads:
        return None
    rows = []
    for line in t[heads[-1]:].splitlines()[2:]:
        q = line.split()
        if len(q) < 3 or not q[0].isdigit():
            break
        rows.append(float(q[2]))
    return rows[-1] if rows else None


ag = last_e(glob.glob("00_Ag_atom/Ag_atom_sp.out")[0] if glob.glob("00_Ag_atom/Ag_atom_sp.out") else None)
print(f"{'material':16s}{'E_b (eV)':>10s}{'q(Ag1)':>9s}   (Ag atom E = {ag})")
for d in sorted(glob.glob("[0-9][0-9]_*")):
    if d.startswith("00"):
        continue
    tag = d.split("_", 1)[1]
    cx = f"{d}/{tag}_Ag1_sp.out"; mo = f"{d}/{tag}_mol_sp.out"
    ec, em = last_e(cx), last_e(mo)
    eb = (em + ag - ec) * HA if None not in (ec, em, ag) else None
    q = mulliken_last_atom(cx) if os.path.exists(cx) else None
    print(f"{tag:16s}{(f'{eb:.3f}' if eb is not None else '-'):>10s}{(f'{q:+.3f}' if q is not None else '-'):>9s}")
'''

if __name__ == "__main__":
    main()
