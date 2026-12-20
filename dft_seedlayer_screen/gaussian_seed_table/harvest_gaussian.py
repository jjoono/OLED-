"""Read the Gaussian outputs back: E_b and Mulliken q(Ag1) per material.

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
