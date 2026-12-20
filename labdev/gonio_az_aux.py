"""Fig. 6 ray tracing with the auxiliary Al reflector used in the measurement (Al plate of the substrate size behind a
~70 um air gap on the device side). Regions of the back face without the Al cathode get the incoherent reflectance of
{stack/air + gap + Al}: R_eff = R + (1 - R)^2 Ra / (1 - R Ra), Ra = 0.90; absorption in ITO/organics and the lateral
walk in the gap are neglected. Everything else as in gonio_az.py (goniometer geometry, lattice orientation).
Stacks: stored files only (the material data are not in this checkout):
  orange  device.npz / layout_stacks.npz (nominal stack)
  green   device_green_etl60.npz / layout_stacks_green_etl60.npz (B3PyMPM 60 nm, TAPC 105 nm) or the nominal 42/105 files
Usage: python3 gonio_az_aux.py orange|green60|green42|green:ETL:HTL out.json [NCH] [Ra]"""
import sys, types, json, numpy as np
import os
if not os.path.exists('../selectivity/data/inputs.npz'):      # stored stacks can be used without the material data
    sel = types.ModuleType('sel'); sel.cps2 = None; sel.D = {}; sys.modules['sel'] = sel
import simulate as SM
import gonio_az as GZ
RA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.90; NCH = int(sys.argv[3]) if len(sys.argv) > 3 else 10; N = 300000
which = sys.argv[1]; PL = SM.planar_kernel()
if which.startswith('green:'):                      # e.g. green:65:105 -> stack computed from the material data, 20 nm spectral grid
    import green_joint_fit as GJ
    ST0, WQ0 = GJ.stacks(*[float(v) for v in which.split(':')[1:]])
    which = 'green42'
else: ST0 = None
dvf, stf, ff = {'orange': ('device.npz', 'layout_stacks.npz', 'freeform'), 'green60': ('device_green_etl60.npz', 'layout_stacks_green_etl60.npz', 'green_freeform'),
                'green42': ('device_green.npz', 'layout_stacks_green.npz', 'green_freeform')}[which]
dv = np.load(dvf); stk = np.load(stf); wq0 = SM.Q * dv['s'] * dv['F'] * dv['f_sub'] / (SM.Q * np.sum(dv['s'] * dv['F']) + 1 - SM.Q)
ks = [k for k in range(0, len(dv['lam']), 2) if wq0[k] > 1e-3 * wq0.max()]; wq = wq0[ks] * wq0.sum() / wq0[ks].sum()
def aux(R): return R + (1 - R) ** 2 * RA / (1 - R * RA)
ST = [(dv['P'][k], {'pix': dv['R_pix'][k], **{n: (aux(stk[n][k]) if n.endswith('noAl') else stk[n][k]) for n in stk.files}}) for k in ks]
if ST0 is not None: wq = WQ0; ST = [(P, {n: (aux(v) if n.endswith('noAl') else v) for n, v in R.items()}) for P, R in ST0]
KS = {'hemisphere': GZ.load_abs('hemisphere'), 'freeform': GZ.load_abs(ff)}
cases = [('bare', None, 0.7, 0.0, 0.0)] + [(nm, KS[nm], 1.4, 1.5, b) for nm in KS for b in (0.0, 30.0)]
res = dict(stack=sys.argv[1], Ra=RA, N=N * NCH)
for nm, K, t, hp, beta in cases:
    L = 0; H = 0
    for c in range(NCH):
        for j, (P, R) in enumerate(ST):
            Lj, Hj = GZ.mc_abs(K, PL, R, P, t, hp, np.radians(beta), N, seed=1000 * c + 10 + j); L = L + wq[j] * Lj / NCH; H = H + wq[j] * Hj / NCH
    key = f'{nm}|beta{beta:g}'; res[key] = dict(EQE=float(L.sum()), L=L.tolist(), H=H.tolist(), scans=GZ.scan_all(L, H, t))
    pe = [s['PE'] for s in res[key]['scans'].values()]
    print(f'{key}: EQE {L.sum()*100:.2f}%  F mean {np.mean(pe):.3f} ({min(pe):.3f}-{max(pe):.3f})', flush=True)
    json.dump(res, open(sys.argv[2], 'w'))
