"""Sensitivity test: auxiliary Al reflector behind a thin air gap on the device side of the substrate (as in the
measurement described by the author, 2026-12-20). The earlier layout model let the light that leaves through the
regions without the Al cathode be lost. Here those regions get the incoherent reflectance of {stack/air interface +
air gap + Al mirror}: R_eff = R + (1 - R)^2 Ra / (1 - R Ra), with Ra = 0.90 and no absorption in ITO/organics; the
lateral walk in the 70 um gap is neglected. Orange device, stored stacks (device.npz, layout_stacks.npz).
Run from labdev/:  python3 aux_reflector_test.py"""
import json, numpy as np, simulate as SM, layout as LY
dv = np.load('device.npz'); st = np.load('layout_stacks.npz'); L = dv['lam']; s = dv['s']; F = dv['F']; fsub = dv['f_sub']
Q = SM.Q; wq = Q * s * F * fsub / (Q * np.sum(s * F) + 1 - Q)
PL = SM.planar_kernel(); KER = {'bare': PL, 'hemisphere': SM.lens_kernel('hemisphere'), 'freeform': SM.lens_kernel('freeform')}
E = np.arange(91); dOm = 2 * np.pi * (np.cos(np.radians(E[:-1])) - np.cos(np.radians(E[1:]))); BTn = lambda K: K['BT'] / np.maximum(K['p'][:, None], 1e-15)
A10 = np.arange(0, 90, 10); out = {}
for Ra in (0.0, 0.90):
    for nm, t, hp in (('bare', 0.7, 0.0), ('hemisphere', 1.4, 1.5), ('freeform', 1.4, 1.5)):
        air = np.zeros((len(L), 90))
        for k in range(len(L)):
            R = {'pix': dv['R_pix'][k], **{n: st[n][k] for n in st.files}}
            for n in ('ITO_noAl', 'noITO_noAl'): R[n] = R[n] + (1 - R[n]) ** 2 * Ra / (1 - R[n] * Ra)
            eS, eP, sd = LY.mc(KER[nm], PL, R, dv['P'][k], t, hp, True, N=40000, seed=k)
            air[k] = eS @ BTn(KER[nm]) + eP @ BTn(PL)
        A = wq[:, None] * air; prof = A.sum(0) / dOm; i0 = prof[:5].mean(); rel = [1.0] + [float(prof[a - 3:a + 3].mean() / i0) for a in A10[1:]]
        eqe = float(A.sum()); fr = float(np.pi * (A[:, :5].sum(1) / dOm[:5].sum()).sum())
        out['%s|Ra%.2f' % (nm, Ra)] = dict(EQE=eqe, front=fr, F=eqe / fr, rel=rel)
        print('%-11s Ra %.2f  EQE %.2f%%  front %.2f%%  F %.3f  I(30,60) %.3f %.3f' % (nm, Ra, eqe * 100, fr * 100, eqe / fr, rel[3], rel[6]), flush=True)
json.dump(out, open('aux_reflector_test.json', 'w'), indent=1)
