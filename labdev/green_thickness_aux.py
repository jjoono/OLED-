"""Green devices with the auxiliary Al reflector: B3PyMPM (ETL) thickness scan at the target TAPC thickness (105 nm) and
two other TAPC values. Layout ray tracing without the goniometer geometry (azimuth-averaged profiles); the bare profile
and the three angular factors are compared with the measured means. Needs selectivity/data/inputs.npz
(extract_inputs.py with the group library). Run from labdev/:  python3 green_thickness_aux.py"""
import json, itertools, numpy as np
from multiprocessing import Pool
import green_joint_fit as GJ, simulate as SM, layout as LY
RA = 0.90; MB = np.array([1.0, 0.980, 0.931, 0.854, 0.768, 0.679, 0.554, 0.339, 0.162]); FM = {'bare': 1.016, 'hemisphere': 0.710, 'freeform': 0.865}
MM = {'hemisphere': np.array([1.0, 0.958, 0.859, 0.768, 0.547, 0.450, 0.266]), 'freeform': np.array([1.0, 0.943, 0.844, 0.732, 0.609, 0.524, 0.463])}
def run(a):
    etl, htl = a; PL = SM.planar_kernel(); KER = {'bare': PL, 'hemisphere': SM.lens_kernel('hemisphere'), 'freeform': SM.lens_kernel('green_freeform')}
    BTn = lambda K: K['BT'] / np.maximum(K['p'][:, None], 1e-15); ST, wq = GJ.stacks(etl, htl); out = dict(etl=etl, htl=htl)
    for nm, (t, hp) in {'bare': (0.7, 0.0), 'hemisphere': (1.4, 1.5), 'freeform': (1.4, 1.5)}.items():
        air = np.zeros((len(ST), 90))
        for jj, (P, R) in enumerate(ST):
            R = dict(R)
            for n in ('ITO_noAl', 'noITO_noAl'): R[n] = R[n] + (1 - R[n]) ** 2 * RA / (1 - R[n] * RA)
            eS, eP, sd = LY.mc(KER[nm], PL, R, P, t, hp, True, N=40000, seed=jj); air[jj] = eS @ BTn(KER[nm]) + eP @ BTn(PL)
        A = wq[:, None] * air; rl, fr = GJ.rel(A.sum(0) / GJ.dOm); out[nm] = dict(EQE=float(A.sum()), F=float(A.sum() / fr), rel=rl.tolist())
    return out
if __name__ == '__main__':
    grid = [(e, 105.0) for e in (42., 50., 55., 60., 65., 70., 75.)] + [(e, h) for e in (60., 65., 70.) for h in (85., 125.)]
    with Pool(4) as pool: res = pool.map(run, grid)
    json.dump(res, open('green_thickness_aux.json', 'w'), indent=1)
    print('ETL HTL | bare rms  F(bare hemi free) | rms hemi free (to 60 deg) | EQE hemi/bare free/bare   [measured F 1.016 0.710 0.865]')
    for r in res:
        rb = np.sqrt(np.mean((np.array(r['bare']['rel']) - MB) ** 2)); rm = [np.sqrt(np.mean((np.array(r[k]['rel'][:7]) - MM[k]) ** 2)) for k in MM]
        print('%3.0f %3.0f | %.3f  %.3f %.3f %.3f | %.3f %.3f | %.3f %.3f' % (r['etl'], r['htl'], rb, r['bare']['F'], r['hemisphere']['F'], r['freeform']['F'], rm[0], rm[1], r['hemisphere']['EQE'] / r['bare']['EQE'], r['freeform']['EQE'] / r['bare']['EQE']))
