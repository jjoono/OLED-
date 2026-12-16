"""Could the roughness layer of the ZrO2 fits be thickness non-uniformity inside the beam (5 x 5 mm pieces whose edge
and centre differ in thickness)?

A thickness spread inside the beam adds intensities, not fields: it lowers the degree of polarization
(N^2 + C^2 + S^2 < 1) where the film's response depends steeply on thickness; a roughness layer does not.
The films are refitted against N, C, S x sqrt(1 - measured depolarization) with
    rough      roughness layer only                      (what the .mod files hold)
    nonuni     thickness spread only (relative 1-sigma, Gaussian)
    both       both
and the depolarization each model predicts is compared with the measured one.   -> zro2_nonuni.json / .png"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import zr_load as L, zr_fit as F, gp_model as P
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, '')


def model(S, N, d, d_r, sig):
    Ls = [S['air']] + ([P.bruggeman(N, S['air'], 0.5)] if d_r > 0 else []) + [N, S['ox'], S['si']]; k = 1 if d_r > 0 else 0
    return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d, F.D_OX], sig, vary=[k], nodes=7)


def job(a):
    name, var, r0 = a; S = F.setup(name); kb = S['kb']; nb = kb.n; wl = S['wl']; meas = P.data_ncs(S['d'], with_dep=True)
    names = ['d'] + (['d_r'] if var in ('rough', 'both') else []) + (['sig'] if var in ('nonuni', 'both') else []); k = len(names)
    B = dict(d=(30, 120, r0['struct']['d'] + (0 if 'd_r' in names else 0.5 * r0['struct']['d_r'])), d_r=(0, 30, r0['struct']['d_r']), sig=(0, 0.3, 0.03))
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 6.0, 500.0, np.full(nb, 30.0)]
    x0 = np.clip(np.r_[[B[n][2] for n in names], r0['x'][2:]], lo + 1e-9, hi - 1e-9); D2 = np.diff(np.eye(nb), 2, axis=0)
    def mod(x):
        v = dict(zip(names, x[:k])); return model(S, kb.N(x[k + 2:], x[k + 1], x[k]), v['d'], v.get('d_r', 0.0), v.get('sig', 0.0))
    res = lambda x, reg=True: np.r_[P.resid(mod(x), meas), F.SMOOTH * (D2 @ x[k + 2:])] if reg else P.resid(mod(x), meas)
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=250); v = dict(zip(names, r.x[:k])); m = mod(r.x); N = kb.N(r.x[k + 2:], r.x[k + 1], r.x[k])
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    dep = 100 * (1 - (m[0]**2 + m[1]**2 + m[2]**2)); dm = S['d']['dep']; uv = wl < 350
    return dict(name=name, variant=var, mse=float(P.mse_ncs(res(r.x, False), len(r.x))), struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])}, n550=float(np.interp(550, wl, N.real)),
                dep_model_uv=float(dep[uv].mean()), dep_meas_uv=float(np.nanmean(dm[uv])), dep_model_vis=float(dep[~uv].mean()), dep_meas_vis=float(np.nanmean(dm[~uv])),
                dep_corr=float(np.corrcoef(dep.ravel(), np.nan_to_num(dm).ravel())[0, 1]) if dep.std() > 1e-9 else 0.0, wl=wl.tolist(), dep=dep[:, 3].tolist(), dep_meas=np.nan_to_num(dm[:, 3]).tolist())


def main():
    from multiprocessing import Pool
    J = json.load(open(W + 'zro2_fits.json')); R = {r['name']: r for r in J['fits'] if r['variant'] == 'rough'}
    with Pool(8) as pool: out = pool.map(job, [(n, v, R[n]) for n in L.FILMS for v in ('rough', 'nonuni', 'both')], chunksize=1)
    json.dump([{k: v for k, v in o.items() if k not in ('wl', 'dep', 'dep_meas')} for o in out], open(W + 'zro2_nonuni.json', 'w'), indent=1)
    print('%-4s | rough: MSE  d    d_r | nonuni: MSE  d   sig%% | both: MSE  d    d_r  sig%% (+-) | depol %% < 350 nm: measured, model(both) | corr | n550 rough / both' % 'film')
    for n in L.FILMS:
        a, b, c = [[o for o in out if o['name'] == n and o['variant'] == v][0] for v in ('rough', 'nonuni', 'both')]
        print('%-4s | %5.2f %5.1f %4.1f | %5.2f %5.1f %4.1f | %5.2f %5.1f %4.1f %4.1f (%.1f) | %4.1f %4.1f | %4.2f | %.3f / %.3f' % (n, a['mse'], a['struct']['d'], a['struct']['d_r'], b['mse'], b['struct']['d'], 100 * b['struct']['sig'],
              c['mse'], c['struct']['d'], c['struct']['d_r'], 100 * c['struct']['sig'], 100 * c['ci']['sig'], c['dep_meas_uv'], c['dep_model_uv'], c['dep_corr'], a['n550'], c['n550']))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
    for a_, n in zip(ax, ('1_1', '3_4', '3_2')):
        c = [o for o in out if o['name'] == n and o['variant'] == 'both'][0]
        a_.plot(c['wl'], c['dep_meas'], 'k.', ms=2, label='measured, 75 deg'); a_.plot(c['wl'], c['dep'], 'C3', label='model: spread %.1f %% of the thickness' % (100 * c['struct']['sig']))
        a_.set_title('ZrO2 %s: depolarization (%%)' % n); a_.set_xlabel('wavelength (nm)'); a_.legend(fontsize=8); a_.grid(alpha=0.3); a_.set_ylim(-5, 30)
    fig.tight_layout(); fig.savefig(W + 'zro2_nonuni.png', dpi=130)


if __name__ == '__main__':
    main()
