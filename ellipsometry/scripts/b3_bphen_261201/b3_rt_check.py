"""Are the ellipsometry data of the Cs2CO3-doped films compatible with the absorption that an R/T inversion of
(nominally) the same films gave, k = 0.02-0.05 between 420 and 880 nm?

The R/T k (read off the figure, coarse) is added to the film's in-plane k as f x k_RT; everything else
(thickness, dispersion, anisotropy) is refitted.  f = 0: this session's fit; f = 1: the R/T absorption in full;
f free: the share of it that the ellipsometry asks for.   -> b3_rt_check.json"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import b3_load as L, b3_fit as F, gp_model as P
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, '')
WLK = [246, 330, 360, 390, 420, 450, 500, 550, 600, 650, 700, 750, 800, 880, 1000]
K_RT = dict(B3=[0, 0, 0.055, 0.070, 0.037, 0.021, 0.032, 0.034, 0.037, 0.038, 0.037, 0.036, 0.036, 0.040, 0.043],
            Bphen=[0, 0, 0.063, 0.050, 0.037, 0.034, 0.020, 0.020, 0.022, 0.024, 0.030, 0.039, 0.047, 0.053, 0.058])
K_RT = {k: np.array(v) * np.array([0, 0, 0, 0] + [1] * 11) for k, v in K_RT.items()}        # used from 420 nm only (the R/T result's own confidence limit)
VAR = dict(B3_cs_1='uniaxial', B3_cs_2='uniaxial', Bphen_cs_1='free', Bphen_cs_2='free')


def job(a):
    sh, r0, mode = a; S = F.setup(sh); kb = S['kb']; wl = S['wl']; names = r0['names']; k = len(names)
    kadd = np.interp(wl, WLK, K_RT['B3' if sh.startswith('B3') else 'Bphen']); nb = kb.n; D2 = np.diff(np.eye(nb), 2, axis=0)
    def res(x, reg=True):
        f = x[0] if mode == 'free' else float(mode); y = x[1:] if mode == 'free' else x; v = dict(zip(names, y[:k]))
        N = kb.N(y[k + 2:], y[k + 1], y[k]) + 1j * f * kadd
        r = P.resid(F.model(S, N, v['d'], v.get('s', 1.0)), S['meas']); return np.r_[r, F.SMOOTH * (D2 @ y[k + 2:])] if reg else r
    d0 = L.D_NOM[sh]; B = dict(d=(0.2 * d0, 2 * d0), s=(0.4, 1.6))
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 4.0, 300.0, np.full(nb, 20.0)]; x0 = np.array(r0['x'])
    if mode == 'free': lo, hi, x0 = np.r_[0.0, lo], np.r_[3.0, hi], np.r_[0.3, x0]
    r = least_squares(res, np.clip(x0, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale='jac', max_nfev=200)
    y = r.x[1:] if mode == 'free' else r.x; q = res(r.x, False); N = kb.N(y[k + 2:], y[k + 1], y[k])
    out = dict(sheet=sh, mode=mode, f=float(r.x[0]) if mode == 'free' else float(mode), mse=float(P.mse_ncs(q, len(r.x))), d=float(y[0]), s=float(y[1]) if 's' in names else 1.0,
               k_basis_600=float(np.interp(600, wl, N.imag)), k_total={str(w): float(np.interp(w, wl, N.imag) + out_f * np.interp(w, WLK, K_RT['B3' if sh.startswith('B3') else 'Bphen'])) for out_f in [float(r.x[0]) if mode == 'free' else float(mode)] for w in (450, 550, 650, 800)})
    if mode == 'free':
        J = r.jac; out['f_ci'] = float(1.645 * np.sqrt(np.linalg.pinv(J.T @ J)[0, 0] * np.sum(r.fun**2) / (r.fun.size - r.x.size)))
    return out


def main():
    from multiprocessing import Pool
    J = json.load(open(W + 'b3_fits.json')); R = {(r['sheet'], r['variant']): r for r in J['fits']}
    with Pool(8) as pool: out = pool.map(job, [(sh, R[(sh, VAR[sh])], m) for sh in L.DOPED for m in ('0', '0.5', '1', 'free')], chunksize=1)
    json.dump(out, open(W + 'b3_rt_check.json', 'w'), indent=1)
    print('%-11s %-5s %5s %7s %7s %5s | total k at 450 / 550 / 650 / 800' % ('sheet', 'mode', 'f', 'MSE', 'd', 's'))
    for o in out: print('%-11s %-5s %5.2f %7.2f %7.1f %5.2f | ' % (o['sheet'], o['mode'], o['f'], o['mse'], o['d'], o['s']) + ' '.join('%.4f' % v for v in o['k_total'].values()) + ('   f +- %.3f' % o['f_ci'] if 'f_ci' in o else ''))


if __name__ == '__main__':
    main()
