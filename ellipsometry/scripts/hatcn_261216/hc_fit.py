"""n,k of HATCN from the four bare films on Si (nominal 2 / 4 / 6 / 30 nm):

    air / HATCN d / native oxide (NTVE_JAW, D_OX) / Si (SI_JAW),   246-1000 nm, 45-65 deg

Stage A  HATCN30, 600-1000 nm, Cauchy index, every thickness imposed in turn.
Stage C  Kramers-Kronig-consistent dispersion (Gaussians every 0.06 eV from E_MIN to 5.6 eV, UV pole, eps_inf)
           30 alone      isotropic / uniaxial (out-of-plane (eps - 1) = s x in-plane) / roughness
           all four      one dispersion, a thickness per film (isotropic and uniaxial)
Check    the thin films with the n,k of HATCN30 alone, thickness only.
-> hatcn_fits.json"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import hc_load as L, gp_model as P, gp_grahil as GH
from scipy.optimize import least_squares, lsq_linear

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 246.0, 1000.0, 2
D_OX = float(_os.environ.get('HATCN_OX', '1.5')); E_UV = 8.0; SMOOTH = 0.004; E_STEP = 0.06
E_MIN = float(_os.environ.get('HATCN_E_MIN', '2.6'))      # no absorption below (eV)
CEN = np.arange(E_MIN, 5.61, E_STEP)


def basis(wl): return P.KKBasis(wl, CEN, np.full(len(CEN), 1.6 * E_STEP), E_UV)


def setup(sh, lo=LO, hi=HI, step=STEP):
    d = L.load(sh, lo, hi, step); wl = d['wl']
    return dict(d=d, wl=wl, ang=d['ang'], air=P.n_air(wl), ox=P.n_ox(wl), si=P.n_si(wl), kb=basis(wl), meas=P.data_ncs(d))


def model(S, N, d, s=1.0, d_r=0.0):
    if s == 1.0:
        Ls = [S['air']] + ([P.bruggeman(N, S['air'], 0.5)] if d_r > 0 else []) + [N, S['ox'], S['si']]
        return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d, D_OX])
    eo = N**2; ee = 1 + s * (eo - 1)
    return GH.ncs_uni(S['wl'], S['ang'], [S['air']**2, eo, S['ox']**2, S['si']**2], [S['air']**2, ee, S['ox']**2, S['si']**2], [d, D_OX])


def stage_a(sh='HATCN30'):
    S = setup(sh, 600.0, HI, 3); wl = S['wl']; out = []
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 0j; B = ([1.2, 0.0], [2.8, 0.3])
    for d in np.arange(5.0, 100.1, 1.0):
        b = None
        for n0 in (1.5, 1.9):
            r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [n0, 0.02], bounds=B, x_scale='jac')
            if b is None or r.cost < b.cost: b = r
        out.append(dict(d=float(d), mse=float(P.mse_ncs(b.fun, 3)), n800=float(b.x[0] + b.x[1] / 0.64)))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d'], b['n800'] - 0.03, 0.02], bounds=([2] + B[0], [150] + B[1]), x_scale='jac')
    return dict(scan=out, d=float(r.x[0]), cauchy=[float(r.x[1]), float(r.x[2])], mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    """sheets fitted together with one dispersion; var: 'free' | 'uniaxial' | 'rough'"""
    sheets, var, a_res = a; SS = [setup(sh) for sh in sheets]; kb = SS[0]['kb']; nb = kb.n; wl = SS[0]['wl']; ns = len(sheets)
    names = ['d_' + sh for sh in sheets] + (['s'] if var == 'uniaxial' else []) + (['d_r'] if var == 'rough' else []); k = len(names)
    d0 = [a_res['d'] if sh == 'HATCN30' else L.NOM[sh] * a_res['d'] / 30.0 for sh in sheets]
    lo_s = [0.2] * ns + ([0.3] if var == 'uniaxial' else []) + ([0.0] if var == 'rough' else []); hi_s = [120.0] * ns + ([1.8] if var == 'uniaxial' else []) + ([15.0] if var == 'rough' else [])
    x_s = d0 + ([1.0] if var == 'uniaxial' else []) + ([1.0] if var == 'rough' else [])
    m = wl > 600; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[5.0, 300.0, np.full(nb, 30.0)])).x
    lo = np.r_[lo_s, 1.0, 0.0, np.zeros(nb)]; hi = np.r_[hi_s, 5.0, 300.0, np.full(nb, 30.0)]; x0 = np.clip(np.r_[x_s, xb], lo + 1e-9, hi - 1e-9)
    def each(x):
        v = dict(zip(names, x[:k])); N = kb.N(x[k + 2:], x[k + 1], x[k])
        return [P.resid(model(S, N, v['d_' + sh], v.get('s', 1.0), v.get('d_r', 0.0)), S['meas']) for sh, S in zip(sheets, SS)]
    res = lambda x: np.r_[np.concatenate(each(x)), SMOOTH * np.sqrt(ns) * (D2 @ x[k + 2:])]
    starts = [x0]
    if var == 'uniaxial':                                   # more starts, thicker and flatter: the isotropic start can end in a local minimum
        for f_, s_ in ((1.15, 0.8), (1.25, 0.7), (1.35, 0.6), (1.25, 0.55), (1.1, 1.0)):
            x1 = x0.copy(); x1[:ns] *= f_; x1[ns] = s_; x1[k] = 1.0 + (x0[k] - 1.0) * 0.9; starts.append(np.clip(x1, lo + 1e-9, hi - 1e-9))
    r = min((least_squares(res, s_, bounds=(lo, hi), x_scale='jac', max_nfev=300) for s_ in starts), key=lambda q: q.cost); v = dict(zip(names, r.x[:k])); N = kb.N(r.x[k + 2:], r.x[k + 1], r.x[k]); parts = each(r.x)
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    kk = N.imag; ipk = int(np.argmax(kk))
    return dict(sheets=list(sheets), variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])},
                mse=float(P.mse_ncs(np.concatenate(parts), len(r.x))), mse_each={sh: float(P.mse_ncs(p, 1)) for sh, p in zip(sheets, parts)}, k_peak=[float(wl[ipk]), float(kk[ipk])],
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 280, 300, 320, 350, 400, 450, 550, 633, 800, 1000)})


def nk_of(r, wl):
    kb = basis(wl); k = len(r['names']); x = np.array(r['x']); return kb.N(x[k + 2:], x[k + 1], x[k])


def check(a):
    """a thin film with the optical constants of fit r: thickness only"""
    sh, r = a; S = setup(sh); N = nk_of(r, S['wl']); s = r['struct'].get('s', 1.0)
    q = least_squares(lambda x: P.resid(model(S, N, x[0], s), S['meas']), [L.NOM[sh]], bounds=([0.0], [60.0]), x_scale='jac')
    J = q.jac; ci = 1.645 * np.sqrt(np.linalg.pinv(J.T @ J)[0, 0] * np.sum(q.fun**2) / (q.fun.size - 1))
    return dict(sheet=sh, nk_from=r['variant'], d=float(q.x[0]), d_ci=float(ci), mse=float(P.mse_ncs(q.fun, 1)))


def main():
    from multiprocessing import Pool
    A = stage_a(); ok = [o['d'] for o in A['scan'] if o['mse'] < 1.5 * A['mse'] + 0.3]
    print('stage A HATCN30: d %.1f nm, n(800) %.3f, MSE %.2f | thicknesses within 1.5 x best: %s' % (A['d'], A['n800'], A['mse'], '%.0f-%.0f nm' % (min(ok), max(ok)) if ok else '-'))
    jobs = [(('HATCN30',), v, A) for v in ('free', 'uniaxial', 'rough')] + [(L.BARE, v, A) for v in ('free', 'uniaxial')]
    with Pool(5) as pool:
        R = pool.map(fit, jobs, chunksize=1)
        X = pool.map(check, [(sh, r) for r in R[:2] for sh in L.BARE[:3]], chunksize=1)
    json.dump(dict(stage_a=A, fits=R, check=X, e_min=E_MIN, d_ox=D_OX), open(W + 'hatcn_fits.json', 'w'), indent=1)
    print('%-10s %-9s %6s | %-34s | %-28s | %5s | %-9s | %s' % ('films', 'variant', 'MSE', 'MSE per film', 'thicknesses (nm)', 's', 'k peak', 'n,k at 300 / 400 / 550 / 633 / 800'))
    for r in R:
        v = r['struct']
        print('%-10s %-9s %6.2f | %-34s | %-28s | %5.2f | %3.0f %.2f | %s' % ('30' if len(r['sheets']) == 1 else 'all four', r['variant'], r['mse'], ' '.join('%5.2f' % t for t in r['mse_each'].values()), ' '.join('%5.2f' % v['d_' + sh] for sh in r['sheets']) + ('  rough %.1f' % v['d_r'] if 'd_r' in v else ''),
              v.get('s', 1.0), *r['k_peak'], '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('300', '400', '550', '633', '800'))))
    for x in X: print('check %-7s with n,k of HATCN30 (%s): d %.2f +- %.2f nm, MSE %.2f' % (x['sheet'], x['nk_from'], x['d'], x['d_ci'], x['mse']))


if __name__ == '__main__':
    main()
