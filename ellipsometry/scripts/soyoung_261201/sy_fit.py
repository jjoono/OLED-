"""ASCL_0 / 20 / 50 / 100: films of ~40 nm on Si that differ only in doping concentration.

    air / film d / native oxide (NTVE_JAW, D_OX) / Si (SI_JAW)

Stage A  650-1000 nm, Cauchy index without absorption: every thickness from 15 to 80 nm imposed in turn
         (how well do the seven angles fix the thickness of a 40 nm film on their own?).
Stage C  246-1000 nm, Kramers-Kronig-consistent dispersion (Gaussians on a fixed grid, UV pole, eps_inf),
         with no absorption below E_MIN (k = 0 in the transparent range):
           free      thickness free
           d40       thickness held at 40 nm
           uniaxial  out-of-plane (eps - 1) scaled by s, thickness free
           rough     effective-medium roughness layer added
Then the doping series: is the 20 % and the 50 % film an effective-medium mixture of the 0 % and the
100 % film (Bruggeman, volume fraction and thickness fitted)?   -> soyoung_fits.json"""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
ELLIPS_OUT  = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sy_load as L, gp_model as P, gp_grahil as GH
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 246.0, 1000.0, 2
D_OX = 1.5
E_UV = 8.0; SMOOTH = 0.004; E_STEP = 0.06                    # 0.12 eV steps leave twice the UV residual
# No absorption is allowed below E_MIN: a 40 nm film cannot tell k ~ 0.01 from thickness, index and anisotropy in
# its transparent range, and a dispersion that may absorb anywhere fills the gap with a weak k that the data do
# not ask for.  The limits are where forcing k = 0 costs nothing in MSE (620 nm; 477 nm for ASCL_100).
E_MIN = {'ASCL_0': 2.1, 'ASCL_20': 2.1, 'ASCL_50': 2.1, 'ASCL_100': 2.7}
K_ZERO_FROM = {k: P.HC / (v - 0.1) for k, v in E_MIN.items()}   # nm


def basis(sh, wl):
    c = np.arange(E_MIN[sh], 5.61, E_STEP); return P.KKBasis(wl, c, np.full(len(c), 1.6 * E_STEP), E_UV)


def setup(sh, lo=LO, hi=HI, step=STEP):
    d = L.load(sh, lo, hi, step); wl = d['wl']
    return dict(d=d, wl=wl, ang=d['ang'], air=P.n_air(wl), ox=P.n_ox(wl), si=P.n_si(wl), kb=basis(sh, wl), meas=P.data_ncs(d))


def model(S, N, d, s=1.0, d_r=0.0):
    if s == 1.0:
        Ls = [S['air']] + ([P.bruggeman(N, S['air'], 0.5)] if d_r > 0 else []) + [N, S['ox'], S['si']]
        return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d, D_OX])
    eo = N**2; ee = 1 + s * (eo - 1)
    return GH.ncs_uni(S['wl'], S['ang'], [S['air']**2, eo, S['ox']**2, S['si']**2], [S['air']**2, ee, S['ox']**2, S['si']**2], [d, D_OX])


def stage_a(sh):
    S = setup(sh, 650.0, HI, 3); wl = S['wl']; out = []
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 0j
    for d in np.arange(15.0, 80.1, 1.0):
        r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [1.75, 0.02], bounds=([1.2, 0.0], [2.6, 0.3]), x_scale='jac')
        out.append(dict(d=float(d), mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[0] + r.x[1] / 0.64)))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d'], 1.75, 0.02], bounds=([10, 1.2, 0.0], [90, 2.6, 0.3]), x_scale='jac')
    J = r.jac; ci = 1.645 * np.sqrt(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - 3))
    return dict(sheet=sh, scan=out, d=float(r.x[0]), d_ci=float(ci[0]), cauchy=[float(r.x[1]), float(r.x[2])], mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    sh, a_res, var = a
    S = setup(sh); kb = S['kb']; nb = kb.n; wl = S['wl']
    names = ([] if var == 'd40' else ['d']) + (['s'] if var == 'uniaxial' else []) + (['d_r'] if var == 'rough' else []); k = len(names)
    B = dict(d=(10, 90, a_res['d']), s=(0.5, 1.6, 1.0), d_r=(0, 15, 2.0))
    from scipy.optimize import lsq_linear
    m = wl > 650; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[4.0, 300.0, np.full(nb, 20.0)])).x
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 4.0, 300.0, np.full(nb, 20.0)]
    x0 = np.clip(np.r_[[B[n][2] for n in names], xb], lo + 1e-9, hi - 1e-9)
    def parts(x):
        v = dict(zip(names, x[:k])); v.setdefault('d', 40.0); return v, kb.N(x[k + 2:], x[k + 1], x[k])
    def res(x, reg=True):
        v, N = parts(x); r = P.resid(model(S, N, v['d'], v.get('s', 1.0), v.get('d_r', 0.0)), S['meas'])
        return np.r_[r, SMOOTH * (D2 @ x[k + 2:])] if reg else r
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=200)
    v, N = parts(r.x); q = res(r.x, False).reshape(3, len(wl), len(S['ang']))
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    band = lambda a_, b_: float(1e3 * np.sqrt(np.mean(q[:, (wl >= a_) & (wl < b_), :]**2)))
    return dict(sheet=sh, variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])},
                mse=float(P.mse_ncs(q.ravel(), len(r.x))), bands={'246-350': band(246, 350), '350-650': band(350, 650), '650-1000': band(650, 1001)},
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 300, 350, 400, 450, 500, 550, 633, 800, 1000)})


def nk_of(r, wl):
    kb = basis(r['sheet'], wl); k = len(r['names']); x = np.array(r['x']); return kb.N(x[k + 2:], x[k + 1], x[k])


def mixture(a):
    """the film of `sh` as Bruggeman(N_100, N_0, f) with f and thickness fitted"""
    sh, r0, r1 = a; S = setup(sh); N0, N1 = nk_of(r0, S['wl']), nk_of(r1, S['wl'])
    r = least_squares(lambda x: P.resid(model(S, P.bruggeman(N1, N0, x[0]), x[1]), S['meas']), [0.3, 40.0], bounds=([0, 10], [1, 90]), x_scale='jac')
    return dict(sheet=sh, f_100=float(r.x[0]), d=float(r.x[1]), mse=float(P.mse_ncs(r.fun, 2)))


def main():
    from multiprocessing import Pool
    with Pool(8) as pool:
        A = pool.map(stage_a, L.SHEETS); Ad = {a['sheet']: a for a in A}
        R = pool.map(fit, [(sh, Ad[sh], v) for sh in L.SHEETS for v in ('free', 'd40', 'uniaxial', 'rough')])
        pick = lambda sh, v: [r for r in R if r['sheet'] == sh and r['variant'] == v][0]
        Mx = pool.map(mixture, [(sh, pick('ASCL_0', 'free'), pick('ASCL_100', 'free')) for sh in ('ASCL_20', 'ASCL_50')])
    json.dump(dict(stage_a=A, fits=R, mixture=Mx), open(W + 'soyoung_fits.json', 'w'), indent=1)
    for a in A:
        ok = [o['d'] for o in a['scan'] if o['mse'] < 1.5 * a['mse'] + 0.3]
        print('stage A %-9s d %.1f +- %.1f nm, n(800) %.3f, MSE %.2f | thicknesses within 1.5 x the best MSE: %.0f-%.0f nm' % (a['sheet'], a['d'], a['d_ci'], a['n800'], a['mse'], min(ok), max(ok)))
    print('%-9s %-9s %6s | %-22s | %-14s | %s' % ('sheet', 'variant', 'MSE', 'bands', 'd, s, d_r', 'n,k at 300 / 400 / 550 / 633 / 800'))
    for r in R:
        v = r['struct']
        print('%-9s %-9s %6.2f | %-22s | %5.1f+-%.1f %4.2f %4.1f | %s' % (r['sheet'], r['variant'], r['mse'], ' '.join('%5.1f' % b for b in r['bands'].values()), v['d'], r['ci'].get('d', 0), v.get('s', 1), v.get('d_r', 0),
              '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('300', '400', '550', '633', '800'))))
    for m in Mx: print('mixture %s: 100 %%-film fraction %.2f, d %.1f nm, MSE %.1f (its own free fit: %.1f)' % (m['sheet'], m['f_100'], m['d'], m['mse'], pick(m['sheet'], 'free')['mse']))


if __name__ == '__main__':
    main()
