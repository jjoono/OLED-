"""Second Xiao set: IZO, SiO2, Ta2O5 and ZrO2 films on Si, each fitted on its own.

    air / [roughness] / film d / native oxide (NTVE_JAW, D_OX) / Si (SI_JAW),   246-1000 nm, 45-75 deg

Stage A  transparent range (TR nm - 1000 nm), Cauchy index (for IZO with a constant k), every thickness of a wide
         grid imposed in turn.
Stage C  Kramers-Kronig-consistent dispersion: Gaussians every 0.1 eV from E_MIN to 7 eV, UV pole, eps_inf, and
         for IZO a Drude term (resistivity, scattering time; CompleteEASE's Drude(RT)).
           free      homogeneous
           rough     + effective-medium roughness layer
           graded    + roughness + (eps - 1) running linearly through the depth: top (1 - g), bottom (1 + g) x mean
           oxide     + roughness + interface oxide free
-> xo_fits.json"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import xo_load as L, gp_model as P
import ce_osc as osc
from scipy.optimize import least_squares, lsq_linear

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 246.0, 1000.0, 2
D_OX = 1.5; E_UV = 9.5; SMOOTH = 0.004; M_GRADE = 8
# per material: no absorption below E_MIN (eV); start of the range used in stage A (nm); Cauchy bounds; Drude
MAT = dict(ZrO2=dict(e_min=3.0, tr=600.0, n=(1.3, 2.6), drude=False), Ta2O5=dict(e_min=3.0, tr=600.0, n=(1.3, 2.7), drude=False),
           SiO2=dict(e_min=5.0, tr=450.0, n=(1.2, 1.8), drude=False), IZO=dict(e_min=2.4, tr=500.0, n=(1.5, 2.5), drude=True))
VARIANTS = ('free', 'rough', 'graded', 'oxide')


def basis(mat, wl):
    c = np.arange(MAT[mat]['e_min'], 7.01, 0.1); return P.KKBasis(wl, c, np.full(len(c), 0.16), E_UV)


def setup(name, lo=LO, hi=HI, step=STEP):
    d = L.load(name, lo, hi, step); wl = d['wl']; mat = L.material(name)
    return dict(d=d, wl=wl, E=P.HC / wl, ang=d['ang'], air=P.n_air(wl), ox=P.n_ox(wl), si=P.n_si(wl), kb=basis(mat, wl), meas=P.data_ncs(d), mat=mat)


def index(S, xd, drude=None):
    """xd = [einf, a_uv, amplitudes...]; drude = (log10 rho [ohm cm], tau [fs]) or None"""
    eps = S['kb'].eps(xd[2:], xd[1], xd[0])
    if drude is not None:
        e1, e2 = osc.drude_rt(S['E'], 10.0**drude[0], drude[1]); eps = eps + e1 + 1j * e2
    N = np.sqrt(eps + 0j); return np.where(N.imag < 0, -N, N)


def model(S, N, d, d_r=0.0, g=0.0, dox=D_OX):
    chi = N**2 - 1; m = M_GRADE if g != 0 else 1; lay = [np.sqrt(1 + (1 + g * (2 * (i + 0.5) / m - 1)) * chi) for i in range(m)]      # top first
    Ls = [S['air']] + ([P.bruggeman(lay[0], S['air'], 0.5)] if d_r > 0 else []) + lay + [S['ox'], S['si']]
    return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d / m] * m + [dox])


def stage_a(name):
    mat = L.material(name); c = MAT[mat]; S = setup(name, c['tr'], HI, 3); wl = S['wl']; out = []; kk = c['drude']
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 1j * (x[2] if kk else 0.0)
    B = ([c['n'][0], 0.0] + ([0.0] if kk else []), [c['n'][1], 0.3] + ([0.3] if kk else []))
    for d in np.r_[np.arange(5.0, 100.0, 2.5), np.arange(100.0, 400.1, 5.0)]:
        b = None
        for n0 in (c['n'][0] + 0.25 * (c['n'][1] - c['n'][0]), c['n'][0] + 0.7 * (c['n'][1] - c['n'][0])):
            r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [n0, 0.02] + ([0.02] if kk else []), bounds=B, x_scale='jac')
            if b is None or r.cost < b.cost: b = r
        out.append(dict(d=float(d), mse=float(P.mse_ncs(b.fun, len(b.x) + 1)), n800=float(b.x[0] + b.x[1] / 0.64), x=[float(v) for v in b.x]))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d']] + b['x'], bounds=([3] + B[0], [450] + B[1]), x_scale='jac')
    return dict(name=name, scan=[{k: v for k, v in o.items() if k != 'x'} for o in out], d=float(r.x[0]), cauchy=[float(v) for v in r.x[1:]], mse=float(P.mse_ncs(r.fun, len(r.x))), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    name, a_res, var = a
    S = setup(name); kb = S['kb']; nb = kb.n; wl = S['wl']; d0 = a_res['d']; c = MAT[S['mat']]; dr = c['drude']
    names = ['d'] + (['d_r'] if var in ('rough', 'graded', 'oxide') else []) + (['g'] if var == 'graded' else []) + (['dox'] if var == 'oxide' else []) + (['lrho', 'tau'] if dr else []); k = len(names)
    B = dict(d=(0.4 * d0, 2.0 * d0, d0), d_r=(0, 25, 2.0), g=(-0.5, 0.5, 0.02), dox=(0, 12, D_OX), lrho=(-4.5, -1.0, -3.2), tau=(0.5, 40.0, 5.0))
    m = wl > c['tr']; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[6.0, 500.0, np.full(nb, 30.0)])).x
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 6.0, 500.0, np.full(nb, 30.0)]
    def parts(x):
        v = dict(zip(names, x[:k])); return v, index(S, x[k:], (v['lrho'], v['tau']) if dr else None)
    def res(x, reg=True):
        v, N = parts(x); r = P.resid(model(S, N, v['d'], v.get('d_r', 0.0), v.get('g', 0.0), v.get('dox', D_OX)), S['meas'])
        return np.r_[r, SMOOTH * (D2 @ x[k + 2:])] if reg else r
    starts = [np.r_[[B[n][2] for n in names], xb]]
    if dr:
        for lr, t in ((-3.6, 8.0), (-2.8, 3.0)):
            s2 = starts[0].copy(); s2[names.index('lrho')] = lr; s2[names.index('tau')] = t; starts.append(s2)
    r = min((least_squares(res, np.clip(s_, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale='jac', max_nfev=250) for s_ in starts), key=lambda q: q.cost)
    v, N = parts(r.x); q = res(r.x, False).reshape(3, len(wl), len(S['ang']))
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    band = lambda a_, b_: float(1e3 * np.sqrt(np.mean(q[:, (wl >= a_) & (wl < b_), :]**2)))
    return dict(name=name, variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c_) for n, c_ in zip(names, ci[:k])},
                mse=float(P.mse_ncs(q.ravel(), len(r.x))), bands={'246-350': band(246, 350), '350-600': band(350, 600), '600-1000': band(600, 1001)},
                angle_rms=[float(1e3 * np.sqrt(np.mean(q[:, :, i]**2))) for i in range(len(S['ang']))],
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 300, 350, 400, 450, 550, 633, 800, 1000)})


def nk_of(r, wl):
    mat = L.material(r['name']); S = dict(kb=basis(mat, wl), E=P.HC / wl); k = len(r['names']); x = np.array(r['x']); v = r['struct']
    return index(S, x[k:], (v['lrho'], v['tau']) if MAT[mat]['drude'] else None)


def main():
    from multiprocessing import Pool
    with Pool(8) as pool:
        A = pool.map(stage_a, L.FILMS, chunksize=1); Ad = {a['name']: a for a in A}
        R = pool.map(fit, [(n, Ad[n], v) for n in L.FILMS for v in VARIANTS], chunksize=1)
    json.dump(dict(stage_a=A, fits=R, d_ox=D_OX), open(W + 'xo_fits.json', 'w'), indent=1)
    for a in A:
        b = min(a['scan'], key=lambda o: o['mse']); ok = [o['d'] for o in a['scan'] if o['mse'] < 1.5 * b['mse'] + 0.3]
        print('stage A %-14s d %6.1f nm, n(800) %.3f, MSE %5.2f | grid values within 1.5 x best: %s' % (a['name'], a['d'], a['n800'], a['mse'], ' '.join('%.0f' % d for d in ok)))
    print('%-14s %-7s %6s | %-17s | %-40s | %s' % ('film', 'variant', 'MSE', 'bands', 'd, d_r, g, dox [rho mOhm cm, tau fs]', 'n,k at 300 / 400 / 550 / 633 / 1000'))
    for r in R:
        v = r['struct']
        print('%-14s %-7s %6.2f | %-17s | %6.1f+-%.1f %4.1f %+.2f %4.1f %s | %s' % (r['name'], r['variant'], r['mse'], ' '.join('%5.1f' % t for t in r['bands'].values()), v['d'], r['ci'].get('d', 0), v.get('d_r', 0), v.get('g', 0), v.get('dox', D_OX),
              ('%.3f %.1f' % (1e3 * 10**v['lrho'], v['tau'])) if 'lrho' in v else '', '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('300', '400', '550', '633', '1000'))))


if __name__ == '__main__':
    main()
