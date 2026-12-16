"""ZrO2 films (50-70 nm expected) on Si:   air / [roughness] / ZrO2 d / native oxide (NTVE_JAW, D_OX) / Si (SI_JAW),  246-1000 nm.

Stage A  600-1000 nm, Cauchy index, every thickness from 20 to 200 nm imposed in turn (is the thickness unique?).
Stage C  Kramers-Kronig-consistent dispersion (Gaussians every 0.1 eV from E_MIN to 7 eV, UV pole, eps_inf)
           free      homogeneous, isotropic
           rough     + effective-medium roughness layer
           graded    + roughness + (eps - 1) running linearly through the depth: top (1 - g), bottom (1 + g) x mean
           oxide     + roughness + interface oxide thickness free
           uniaxial  out-of-plane (eps - 1) = s x in-plane
-> zro2_fits.json"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import zr_load as L, gp_model as P, gp_grahil as GH
from scipy.optimize import least_squares, lsq_linear

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 246.0, 1000.0, 2
D_OX = 1.5; E_UV = 9.5; SMOOTH = 0.004; M_GRADE = 8
E_MIN = float(_os.environ.get('ZRO2_E_MIN', '3.0'))          # no absorption below (eV)
CEN = np.arange(E_MIN, 7.01, 0.1); WID = np.full(len(CEN), 0.16)
VARIANTS = ('free', 'rough', 'graded', 'oxide', 'uniaxial')


def basis(wl): return P.KKBasis(wl, CEN, WID, E_UV)


def setup(name, lo=LO, hi=HI, step=STEP):
    d = L.load(name, lo, hi, step); wl = d['wl']
    return dict(d=d, wl=wl, ang=d['ang'], air=P.n_air(wl), ox=P.n_ox(wl), si=P.n_si(wl), kb=basis(wl), meas=P.data_ncs(d))


def model(S, N, d, s=1.0, d_r=0.0, g=0.0, dox=D_OX):
    if s != 1.0:
        eo = N**2; ee = 1 + s * (eo - 1)
        return GH.ncs_uni(S['wl'], S['ang'], [S['air']**2, eo, S['ox']**2, S['si']**2], [S['air']**2, ee, S['ox']**2, S['si']**2], [d, dox])
    chi = N**2 - 1; m = M_GRADE if g != 0 else 1; lay = [np.sqrt(1 + (1 + g * (2 * (i + 0.5) / m - 1)) * chi) for i in range(m)]      # top first
    Ls = [S['air']] + ([P.bruggeman(lay[0], S['air'], 0.5)] if d_r > 0 else []) + lay + [S['ox'], S['si']]
    return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d / m] * m + [dox])


def stage_a(name):
    S = setup(name, 600.0, HI, 3); wl = S['wl']; out = []
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 0j; B = ([1.3, 0.0], [2.6, 0.3])
    for d in np.arange(20.0, 200.1, 2.0):
        b = None
        for n0 in (1.6, 2.0):
            r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [n0, 0.02], bounds=B, x_scale='jac')
            if b is None or r.cost < b.cost: b = r
        out.append(dict(d=float(d), mse=float(P.mse_ncs(b.fun, 3)), n800=float(b.x[0] + b.x[1] / 0.64)))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d'], b['n800'] - 0.03, 0.02], bounds=([10] + B[0], [250] + B[1]), x_scale='jac')
    J = r.jac; ci = 1.645 * np.sqrt(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - 3))
    return dict(name=name, scan=out, d=float(r.x[0]), d_ci=float(ci[0]), cauchy=[float(r.x[1]), float(r.x[2])], mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    name, a_res, var = a
    S = setup(name); kb = S['kb']; nb = kb.n; wl = S['wl']; d0 = a_res['d']
    names = ['d'] + (['s'] if var == 'uniaxial' else []) + (['d_r'] if var in ('rough', 'graded', 'oxide') else []) + (['g'] if var == 'graded' else []) + (['dox'] if var == 'oxide' else []); k = len(names)
    B = dict(d=(0.4 * d0, 2.0 * d0, d0), s=(0.5, 1.6, 1.0), d_r=(0, 25, 2.0), g=(-0.5, 0.5, 0.02), dox=(0, 12, D_OX))
    m = wl > 600; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[6.0, 500.0, np.full(nb, 30.0)])).x
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 6.0, 500.0, np.full(nb, 30.0)]
    x0 = np.clip(np.r_[[B[n][2] for n in names], xb], lo + 1e-9, hi - 1e-9)
    def parts(x): return dict(zip(names, x[:k])), kb.N(x[k + 2:], x[k + 1], x[k])
    def res(x, reg=True):
        v, N = parts(x); r = P.resid(model(S, N, v['d'], v.get('s', 1.0), v.get('d_r', 0.0), v.get('g', 0.0), v.get('dox', D_OX)), S['meas'])
        return np.r_[r, SMOOTH * (D2 @ x[k + 2:])] if reg else r
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=250)
    v, N = parts(r.x); q = res(r.x, False).reshape(3, len(wl), len(S['ang']))
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    band = lambda a_, b_: float(1e3 * np.sqrt(np.mean(q[:, (wl >= a_) & (wl < b_), :]**2)))
    return dict(name=name, variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])},
                mse=float(P.mse_ncs(q.ravel(), len(r.x))), bands={'246-350': band(246, 350), '350-600': band(350, 600), '600-1000': band(600, 1001)},
                angle_rms=[float(1e3 * np.sqrt(np.mean(q[:, :, i]**2))) for i in range(len(S['ang']))],
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 275, 300, 350, 400, 450, 550, 633, 800, 1000)})


def nk_of(r, wl):
    kb = basis(wl); k = len(r['names']); x = np.array(r['x']); return kb.N(x[k + 2:], x[k + 1], x[k])


def main():
    from multiprocessing import Pool
    with Pool(8) as pool:
        A = pool.map(stage_a, L.FILMS, chunksize=1); Ad = {a['name']: a for a in A}
        R = pool.map(fit, [(n, Ad[n], v) for n in L.FILMS for v in VARIANTS], chunksize=1)
    json.dump(dict(stage_a=A, fits=R, e_min=E_MIN, d_ox=D_OX), open(W + 'zro2_fits.json', 'w'), indent=1)
    for a in A:
        ok = [o['d'] for o in a['scan'] if o['mse'] < 1.5 * a['mse'] + 0.3]
        print('stage A %-4s d %6.1f +- %.1f nm, n(800) %.3f, MSE %5.2f | within 1.5 x best: %s' % (a['name'], a['d'], a['d_ci'], a['n800'], a['mse'], '%.0f-%.0f nm' % (min(ok), max(ok)) if ok else '-'))
    print('%-4s %-8s %6s | %-17s | %-34s | %s' % ('film', 'variant', 'MSE', 'bands', 'd, s, d_r, g, dox', 'n,k at 250 / 300 / 400 / 550 / 633'))
    for r in R:
        v = r['struct']
        print('%-4s %-8s %6.2f | %-17s | %6.1f+-%.1f %4.2f %4.1f %+.2f %4.1f | %s' % (r['name'], r['variant'], r['mse'], ' '.join('%5.1f' % t for t in r['bands'].values()), v['d'], r['ci'].get('d', 0), v.get('s', 1), v.get('d_r', 0), v.get('g', 0), v.get('dox', D_OX),
              '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('250', '300', '400', '550', '633'))))


if __name__ == '__main__':
    main()
