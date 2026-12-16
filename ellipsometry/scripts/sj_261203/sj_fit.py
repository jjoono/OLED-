"""Films of the 261203 set on Si:   air / film d / native oxide (NTVE_JAW) / Si (SI_JAW),   210-1000 nm.

Bare Si  native-oxide thickness and one angle-of-incidence offset common to the three angles; both are then
         held for every film.  SJ_OFFSET / SJ_OX impose an offset (deg) / an oxide thickness (nm) instead: the
         bare wafer of this set is in poor condition, so the substrate is varied to see what the films absorb.
Stage A  transparent range (TRANSP nm - 1000 nm), Cauchy index, every thickness of a wide grid imposed in turn:
         which thicknesses do the three angles allow on their own?
Stage C  Kramers-Kronig-consistent dispersion (Gaussians on a fixed grid from E_MIN to 6.2 eV, UV pole, eps_inf):
           free      isotropic, thickness free
           uniaxial  out-of-plane (eps - 1) = s x in-plane (eps - 1)
           rough     isotropic + effective-medium roughness layer
           graded    (ZnS only) roughness + (eps - 1) running linearly through the depth, top (1 - g), bottom (1 + g)
ZnS uses a grid finer around the 3.7 eV edge and reaching down to 1.3 eV (absorption allowed everywhere).
-> sj_fits.json"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sj_load as L, gp_model as P, gp_grahil as GH
from scipy.optimize import least_squares, lsq_linear

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 210.0, 1000.0, 2
E_UV = 9.0; SMOOTH = 0.004; E_STEP = 0.06
# no absorption below E_MIN (eV); transparent range for stage A starts at TRANSP (nm)
# organics: 3.26 eV = 380 nm.  With the edge further out (B3PYMPM at 2.9 eV = 428 nm) the first Gaussians of the grid
# left k = 0.002-0.004 at 420-440 nm that is the grid's, not the film's: the MSE is the same with the edge at 380 nm.
E_MIN = {'TAPC': 3.26, 'TcTa': 3.26, 'B3PYMPM': 3.26, 'CS2CO3': 4.0, 'LiF 1': 5.0, 'LiF 2': 5.0, 'ZnS 1': 2.6, 'Zn 2': 2.6}
E_MIN.update(json.loads(_os.environ.get('SJ_E_MIN', '{}')))
TRANSP = {n: 600.0 for n in L.FILMS}
VARIANTS = ('free', 'uniaxial', 'rough')
ZNS = ('ZnS 1', 'Zn 2'); M_GRADE = 8
_cz = np.r_[np.arange(1.3, 4.41, 0.07), np.arange(4.6, 7.41, 0.2)]      # from 1.3 eV: these ZnS films absorb through the visible (with the
#   grid starting at 3.0 eV as for the 261125 films the MSE is 29 instead of 3)
OFFSET_ENV = _os.environ.get('SJ_OFFSET')
D_GRID = np.unique(np.round(np.r_[np.arange(1, 20, 1.0), np.arange(20, 100, 2.0), np.arange(100, 401, 5.0)], 1))


def basis(name, wl):
    if name in ZNS: return P.KKBasis(wl, _cz, 1.6 * np.gradient(_cz), 10.0)
    c = np.arange(E_MIN[name], 6.21, E_STEP); return P.KKBasis(wl, c, np.full(len(c), 1.6 * E_STEP), E_UV)


def setup(name, geo, lo=LO, hi=HI, step=STEP):
    d_ox, off = geo; d = L.load(name, lo, hi, step); wl = d['wl']
    return dict(d=d, wl=wl, ang=d['ang'] + off, air=P.n_air(wl), ox=P.n_ox(wl), si=P.n_si(wl), kb=basis(name, wl) if name in E_MIN else None, meas=P.data_ncs(d), d_ox=d_ox)


def model(S, N, d, s=1.0, d_r=0.0, g=0.0):
    if s == 1.0:
        chi = N**2 - 1; m = M_GRADE if g != 0 else 1; lay = [np.sqrt(1 + (1 + g * (2 * (i + 0.5) / m - 1)) * chi) for i in range(m)]      # top first
        Ls = [S['air']] + ([P.bruggeman(lay[0], S['air'], 0.5)] if d_r > 0 else []) + lay + [S['ox'], S['si']]
        return P.ncs(S['wl'], S['ang'], Ls, ([d_r] if d_r > 0 else []) + [d / m] * m + [S['d_ox']])
    eo = N**2; ee = 1 + s * (eo - 1)
    return GH.ncs_uni(S['wl'], S['ang'], [S['air']**2, eo, S['ox']**2, S['si']**2], [S['air']**2, ee, S['ox']**2, S['si']**2], [d, S['d_ox']])


def bare():
    S = setup(L.BARE, (0.0, 0.0)); f = lambda x, off: P.resid(P.ncs(S['wl'], S['ang'] + off, [S['air'], S['ox'], S['si']], [x[0]]), S['meas'])
    r0 = least_squares(lambda x: f(x, 0.0), [1.5], bounds=([0], [20])); r1 = least_squares(lambda x: f(x, x[1]), [1.5, 0.0], bounds=([0, -2], [20, 2]))
    J = r1.jac; ci = 1.645 * np.sqrt(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r1.fun**2) / (r1.fun.size - 2))
    out = dict(no_offset=dict(d_ox=float(r0.x[0]), mse=float(P.mse_ncs(r0.fun, 1))), with_offset=dict(d_ox=float(r1.x[0]), offset=float(r1.x[1]), offset_ci=float(ci[1]), mse=float(P.mse_ncs(r1.fun, 2))))
    if OFFSET_ENV is not None and float(OFFSET_ENV) == 0: out.update(d_ox=out['no_offset']['d_ox'], offset=0.0)
    else: out.update(d_ox=out['with_offset']['d_ox'], offset=out['with_offset']['offset'])
    if OFFSET_ENV is not None: out['offset'] = float(OFFSET_ENV)            # any imposed offset
    if _os.environ.get('SJ_OX'): out['d_ox'] = float(_os.environ['SJ_OX'])   # imposed oxide: the bare wafer is not trusted
    return out


def stage_a(a):
    name, geo = a; S = setup(name, geo, TRANSP[name], HI, 3); wl = S['wl']; out = []
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 0j; B = ([1.15, 0.0], [2.9, 0.3])
    for d in D_GRID:
        b = None
        for n0 in (1.4, 1.8, 2.3):
            r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [n0, 0.02], bounds=B, x_scale='jac')
            if b is None or r.cost < b.cost: b = r
        out.append(dict(d=float(d), mse=float(P.mse_ncs(b.fun, 3)), n800=float(b.x[0] + b.x[1] / 0.64)))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d'], b['n800'] - 0.03, 0.02], bounds=([0.5] + B[0], [450] + B[1]), x_scale='jac')
    J = r.jac; ci = 1.645 * np.sqrt(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - 3))
    return dict(name=name, scan=out, d=float(r.x[0]), d_ci=float(ci[0]), n_ci=float(ci[1]), cauchy=[float(r.x[1]), float(r.x[2])], mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    name, geo, a_res, var = a
    S = setup(name, geo); kb = S['kb']; nb = kb.n; wl = S['wl']; d0 = a_res['d']
    names = ['d'] + (['s'] if var == 'uniaxial' else []) + (['d_r'] if var in ('rough', 'graded') else []) + (['g'] if var == 'graded' else []); k = len(names)
    B = dict(d=(0.3 * d0, 2.5 * d0 + 5, d0), s=(0.4, 1.6, 1.0), d_r=(0, 20, 2.0), g=(-0.5, 0.5, 0.02))
    m = wl > TRANSP[name]; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[6.0, 400.0, np.full(nb, 30.0)])).x
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 6.0, 400.0, np.full(nb, 30.0)]
    x0 = np.clip(np.r_[[B[n][2] for n in names], xb], lo + 1e-9, hi - 1e-9)
    def parts(x): return dict(zip(names, x[:k])), kb.N(x[k + 2:], x[k + 1], x[k])
    def res(x, reg=True):
        v, N = parts(x); r = P.resid(model(S, N, v['d'], v.get('s', 1.0), v.get('d_r', 0.0), v.get('g', 0.0)), S['meas'])
        return np.r_[r, SMOOTH * (D2 @ x[k + 2:])] if reg else r
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=250)
    v, N = parts(r.x); q = res(r.x, False).reshape(3, len(wl), len(S['ang']))
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    band = lambda a_, b_: float(1e3 * np.sqrt(np.mean(q[:, (wl >= a_) & (wl < b_), :]**2)))
    kk = N.imag; ipk = int(np.argmax(np.where(wl > 225, kk, 0)))
    return dict(name=name, variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])},
                mse=float(P.mse_ncs(q.ravel(), len(r.x))), bands={'210-350': band(210, 350), '350-600': band(350, 600), '600-1000': band(600, 1001)}, k_peak=[float(wl[ipk]), float(kk[ipk])],
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 300, 350, 400, 450, 500, 550, 633, 800, 1000)})


def nk_of(r, wl):
    kb = basis(r['name'], wl); k = len(r['names']); x = np.array(r['x']); return kb.N(x[k + 2:], x[k + 1], x[k])


def main():
    from multiprocessing import Pool
    b = bare(); geo = (b['d_ox'], b['offset'])
    print('bare Si: oxide %.2f nm, MSE %.2f without offset | oxide %.2f nm, angle offset %+.3f +- %.3f deg, MSE %.2f | used: oxide %.2f nm, offset %+.3f deg' % (b['no_offset']['d_ox'], b['no_offset']['mse'],
          b['with_offset']['d_ox'], b['with_offset']['offset'], b['with_offset']['offset_ci'], b['with_offset']['mse'], *geo))
    with Pool(8) as pool:
        A = pool.map(stage_a, [(n, geo) for n in L.FILMS], chunksize=1); Ad = {a['name']: a for a in A}
        R = pool.map(fit, [(n, geo, Ad[n], v) for n in L.FILMS for v in VARIANTS + (('graded',) if n in ZNS else ())], chunksize=1)
    json.dump(dict(bare=b, stage_a=A, fits=R, e_min=E_MIN), open(W + 'sj_fits.json', 'w'), indent=1)
    for a in A:
        ok = [o['d'] for o in a['scan'] if o['mse'] < 1.5 * a['mse'] + 0.3]
        print('stage A %-8s d %6.1f +- %.1f nm, n(800) %.3f +- %.3f, MSE %5.2f | within 1.5 x best: %s' % (a['name'], a['d'], a['d_ci'], a['n800'], a['n_ci'], a['mse'], '%.0f-%.0f nm' % (min(ok), max(ok)) if ok else '-'))
    print('%-8s %-9s %6s | %-18s | %-24s | %-9s | %s' % ('film', 'variant', 'MSE', 'bands', 'd, s, d_r', 'k peak', 'n,k at 300 / 400 / 550 / 633 / 800'))
    for r in R:
        v = r['struct']
        print('%-8s %-9s %6.2f | %-18s | %6.1f+-%.1f %4.2f+-%.2f %4.1f %+.2f | %3.0f %.2f | %s' % (r['name'], r['variant'], r['mse'], ' '.join('%5.1f' % t for t in r['bands'].values()), v['d'], r['ci'].get('d', 0), v.get('s', 1), r['ci'].get('s', 0), v.get('d_r', 0), v.get('g', 0),
              *r['k_peak'], '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('300', '400', '550', '633', '800'))))


if __name__ == '__main__':
    main()
