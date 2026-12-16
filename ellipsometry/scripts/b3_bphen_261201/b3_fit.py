"""B3 / Bphen films on Si, undoped (~50 nm) and Cs2CO3-doped (~150 / ~200 nm).

    air / film d / native oxide (NTVE_JAW, D_OX) / Si (SI_JAW)

Stage A  transparent range (650-1000 nm), Cauchy index, every thickness imposed in turn: which thicknesses does
         the data allow without any help from the dispersion?
Stage C  246-1000 nm, Kramers-Kronig-consistent dispersion (Gaussians on a fixed grid from E_MIN, UV pole, eps_inf)
           free      isotropic, thickness free
           uniaxial  out-of-plane (eps - 1) = s x in-plane (eps - 1), thickness free
           rough     isotropic + effective-medium roughness layer
Cross    every undoped sheet described with the (uniaxial) optical constants of every other undoped sheet,
         only the thickness refitted: which sheets are the same material?
-> b3_fits.json"""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
ELLIPS_OUT  = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import b3_load as L, gp_model as P, gp_grahil as GH
from scipy.optimize import least_squares, lsq_linear

W = _os.path.join(ELLIPS_OUT, '')
LO, HI, STEP = 246.0, 1000.0, 2
D_OX = 1.5
E_UV = 8.0; SMOOTH = 0.004; E_STEP = 0.06
# undoped films: no absorption below 3.26 eV (380 nm) - with the edge at 2.9 eV the first Gaussians of the grid left a
# bump k = 0.002-0.007 near 430 nm that is the grid's; doped films may absorb anywhere (charge-transfer / gap states)
E_MIN = {sh: 3.26 for sh in L.UNDOPED}; E_MIN.update({sh: 1.3 for sh in L.DOPED})
E_MIN.update(json.loads(_os.environ.get('B3_E_MIN', '{}')))
VARIANTS = ('free', 'uniaxial', 'rough')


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
    S = setup(sh, 650.0, HI, 3); wl = S['wl']; out = []; d0 = L.D_NOM[sh]
    cau = lambda x: x[0] + x[1] * (1000.0 / wl)**2 + 0j
    for d in np.arange(0.3 * d0, 1.8 * d0 + 0.1, d0 / 50):
        r = least_squares(lambda x: P.resid(model(S, cau(x), d), S['meas']), [1.75, 0.02], bounds=([1.2, 0.0], [2.6, 0.3]), x_scale='jac')
        out.append(dict(d=float(d), mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[0] + r.x[1] / 0.64)))
    b = min(out, key=lambda o: o['mse'])
    r = least_squares(lambda x: P.resid(model(S, cau(x[1:]), x[0]), S['meas']), [b['d'], 1.75, 0.02], bounds=([0.2 * d0, 1.2, 0.0], [2 * d0, 2.6, 0.3]), x_scale='jac')
    J = r.jac; ci = 1.645 * np.sqrt(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - 3))
    return dict(sheet=sh, scan=out, d=float(r.x[0]), d_ci=float(ci[0]), cauchy=[float(r.x[1]), float(r.x[2])], mse=float(P.mse_ncs(r.fun, 3)), n800=float(r.x[1] + r.x[2] / 0.64))


def fit(a):
    sh, a_res, var = a
    S = setup(sh); kb = S['kb']; nb = kb.n; wl = S['wl']; d0 = L.D_NOM[sh]
    names = ['d'] + (['s'] if var == 'uniaxial' else []) + (['d_r'] if var == 'rough' else []); k = len(names)
    B = dict(d=(0.2 * d0, 2 * d0, a_res['d']), s=(0.4, 1.6, 1.0), d_r=(0, 15, 2.0))
    m = wl > 650; n0 = a_res['cauchy'][0] + a_res['cauchy'][1] * (1000.0 / wl[m])**2; A = np.c_[np.ones(m.sum()), kb.pole[m], kb.G[m].real]
    D2 = np.diff(np.eye(nb), 2, axis=0)
    xb = lsq_linear(np.r_[A, np.c_[np.zeros((nb - 2, 2)), D2] * 0.3], np.r_[n0**2, np.zeros(nb - 2)], bounds=(np.r_[1.0, 0.0, np.zeros(nb)], np.r_[4.0, 300.0, np.full(nb, 20.0)])).x
    lo = np.r_[[B[n][0] for n in names], 1.0, 0.0, np.zeros(nb)]; hi = np.r_[[B[n][1] for n in names], 4.0, 300.0, np.full(nb, 20.0)]
    x0 = np.clip(np.r_[[B[n][2] for n in names], xb], lo + 1e-9, hi - 1e-9)
    def parts(x):
        return dict(zip(names, x[:k])), kb.N(x[k + 2:], x[k + 1], x[k])
    def res(x, reg=True):
        v, N = parts(x); r = P.resid(model(S, N, v['d'], v.get('s', 1.0), v.get('d_r', 0.0)), S['meas'])
        return np.r_[r, SMOOTH * (D2 @ x[k + 2:])] if reg else r
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=200)
    v, N = parts(r.x); q = res(r.x, False).reshape(3, len(wl), len(S['ang']))
    J = r.jac; ci = 1.645 * np.sqrt(np.clip(np.diag(np.linalg.pinv(J.T @ J)) * np.sum(r.fun**2) / (r.fun.size - r.x.size), 0, None))
    band = lambda a_, b_: float(1e3 * np.sqrt(np.mean(q[:, (wl >= a_) & (wl < b_), :]**2)))
    ne = np.sqrt(1 + v.get('s', 1.0) * (N**2 - 1)); kk = N.imag; ipk = int(np.argmax(np.where(wl > 255, kk, 0)))
    return dict(sheet=sh, variant=var, names=names, x=[float(t) for t in r.x], struct={n: float(t) for n, t in v.items()}, ci={n: float(c) for n, c in zip(names, ci[:k])},
                mse=float(P.mse_ncs(q.ravel(), len(r.x))), bands={'246-350': band(246, 350), '350-650': band(350, 650), '650-1000': band(650, 1001)},
                k_peak=[float(wl[ipk]), float(kk[ipk])], dn_633=float(np.interp(633, wl, (ne - N).real)),
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (250, 275, 300, 350, 400, 450, 500, 550, 633, 800, 1000)})


def nk_of(r, wl):
    kb = basis(r['sheet'], wl); k = len(r['names']); x = np.array(r['x']); return kb.N(x[k + 2:], x[k + 1], x[k])


def cross(a):
    """sheet `sh` with the uniaxial optical constants of fit `r` (another sheet): thickness only"""
    sh, r = a; S = setup(sh); N = nk_of(r, S['wl']); s = r['struct'].get('s', 1.0)
    q = least_squares(lambda x: P.resid(model(S, N, x[0], s), S['meas']), [r['struct']['d']], bounds=([10], [100]), x_scale='jac')
    return dict(sheet=sh, nk_from=r['sheet'], d=float(q.x[0]), mse=float(P.mse_ncs(q.fun, 1)))


def main():
    from multiprocessing import Pool
    with Pool(8) as pool:
        A = pool.map(stage_a, L.SHEETS); Ad = {a['sheet']: a for a in A}
        R = pool.map(fit, [(sh, Ad[sh], v) for sh in L.SHEETS for v in VARIANTS], chunksize=1)
        pick = lambda sh, v: [r for r in R if r['sheet'] == sh and r['variant'] == v][0]
        X = pool.map(cross, [(a, pick(b, 'uniaxial')) for a in L.UNDOPED for b in L.UNDOPED])
    json.dump(dict(stage_a=A, fits=R, cross=X, e_min=E_MIN), open(W + 'b3_fits.json', 'w'), indent=1)
    for a in A:
        ok = [o['d'] for o in a['scan'] if o['mse'] < 1.5 * a['mse'] + 0.3]
        print('stage A %-11s d %.1f +- %.1f nm, n(800) %.3f, MSE %.2f | thicknesses within 1.5 x the best MSE: %.0f-%.0f nm' % (a['sheet'], a['d'], a['d_ci'], a['n800'], a['mse'], min(ok), max(ok)))
    print('%-11s %-9s %6s | %-18s | %-22s | %-10s | %s' % ('sheet', 'variant', 'MSE', 'bands', 'd, s, d_r', 'k peak', 'n,k at 300 / 400 / 550 / 633 / 800'))
    for r in R:
        v = r['struct']
        print('%-11s %-9s %6.2f | %-18s | %5.1f+-%.1f %4.2f+-%.2f %4.1f | %3.0f %.2f | %s' % (r['sheet'], r['variant'], r['mse'], ' '.join('%5.1f' % b for b in r['bands'].values()), v['d'], r['ci'].get('d', 0), v.get('s', 1), r['ci'].get('s', 0), v.get('d_r', 0),
              *r['k_peak'], '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('300', '400', '550', '633', '800'))))
    print('cross: MSE of the sheet (row) with the optical constants of the sheet (column), thickness refitted')
    for a in L.UNDOPED: print('  %-8s' % a + ' '.join('%7.1f' % [x['mse'] for x in X if x['sheet'] == a and x['nk_from'] == b][0] for b in L.UNDOPED))


if __name__ == '__main__':
    main()
