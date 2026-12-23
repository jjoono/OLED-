"""CompleteEASE .mod file for each ZrO2 film.

The fit of zr_fit.py uses a dense fixed Gaussian basis.  Here each film is refitted, against its data, as an
ordinary Gen-Osc material - Einf + UV pole + NG free Gaussians (CompleteEASE definitions) - starting from a
least-squares match to the basis result, and written on the lab's file frame:

    SI_JAW / NTVE_JAW 15 A / ZrO2 Gen-Osc / Roughness

A parameter whose 90 % interval exceeds half its value, or that sits on a bound, is written with its fit flag
off.  Every file is parsed back and re-scored against the data.   -> $ELLIPS_OUT/mod_zro2/"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__))
for p in ('', '../grahil_perov_261124'): sys.path.insert(0, _os.path.join(_H, p))
import gp_model as P, gp_genosc as GO, gp_make_mod as MM, zr_load as L, zr_fit as F
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, ''); OUT = _os.path.join(ELLIPS_OUT, 'mod_zro2', '')
NG = 5; E_LO, E_HI = 3.2, 6.6; POLE = (7.0, 12.0); ZERO = 450.0; PEN_W = 5.0      # no absorption left above ZERO nm


def stack(d, wl, N, t, tr):
    air = P.n_air(wl); Ls = [air] + ([P.bruggeman(N, air, 0.5)] if tr > 0 else []) + [N, P.n_ox(wl), P.n_si(wl)]
    return P.ncs(wl, d['ang'], Ls, ([tr] if tr > 0 else []) + [t, F.D_OX])


def run(name):
    d = L.load(name, F.LO, F.HI, F.STEP); wl = d['wl']; E = P.HC / wl; meas = P.data_ncs(d)
    rb = [x for x in json.load(open(W + 'zro2_fits.json'))['fits'] if x['name'] == name and x['variant'] == 'rough'][0]; Nb = F.nk_of(rb, wl)
    edges = np.linspace(E_LO, E_HI, NG + 1); wd = edges[1] - edges[0]; e2 = (Nb**2).imag
    spec = [((max(float(np.interp(min(0.5 * (a + b), E.max()), E[::-1], e2[::-1])), 0.02), 1.3 * wd, 0.5 * (a + b)), (a, b), (0.25 * wd, 6 * wd)) for a, b in zip(edges[:-1], edges[1:])]
    head = dict(einf=(1.5, 1.0, 5.0), pole_amp=(60.0, 0.0, 600.0), pole_en=(0.5 * sum(POLE), *POLE)); nh = 3
    xs, lo, hi = GO.to_basis(E, Nb**2, spec, 40.0, head, None)
    names = ['d', 'd_r'] + list(head) + ['%s%d' % (k, i + 1) for i in range(NG) for k in ('Amp', 'Br', 'En')]
    lo = np.r_[20.0, 0.0, lo]; hi = np.r_[200.0, 40.0, hi]; x0 = np.clip(np.r_[rb['struct']['d'], max(rb['struct']['d_r'], 0.5), xs], lo + 1e-9, hi - 1e-9)
    zz = wl >= ZERO; nm_ = 3 * len(wl) * len(d['ang'])
    def res(x):
        N = GO.disp(E, x[2:2 + nh], x[2 + nh:], head, None); return np.r_[P.resid(stack(d, wl, N, x[0], x[1]), meas), PEN_W * (N**2).imag[zz]]
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=500)
    p = GO.summary(r, lo, hi, names, nm_); N = GO.disp(E, r.x[2:2 + nh], r.x[2 + nh:], head, None)
    return dict(name=name, mse=float(P.mse_ncs(r.fun[:nm_], len(r.x))), mse_basis=rb['mse'], parms=p, dn=float(np.abs(N.real - Nb.real).max()), dk=float(np.abs(N.imag - Nb.imag).max()),
                n550=float(np.interp(550, wl, N.real)), n633=float(np.interp(633, wl, N.real)), k300=float(np.interp(300, wl, N.imag)), k_sub=float(N.imag[zz].max()))


def write(r, tpl, L2):
    p = r['parms']; t = p['d']['v']; tr = p['d_r']['v']
    blk = MM.genosc_layer(L2, 2, 'ZrO2', t, True, p['einf'], p['pole_amp'], p['pole_en'], MM.gauss_of(p, NG))
    fn = 'ZrO2_%s_%.1fnm_rough%.1fnm_on_NTVE%.0fA_Si_GenOsc.mod' % (r['name'], t, tr, F.D_OX * 10)
    open(OUT + fn, 'w', encoding='utf-8-sig', newline='').write(MM.assemble(tpl, [blk], F.D_OX, tr, tr > 0.3))
    m = MM.parse(OUT + fn); d = L.load(r['name'], F.LO, F.HI, F.STEP); wl = d['wl']; lay = m['layers'][2]
    N = np.sqrt(lay['eps'](wl).astype(complex)); N = np.where(N.imag < 0, -N, N)
    return fn, float(P.mse_ncs(P.resid(stack(d, wl, N, lay['d'], m['rough']), P.data_ncs(d)), len(p))), m


def main():
    from multiprocessing import Pool
    _os.makedirs(OUT, exist_ok=True); tpl = open(MM.TEMPLATE, 'rb').read().decode('utf-8-sig'); L1, L2 = MM.split_template(tpl)
    with Pool(8) as pool: R = pool.map(run, L.FILMS, chunksize=1)
    out = []
    print('%-52s %6s %6s %6s | %7s %6s | %6s %6s %6s %6s %7s | %s' % ('file', 'basis', 'GenOsc', 'file', 'd (nm)', 'rough', 'n550', 'n633', 'max dn', 'max dk', 'k>450', 'fit off'))
    for r in R:
        fn, mse, m = write(r, tpl, L2); p = r['parms']; off = [k for k, v in p.items() if not MM.free_flag(v) and k not in ('d', 'd_r')]; ok = abs(mse - r['mse']) < 0.05
        print('%-52s %6.2f %6.2f %6.2f | %7.2f %6.2f | %6.3f %6.3f %6.3f %6.3f %7.4f | %d of %d %s' % (fn, r['mse_basis'], r['mse'], mse, m['layers'][2]['d'], m['rough'], r['n550'], r['n633'], r['dn'], r['dk'], r['k_sub'], len(off), len(p) - 2, '' if ok else 'MISMATCH'))
        out.append(dict(file=fn, name=r['name'], mse_basis=r['mse_basis'], mse_genosc=r['mse'], mse_file=mse, ok=bool(ok), d_nm=m['layers'][2]['d'], roughness_nm=m['rough'], n550=r['n550'], n633=r['n633'], k300=r['k300'], parms=p))
    json.dump(out, open(OUT + 'mod_check.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
