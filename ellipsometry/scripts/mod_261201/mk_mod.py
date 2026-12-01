"""CompleteEASE .mod files for the doping series (ASCL_0 / 20 / 50 / 100) and the two ZnS pieces.

The fits of soyoung_261201 / zns_261125 use a dense fixed Gaussian basis.  Here each film is refitted,
against its data, as an ordinary Gen-Osc material - Einf + UV pole + a handful of free Gaussians
(CompleteEASE definitions) - starting from a least-squares match to the basis result, and written on
the lab's file frame:   SI_JAW / NTVE_JAW 15 A / Gen-Osc film (+ Roughness for ZnS).

Isotropic and homogeneous only: the uniaxial result of the doping series and the density gradient of
the ZnS films are not in these files.  A parameter whose 90 % interval exceeds half its value, or that
sits on a bound, is written with its fit flag off.  Every file is parsed back and re-scored against
the data.   -> $ELLIPS_OUT/mod_261201/"""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
ELLIPS_OUT  = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__))
for p in ('', '../grahil_perov_261124', '../soyoung_261201', '../zns_261125'): sys.path.insert(0, _os.path.join(_H, p))
import gp_model as P, gp_genosc as GO, gp_make_mod as MM, sy_load as SL, sy_fit as SF, zn_load as ZL, zn_fit as ZF
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, ''); OUT = _os.path.join(ELLIPS_OUT, 'mod_261201', '')
D_OX = 1.5
PEN_W = 5.0            # weight on eps2 in the transparent range (above `zero` nm), so that Gaussian tails leave no absorption there
JOBS = [dict(tag=s, kind='sy', sheet=s, e_lo=SF.E_MIN[s] + 0.1, e_hi=5.5, ng=12, pole=(6.0, 12.0), rough=False, zero=SF.K_ZERO_FROM[s]) for s in SL.SHEETS] + \
       [dict(tag='ZnS_' + s, kind='zn', sheet=s, e_lo=3.3, e_hi=7.2, ng=8, pole=(7.5, 12.0), rough=True, zero=430.0) for s in ZL.SHEETS]


def data(j):
    if j['kind'] == 'sy':
        d = SL.load(j['sheet'], SF.LO, SF.HI, SF.STEP); r = [x for x in json.load(open(W + 'soyoung_fits.json'))['fits'] if x['sheet'] == j['sheet'] and x['variant'] == 'free'][0]
        return d, SF.nk_of(r, d['wl']), r['struct']['d'], 0.0, r['mse']
    d = ZL.load(j['sheet'], ZF.LO, ZF.HI, ZF.STEP); r = [x for x in json.load(open(W + 'zns_fits.json'))['fits'] if x['sheets'] == [j['sheet']]][0]
    return d, ZF.nk_of(r, d['wl']), r['struct']['d1'], r['struct']['d_r1'], r['mse'][0]


def stack(d, wl, N, t, tr):
    air = P.n_air(wl); L = [air] + ([P.bruggeman(N, air, 0.5)] if tr > 0 else []) + [N, P.n_ox(wl), P.n_si(wl)]
    return P.ncs(wl, d['ang'], L, ([tr] if tr > 0 else []) + [t, D_OX])


def run(j):
    d, Nb, t0, r0, mse_b = data(j); wl = d['wl']; E = P.HC / wl; meas = P.data_ncs(d); ng = j['ng']
    edges = np.linspace(j['e_lo'], j['e_hi'], ng + 1); wd = edges[1] - edges[0]; e2 = (Nb**2).imag
    spec = [((max(float(np.interp(0.5 * (a + b), E[::-1], e2[::-1])), 0.02), 1.3 * wd, 0.5 * (a + b)), (a, b), (0.25 * wd, 6 * wd)) for a, b in zip(edges[:-1], edges[1:])]
    head = dict(einf=(1.5, 1.0, 4.0), pole_amp=(30.0, 0.0, 400.0), pole_en=(0.5 * sum(j['pole']), *j['pole'])); nh = 3
    xs, lo, hi = GO.to_basis(E, Nb**2, spec, 40.0, head, None)
    names = ['d'] + (['d_r'] if j['rough'] else []) + list(head) + ['%s%d' % (k, i + 1) for i in range(ng) for k in ('Amp', 'Br', 'En')]; ks = 2 if j['rough'] else 1
    lo = np.r_[[10.0] + ([0.0] if j['rough'] else []), lo]; hi = np.r_[[420.0] + ([40.0] if j['rough'] else []), hi]
    x0 = np.clip(np.r_[[t0] + ([max(r0, 0.5)] if j['rough'] else []), xs], lo + 1e-9, hi - 1e-9)
    def res(x):
        N = GO.disp(E, x[ks:ks + nh], x[ks + nh:], head, None); return np.r_[P.resid(stack(d, wl, N, x[0], x[1] if j['rough'] else 0.0), meas), PEN_W * (N**2).imag[zz]]
    zz = wl >= j['zero']; nm_ = 3 * len(wl) * len(d['ang'])
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=400)
    p = GO.summary(r, lo, hi, names, nm_); N = GO.disp(E, r.x[ks:ks + nh], r.x[ks + nh:], head, None); q = wl >= 300
    return dict(job=j, mse=float(P.mse_ncs(r.fun[:nm_], len(r.x))), mse_basis=mse_b, parms=p, dn=float(np.abs(N.real - Nb.real)[q].max()), dk=float(np.abs(N.imag - Nb.imag)[q].max()),
                n550=float(np.interp(550, wl, N.real)), k_sub=float(N.imag[zz].max()))


def write(r, tpl, L2):
    j, p = r['job'], r['parms']; ng = j['ng']; t = p['d']['v']; tr = p['d_r']['v'] if j['rough'] else 0.0
    name = 'ZnS' if j['kind'] == 'zn' else j['sheet']
    blk = MM.genosc_layer(L2, 2, name, t, True, p['einf'], p['pole_amp'], p['pole_en'], MM.gauss_of(p, ng))
    fn = '%s_%.1fnm_on_NTVE%.0fA_Si_GenOsc.mod' % (j['tag'], t, D_OX * 10)
    open(OUT + fn, 'w', encoding='utf-8-sig', newline='').write(MM.assemble(tpl, [blk], D_OX, tr, tr > 0.3))
    m = MM.parse(OUT + fn); d = data(j)[0]; wl = d['wl']; lay = m['layers'][2]
    N = np.sqrt(lay['eps'](wl).astype(complex)); N = np.where(N.imag < 0, -N, N)
    mse = float(P.mse_ncs(P.resid(stack(d, wl, N, lay['d'], m['rough']), P.data_ncs(d)), len(p)))
    return fn, mse, m


def main():
    from multiprocessing import Pool
    _os.makedirs(OUT, exist_ok=True); tpl = open(MM.TEMPLATE, 'rb').read().decode('utf-8-sig'); L1, L2 = MM.split_template(tpl)
    with Pool(6) as pool: R = pool.map(run, JOBS)
    out = []
    print('%-46s %7s %7s %7s | %8s %6s | %6s %6s %6s %7s | %s' % ('file', 'basis', 'GenOsc', 'file', 'd (nm)', 'rough', 'n550', 'max dn', 'max dk', 'k max', 'parameters fit off'))
    for r in R:
        fn, mse, m = write(r, tpl, L2); p = r['parms']; off = [k for k, v in p.items() if not MM.free_flag(v) and k not in ('d', 'd_r')]
        ok = abs(mse - r['mse']) < 0.05
        print('%-46s %7.2f %7.2f %7.2f | %8.2f %6.2f | %6.3f %6.3f %6.3f %7.4f | %d of %d %s' % (fn, r['mse_basis'], r['mse'], mse, m['layers'][2]['d'], m['rough'], r['n550'], r['dn'], r['dk'], r['k_sub'], len(off), len(p) - 1, '' if ok else 'MISMATCH'))
        out.append(dict(file=fn, mse_basis=r['mse_basis'], mse_genosc=r['mse'], mse_file=mse, ok=bool(ok), d_nm=m['layers'][2]['d'], roughness_nm=m['rough'], parms=p))
    json.dump(out, open(OUT + 'mod_check.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
