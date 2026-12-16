"""CompleteEASE .mod file for each film of the second Xiao set.

Each film is refitted, against its data, as a Gen-Osc material - Einf + UV pole + NG Gaussians (CompleteEASE
definitions), for IZO also the IR pole - starting from a least-squares match to the dense-basis fit of xo_fit.py
(the variant PICK of its material), and written on the lab's file frame:

    SI_JAW / NTVE_JAW 15 A / <material> Gen-Osc [/ Roughness]

IZO: the Drude term of xo_fit.py is replaced by the IR pole, -A / E^2.  Between 246 and 1000 nm the two have the
same real part; the Drude absorption (k = 0.004 at 1000 nm) is not in the file.
A parameter whose 90 % interval exceeds half its value, or that sits on a bound, is written with its fit flag off.
Every file is parsed back and re-scored against the data.   -> $ELLIPS_OUT/mod_xiao/"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__))
for p in ('', '../grahil_perov_261124'): sys.path.insert(0, _os.path.join(_H, p))
import gp_model as P, gp_genosc as GO, gp_make_mod as MM, xo_load as L, xo_fit as F
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, ''); OUT = _os.path.join(ELLIPS_OUT, 'mod_xiao', ''); PEN_W = 5.0
# variant of xo_fit kept; Gaussians; their range (eV); UV pole range (eV); no absorption left above `zero` nm (0: no penalty); IR pole
CFG = dict(ZrO2=dict(pick='rough', ng=5, e=(3.2, 6.6), pole=(7.0, 12.0), zero=450.0, ir=False),
           Ta2O5=dict(pick='free', ng=4, e=(3.8, 6.6), pole=(7.0, 12.0), zero=340.0, ir=False),
           SiO2=dict(pick='free', ng=1, e=(6.0, 7.0), pole=(8.0, 14.0), zero=246.0, ir=False),
           IZO=dict(pick='rough', ng=5, e=(2.7, 6.2), pole=(6.5, 12.0), zero=0.0, ir=True))


def stack(d, wl, N, t, tr):
    air = P.n_air(wl); Ls = [air] + ([P.bruggeman(N, air, 0.5)] if tr > 0 else []) + [N, P.n_ox(wl), P.n_si(wl)]
    return P.ncs(wl, d['ang'], Ls, ([tr] if tr > 0 else []) + [t, F.D_OX])


def run(name):
    mat = L.material(name); c = CFG[mat]; ng = c['ng']; rough = c['pick'] == 'rough'
    d = L.load(name, F.LO, F.HI, F.STEP); wl = d['wl']; E = P.HC / wl; meas = P.data_ncs(d)
    rb = [x for x in json.load(open(W + 'xo_fits.json'))['fits'] if x['name'] == name and x['variant'] == c['pick']][0]; Nb = F.nk_of(rb, wl)
    edges = np.linspace(*c['e'], ng + 1); wd = edges[1] - edges[0]; e2 = (Nb**2).imag
    spec = [((max(float(np.interp(min(0.5 * (a + b), E.max()), E[::-1], e2[::-1])), 0.02), 1.3 * wd, 0.5 * (a + b)), (a, b), (0.25 * wd, 6 * wd)) for a, b in zip(edges[:-1], edges[1:])]
    head = dict(einf=(1.5, 1.0, 5.0), pole_amp=(60.0, 0.0, 600.0), pole_en=(0.5 * sum(c['pole']), *c['pole']))
    if c['ir']: head['ir_amp'] = (0.5, 0.0, 5.0)
    nh = len(head); xs, lo, hi = GO.to_basis(E, (Nb**2).real + 1j * np.clip(e2 - (0 if not c['ir'] else np.interp(wl, wl, e2 * 0)), 0, None), spec, 40.0, head, None)
    ks = 2 if rough else 1
    names = ['d'] + (['d_r'] if rough else []) + list(head) + ['%s%d' % (k, i + 1) for i in range(ng) for k in ('Amp', 'Br', 'En')]
    lo = np.r_[[10.0] + ([0.0] if rough else []), lo]; hi = np.r_[[420.0] + ([40.0] if rough else []), hi]
    x0 = np.clip(np.r_[[rb['struct']['d']] + ([max(rb['struct'].get('d_r', 0.5), 0.5)] if rough else []), xs], lo + 1e-9, hi - 1e-9)
    zz = (wl >= c['zero']) if c['zero'] > 0 else np.zeros(len(wl), bool); nm_ = 3 * len(wl) * len(d['ang'])
    def res(x):
        N = GO.disp(E, x[ks:ks + nh], x[ks + nh:], head, None); return np.r_[P.resid(stack(d, wl, N, x[0], x[1] if rough else 0.0), meas), PEN_W * (N**2).imag[zz]]
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=500)
    p = GO.summary(r, lo, hi, names, nm_); N = GO.disp(E, r.x[ks:ks + nh], r.x[ks + nh:], head, None)
    return dict(name=name, mat=mat, rough=rough, ng=ng, mse=float(P.mse_ncs(r.fun[:nm_], len(r.x))), mse_basis=rb['mse'], parms=p, dn=float(np.abs(N.real - Nb.real).max()), dk=float(np.abs(N.imag - Nb.imag).max()),
                nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (300, 400, 450, 550, 633, 800, 1000)})


def write(r, tpl, L2):
    p = r['parms']; t = p['d']['v']; tr = p['d_r']['v'] if r['rough'] else 0.0
    blk = MM.genosc_layer(L2, 2, r['mat'], t, True, p['einf'], p['pole_amp'], p['pole_en'], MM.gauss_of(p, r['ng']), ir_amp=p.get('ir_amp'))
    fn = '%s_%.1fnm%s_on_NTVE%.0fA_Si_GenOsc.mod' % (r['name'], t, '_rough%.1fnm' % tr if r['rough'] else '', F.D_OX * 10)
    open(OUT + fn, 'w', encoding='utf-8-sig', newline='').write(MM.assemble(tpl, [blk], F.D_OX, tr, tr > 0.3))
    m = MM.parse(OUT + fn); d = L.load(r['name'], F.LO, F.HI, F.STEP); wl = d['wl']; lay = m['layers'][2]
    N = np.sqrt(lay['eps'](wl).astype(complex)); N = np.where(N.imag < 0, -N, N)
    return fn, float(P.mse_ncs(P.resid(stack(d, wl, N, lay['d'], m['rough']), P.data_ncs(d)), len(p))), m


def main():
    from multiprocessing import Pool
    _os.makedirs(OUT, exist_ok=True); tpl = open(MM.TEMPLATE, 'rb').read().decode('utf-8-sig'); L1, L2 = MM.split_template(tpl)
    with Pool(8) as pool: R = pool.map(run, L.FILMS, chunksize=1)
    out = []; wl = np.arange(246.0, 1000.1, 2.0)
    print('%-56s %6s %6s %6s | %7s %5s | %-20s %6s %6s | %s' % ('file', 'basis', 'GenOsc', 'file', 'd (nm)', 'rough', 'n 450 / 550 / 633', 'max dn', 'max dk', 'fit off'))
    for r in R:
        fn, mse, m = write(r, tpl, L2); p = r['parms']; off = [k for k, v in p.items() if not MM.free_flag(v) and k not in ('d', 'd_r')]; ok = abs(mse - r['mse']) < 0.05
        N = np.sqrt(m['layers'][2]['eps'](wl).astype(complex)); N = np.where(N.imag < 0, -N, N)
        np.savetxt(W + 'nk_%s.csv' % r['name'], np.c_[wl, N.real, N.imag], delimiter=',', fmt='%.5f', header='%s, d = %.2f nm, roughness %.2f nm, MSE %.2f (as in %s)\nwavelength_nm,n,k' % (r['name'], m['layers'][2]['d'], m['rough'], mse, fn))
        print('%-56s %6.2f %6.2f %6.2f | %7.2f %5.2f | %-20s %6.3f %6.3f | %d of %d %s' % (fn, r['mse_basis'], r['mse'], mse, m['layers'][2]['d'], m['rough'], ' / '.join('%.3f' % r['nk'][w][0] for w in ('450', '550', '633')), r['dn'], r['dk'], len(off), len(p) - (2 if r['rough'] else 1), '' if ok else 'MISMATCH'))
        out.append(dict(file=fn, name=r['name'], mat=r['mat'], mse_basis=r['mse_basis'], mse_genosc=r['mse'], mse_file=mse, ok=bool(ok), d_nm=m['layers'][2]['d'], roughness_nm=m['rough'], nk=r['nk'], parms=p))
    json.dump(out, open(OUT + 'mod_check.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
