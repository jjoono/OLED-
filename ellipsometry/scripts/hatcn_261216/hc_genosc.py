"""HATCN n,k as a smooth oscillator model: the uniaxial fit of HATCN30 redone with a Gen-Osc dispersion
(Einf + UV pole + NG free Gaussians, CompleteEASE definitions) instead of the dense fixed-grid basis.

Why: the fixed grid starts absorbing at a hard edge (E_MIN, 477 nm) and its narrow Gaussians can follow fine
structure of the data; both leave small features in n and k (a step near 480 nm, ripples between 400 and 480 nm)
that are the model's, not the film's.  A few broad Gaussians have no edge.  Left alone they put a tail of k = 0.03-0.05
through 400-500 nm that a 25 nm film cannot establish (it trades against thickness and anisotropy), so eps2 above
ZERO nm is penalised to zero; HATCN_ZERO=0 gives the unpenalised fit for comparison.
Data: with the instrument pattern removed if HATCN_CLEAN is set (hc_clean.py).
-> hatcn_genosc.json, nk_HATCN.csv (n_o, k_o, n_e, k_e, n_iso, k_iso), hatcn_nk.png"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import hc_load as L, hc_fit as F, gp_model as P, gp_genosc as GO
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, ''); NG = int(_os.environ.get('HATCN_NG', '8')); E_LO, E_HI = 3.0, 5.4; POLE = (6.0, 12.0)
ZERO = float(_os.environ.get('HATCN_ZERO', '400'))      # nm; absorption above it is penalised to zero (0 = no penalty)
PEN_W = 5.0


def run(ng=NG):
    S = F.setup('HATCN30'); wl = S['wl']; E = P.HC / wl
    rb = [r for r in json.load(open(W + 'hatcn_fits.json'))['fits'] if len(r['sheets']) == 1 and r['variant'] == 'uniaxial'][0]; Nb = F.nk_of(rb, wl)
    edges = np.linspace(E_LO, E_HI, ng + 1); wd = edges[1] - edges[0]; e2 = (Nb**2).imag
    spec = [((max(float(np.interp(0.5 * (a + b), E[::-1], e2[::-1])), 0.05), 1.3 * wd, 0.5 * (a + b)), (a, b), (0.3 * wd, 4 * wd)) for a, b in zip(edges[:-1], edges[1:])]
    head = dict(einf=(1.5, 1.0, 4.0), pole_amp=(30.0, 0.0, 400.0), pole_en=(0.5 * sum(POLE), *POLE)); nh = 3
    xs, lo, hi = GO.to_basis(E, Nb**2, spec, 40.0, head, None)
    names = ['d', 's'] + list(head) + ['%s%d' % (k, i + 1) for i in range(ng) for k in ('Amp', 'Br', 'En')]
    lo = np.r_[5.0, 0.3, lo]; hi = np.r_[80.0, 1.8, hi]; x0 = np.clip(np.r_[rb['struct']['d_HATCN30'], rb['struct']['s'], xs], lo + 1e-9, hi - 1e-9)
    zz = (wl >= ZERO) if ZERO > 0 else np.zeros(len(wl), bool); nm_ = 3 * len(wl) * len(S['ang'])
    def res(x):
        N = GO.disp(E, x[2:2 + nh], x[2 + nh:], head, None); return np.r_[P.resid(F.model(S, N, x[0], x[1]), S['meas']), PEN_W * (N**2).imag[zz]]
    r = least_squares(res, x0, bounds=(lo, hi), x_scale='jac', max_nfev=600)
    return dict(ng=ng, zero=ZERO, mse=float(P.mse_ncs(r.fun[:nm_], len(r.x))), mse_basis=rb['mse'], parms=GO.summary(r, lo, hi, names, nm_), x=[float(v) for v in r.x], head={k: list(v) for k, v in head.items()})


def nk(r, wl):
    x = np.array(r['x']); return GO.disp(P.HC / wl, x[2:5], x[5:], {k: tuple(v) for k, v in r['head'].items()}, None)


def main():
    r = run(); json.dump(r, open(W + 'hatcn_genosc.json', 'w'), indent=1); p = r['parms']; d, s = p['d']['v'], p['s']['v']
    wl = np.arange(246.0, 1000.1, 2.0); No = nk(r, wl); Ne = np.sqrt(1 + s * (No**2 - 1) + 0j); Ni = np.sqrt((2 * No**2 + Ne**2) / 3)
    np.savetxt(W + 'nk_HATCN.csv', np.c_[wl, No.real, No.imag, Ne.real, Ne.imag, Ni.real, Ni.imag], delimiter=',', fmt='%.5f', comments='',
               header='# HATCN on Si (film of 30 nm nominal), uniaxial Gen-Osc fit (%d Gaussians): d = %.1f nm, s = %.2f, MSE %.2f. n_iso, k_iso from eps_iso = (2 eps_o + eps_e) / 3\nwavelength_nm,n_o,k_o,n_e,k_e,n_iso,k_iso' % (r['ng'], d, s, r['mse']))
    print('Gen-Osc, %d Gaussians: MSE %.2f (dense basis %.2f) | d %.2f +- %.2f nm, s %.3f +- %.3f' % (r['ng'], r['mse'], r['mse_basis'], d, p['d']['ci'], s, p['s']['ci']))
    print('  Gaussians (Amp, Br, En eV -> nm): ' + '  '.join('%.2f %.2f %.2f->%.0f' % (p['Amp%d' % i]['v'], p['Br%d' % i]['v'], p['En%d' % i]['v'], P.HC / p['En%d' % i]['v']) for i in range(1, r['ng'] + 1)))
    print('  n_o k_o | n_e | n_iso at ' + '  '.join('%d: %.3f %.4f | %.3f | %.3f' % (w, np.interp(w, wl, No.real), np.interp(w, wl, No.imag), np.interp(w, wl, Ne.real), np.interp(w, wl, Ni.real)) for w in (300, 350, 400, 450, 500, 550, 633, 800)))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    rb = [q for q in json.load(open(W + 'hatcn_fits.json'))['fits'] if len(q['sheets']) == 1 and q['variant'] == 'uniaxial'][0]; Nb = F.nk_of(rb, wl)
    fig, ax = plt.subplots(2, 3, figsize=(17, 8))
    for a, f, t in ((ax[0, 0], np.real, 'n'), (ax[1, 0], np.imag, 'k')):
        a.plot(wl, f(No), 'C3', label='in-plane n_o' if t == 'n' else None); a.plot(wl, f(Ne), 'C3--', label='out-of-plane n_e' if t == 'n' else None); a.plot(wl, f(Ni), 'k', lw=1.1, label='isotropic equivalent' if t == 'n' else None)
        a.plot(wl, f(Nb), color='0.6', lw=0.8, label='in-plane, dense basis (previous)' if t == 'n' else None); a.set_title('HATCN: ' + t)
    ax[0, 0].legend(fontsize=8)
    m = (wl >= 380) & (wl <= 520); ax[0, 2].plot(wl[m], No.real[m], 'C3', label='Gen-Osc'); ax[0, 2].plot(wl[m], Nb.real[m], color='0.5', label='dense basis (previous)'); ax[0, 2].set_title('in-plane n, 380-520 nm'); ax[0, 2].legend(fontsize=8)
    ax[1, 2].plot(wl[m], No.imag[m], 'C3'); ax[1, 2].plot(wl[m], Nb.imag[m], color='0.5'); ax[1, 2].set_title('in-plane k, 380-520 nm')
    S = F.setup('HATCN30', step=1); psi, dl = P.psidelta(*F.model(S, nk(r, S['wl']), d, s))
    for q, c in zip((0, 2, 4), ('C0', 'C1', 'C2')):
        ax[0, 1].plot(S['wl'][::2], S['d']['psi'][::2, q], 'k.', ms=1.5); ax[0, 1].plot(S['wl'], psi[:, q], color=c, lw=1, label='%.0f deg' % S['ang'][q])
        ax[1, 1].plot(S['wl'][::2], np.mod(S['d']['del'][::2, q], 360), 'k.', ms=1.5); ax[1, 1].plot(S['wl'], np.mod(dl[:, q], 360), color=c, lw=1)
    ax[0, 1].set_title('HATCN30 Psi: measured (dots) and model, %.1f nm, MSE %.1f' % (d, r['mse'])); ax[1, 1].set_title('Delta'); ax[0, 1].legend(fontsize=8)
    for a in ax.ravel(): a.set_xlabel('wavelength (nm)'); a.grid(alpha=0.3)
    for a in ax[:, :2].ravel(): a.set_xlim(246, 1000)
    fig.tight_layout(); fig.savefig(W + 'hatcn_nk.png', dpi=140)


if __name__ == '__main__':
    main()
