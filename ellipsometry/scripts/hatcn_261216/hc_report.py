"""n,k table and figures of HATCN from hatcn_fits.json: the uniaxial fit of the 30 nm-nominal film (in-plane n_o, k_o
and out-of-plane n_e, k_e) and the isotropic equivalent derived from it, eps_iso = (2 eps_o + eps_e) / 3 (the film
with the same molecules oriented at random).  The separate isotropic FIT is not an optical constant of the material -
it is a wrong model compensating with a thinner film (20 nm against 25 nm) - and is drawn only as a thin line."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import hc_load as L, hc_fit as F, gp_model as P
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, '')


def main():
    J = json.load(open(W + 'hatcn_fits.json')); R = {(len(r['sheets']), r['variant']): r for r in J['fits']}; wl = np.arange(246.0, 1000.1, 2.0)
    ru, ri = R[(1, 'uniaxial')], R[(1, 'free')]; s = ru['struct']['s']; No = F.nk_of(ru, wl); Ne = np.sqrt(1 + s * (No**2 - 1) + 0j); Nf = F.nk_of(ri, wl); Ni = np.sqrt((2 * No**2 + Ne**2) / 3); Ni = np.where(Ni.imag < 0, -Ni, Ni)
    np.savetxt(W + 'nk_HATCN.csv', np.c_[wl, No.real, No.imag, Ne.real, Ne.imag, Ni.real, Ni.imag], delimiter=',', fmt='%.5f', comments='',
               header='# HATCN on Si (film of 30 nm nominal), uniaxial fit: d = %.1f nm, s = %.2f, MSE %.2f. n_iso, k_iso from eps_iso = (2 eps_o + eps_e) / 3\nwavelength_nm,n_o,k_o,n_e,k_e,n_iso,k_iso' % (ru['struct']['d_HATCN30'], s, ru['mse']))
    fig, ax = plt.subplots(2, 3, figsize=(16, 8))
    ax[0, 0].plot(wl, No.real, 'C3', label='uniaxial, in-plane (%.1f nm, MSE %.1f)' % (ru['struct']['d_HATCN30'], ru['mse'])); ax[0, 0].plot(wl, Ne.real, 'C3--', label='uniaxial, out-of-plane'); ax[0, 0].plot(wl, Ni.real, 'k', lw=1.2, label='isotropic equivalent, (2 eps_o + eps_e) / 3'); ax[0, 0].plot(wl, Nf.real, 'C0:', lw=0.8, label='isotropic fit (%.1f nm, MSE %.1f): not a material constant' % (ri['struct']['d_HATCN30'], ri['mse']))
    ax[1, 0].plot(wl, No.imag, 'C3'); ax[1, 0].plot(wl, Ne.imag, 'C3--'); ax[1, 0].plot(wl, Ni.imag, 'k', lw=1.2); ax[1, 0].plot(wl, Nf.imag, 'C0:', lw=0.8)
    ax[0, 0].set_title('HATCN: n'); ax[1, 0].set_title('HATCN: k'); ax[0, 0].legend(fontsize=7)
    S = F.setup('HATCN30', step=1)
    for r, c in ((ri, 'C0'), (ru, 'C3')):
        psi, dl = P.psidelta(*F.model(S, F.nk_of(r, S['wl']), r['struct']['d_HATCN30'], r['struct'].get('s', 1.0)))
        for q in (0, 2, 4): ax[0, 1].plot(S['wl'], psi[:, q], color=c, lw=1); ax[1, 1].plot(S['wl'], np.mod(dl[:, q], 360), color=c, lw=1)
    for q in (0, 2, 4): ax[0, 1].plot(S['wl'][::3], S['d']['psi'][::3, q], 'k.', ms=1.5); ax[1, 1].plot(S['wl'][::3], np.mod(S['d']['del'][::3, q], 360), 'k.', ms=1.5)
    ax[0, 1].set_title('HATCN30: Psi at 45 / 55 / 65 deg (dots measured; blue isotropic, red uniaxial)'); ax[1, 1].set_title('HATCN30: Delta')
    if _os.path.exists(W + 'hatcn_scan.json'):
        sc = json.load(open(W + 'hatcn_scan.json'))
        for o, c in zip(sorted({x[1] for x in sc}), ('C0', 'C1', 'C2', 'C4')):
            q = sorted(x for x in sc if x[1] == o); ax[0, 2].plot([x[0] for x in q], [x[2] for x in q], color=c, label='oxide %.2f nm' % o); ax[1, 2].plot([x[0] for x in q], [x[4] for x in q], color=c)
        ax[0, 2].set_title('HATCN30, uniaxial: MSE against imposed thickness'); ax[1, 2].set_title('in-plane n(633) at each imposed thickness'); ax[0, 2].legend(fontsize=8)
        for a in ax[:, 2]: a.set_xlabel('thickness (nm)'); a.grid(alpha=0.3)
    for a in ax[:, :2].ravel(): a.set_xlabel('wavelength (nm)'); a.set_xlim(246, 1000); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(W + 'hatcn_nk.png', dpi=140)
    print('uniaxial: d %.1f, s %.2f, MSE %.2f | n_o, n_e, n_iso (k_iso) at 300/400/450/550/633/800: ' % (ru['struct']['d_HATCN30'], s, ru['mse']) + '  '.join('%.3f %.3f %.3f (%.3f)' % (np.interp(w, wl, No.real), np.interp(w, wl, Ne.real), np.interp(w, wl, Ni.real), np.interp(w, wl, Ni.imag)) for w in (300, 400, 450, 550, 633, 800)))


if __name__ == '__main__':
    main()
