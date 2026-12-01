"""n,k tables and figures from b3_fits.json.
B3 sheets (and B3:Cs2CO3): uniaxial fit -> n_o, k_o, n_e, k_e.  Bphen sheets (and Bphen:Cs2CO3): isotropic fit."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import b3_load as L, b3_fit as F, gp_model as P
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, '')
# identity found by the fit: sheet -> (material, variant used)
ID = dict(B3_1=('B3', 'uniaxial'), Bphen_2=('B3', 'uniaxial'), Bphen_1=('Bphen', 'free'), Bphen_3=('Bphen', 'free'),
          B3_cs_1=('B3:Cs2CO3', 'uniaxial'), B3_cs_2=('B3:Cs2CO3', 'uniaxial'), Bphen_cs_1=('Bphen:Cs2CO3', 'free'), Bphen_cs_2=('Bphen:Cs2CO3', 'free'))


def main():
    J = json.load(open(W + 'b3_fits.json')); R = {(r['sheet'], r['variant']): r for r in J['fits']}
    wl = np.arange(246.0, 1000.1, 2.0); fig, ax = plt.subplots(2, 2, figsize=(11, 7.5)); col = dict(zip(L.SHEETS, plt.cm.tab10(range(8))))
    for sh in L.SHEETS:
        mat, var = ID[sh]; r = R[(sh, var)]; N = F.nk_of(r, wl); s = r['struct'].get('s', 1.0); Ne = np.sqrt(1 + s * (N**2 - 1) + 0j)
        np.savetxt(W + 'nk_%s.csv' % sh, np.c_[wl, N.real, N.imag, Ne.real, Ne.imag], delimiter=',', fmt='%.5f',
                   header='%s saved as %s, d = %.1f nm, %s, MSE %.2f\nwavelength_nm,n_o,k_o,n_e,k_e' % (mat, sh, r['struct']['d'], 'uniaxial s = %.2f' % s if var == 'uniaxial' else 'isotropic', r['mse']))
        a = ax[0] if sh in L.UNDOPED else ax[1]; lab = '%s (%s) %.0f nm' % (sh, mat, r['struct']['d'])
        a[0].plot(wl, N.real, color=col[sh], label=lab); a[1].plot(wl, N.imag, color=col[sh], label=lab)
        if var == 'uniaxial': a[0].plot(wl, Ne.real, '--', color=col[sh]); a[1].plot(wl, Ne.imag, '--', color=col[sh])
    for a, t in zip(ax, ('undoped', 'Cs2CO3-doped')):
        a[0].set_ylabel('n'); a[1].set_ylabel('k'); a[0].set_title(t + ': n (solid in-plane, dashed out-of-plane)'); a[1].set_title(t + ': k')
        for b in a: b.set_xlabel('wavelength (nm)'); b.legend(fontsize=7); b.set_xlim(246, 1000)
    fig.tight_layout(); fig.savefig(W + 'b3_nk.png', dpi=140); plt.close(fig)
    # measured vs model, 65 deg, undoped
    fig, ax = plt.subplots(2, 4, figsize=(15, 6))
    for i, sh in enumerate(L.UNDOPED):
        S = F.setup(sh, step=1); j = 4
        ax[0, i].plot(S['wl'], S['d']['psi'][:, j], 'k.', ms=2, label='measured')
        for var, c in (('free', 'C0'), ('uniaxial', 'C3')):
            r = R[(sh, var)]; m = F.model(S, F.nk_of(r, S['wl']), r['struct']['d'], r['struct'].get('s', 1.0)); psi, dl = P.psidelta(*m)
            ax[0, i].plot(S['wl'], psi[:, j], color=c, lw=1, label='%s, MSE %.1f' % ('isotropic' if var == 'free' else 'uniaxial', r['mse'])); ax[1, i].plot(S['wl'], np.mod(dl[:, j], 360), color=c, lw=1)
        ax[1, i].plot(S['wl'], np.mod(S['d']['del'][:, j], 360), 'k.', ms=2); ax[0, i].set_title('%s -> %s' % (sh, ID[sh][0])); ax[0, i].legend(fontsize=7)
        ax[0, i].set_ylabel('Psi 65 deg'); ax[1, i].set_ylabel('Delta 65 deg'); ax[1, i].set_xlabel('wavelength (nm)')
    fig.tight_layout(); fig.savefig(W + 'b3_fit_undoped.png', dpi=140); plt.close(fig)
    print('written to', W)


if __name__ == '__main__':
    main()
