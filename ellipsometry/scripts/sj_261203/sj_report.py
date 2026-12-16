"""n,k tables and figures from sj_fits.json.  Variant kept per film: PICK."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sj_load as L, sj_fit as F, gp_model as P
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, '')
PICK = {'TAPC': 'uniaxial', 'TcTa': 'uniaxial', 'B3PYMPM': 'uniaxial', 'CS2CO3': 'free', 'LiF 1': 'uniaxial', 'LiF 2': 'uniaxial', 'ZnS 1': 'graded', 'Zn 2': 'graded'}


def main():
    J = json.load(open(W + 'sj_fits.json')); R = {(r['name'], r['variant']): r for r in J['fits']}; geo = (J['bare']['d_ox'], J['bare']['offset'])
    wl = np.arange(210.0, 1000.1, 2.0); fig, ax = plt.subplots(2, 3, figsize=(16, 8)); col = dict(zip(L.FILMS, plt.cm.tab10(range(8))))
    groups = (('TAPC', 'TcTa', 'B3PYMPM'), ('CS2CO3', 'LiF 1', 'LiF 2'), ('ZnS 1', 'Zn 2'))
    for name in L.FILMS:
        r = R[(name, PICK[name])]; N = F.nk_of(r, wl); v = r['struct']; s = v.get('s', 1.0); g = v.get('g', 0.0); Ne = np.sqrt(1 + s * (N**2 - 1) + 0j)
        note = 'uniaxial s = %.2f' % s if s != 1 else ('graded g = %+.2f (mean index given), roughness %.1f nm' % (g, v['d_r']) if g else 'isotropic')
        Ni = np.sqrt((2 * N**2 + Ne**2) / 3); Ni = np.where(Ni.imag < 0, -Ni, Ni)          # isotropic equivalent: eps_iso = (2 eps_o + eps_e) / 3
        np.savetxt(W + 'nk_%s.csv' % name.replace(' ', '_'), np.c_[wl, N.real, N.imag, Ne.real, Ne.imag, Ni.real, Ni.imag], delimiter=',', fmt='%.5f',
                   header='%s, d = %.1f nm, %s, MSE %.2f, angle offset %+.2f deg, oxide %.2f nm\nwavelength_nm,n_o,k_o,n_e,k_e,n_iso,k_iso' % (name, v['d'], note, r['mse'], geo[1], geo[0]))
        j = [i for i, gq in enumerate(groups) if name in gq][0]; lab = '%s %.1f nm' % (name, v['d']) + (', s %.2f' % s if s != 1 else '')
        ax[0, j].plot(wl, N.real, color=col[name], label=lab); ax[1, j].plot(wl, N.imag, color=col[name], label=lab)
        if s != 1: ax[0, j].plot(wl, Ne.real, '--', color=col[name]); ax[1, j].plot(wl, Ne.imag, '--', color=col[name])
    for j in range(3):
        ax[0, j].set_title('n (solid in-plane, dashed out-of-plane)'); ax[1, j].set_title('k'); ax[0, j].set_ylabel('n'); ax[1, j].set_ylabel('k')
        for a in ax[:, j]: a.set_xlabel('wavelength (nm)'); a.legend(fontsize=8); a.set_xlim(210, 1000); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(W + 'sj_nk.png', dpi=140); plt.close(fig)
    fig, ax = plt.subplots(4, 4, figsize=(18, 13))
    for i, name in enumerate(L.FILMS):
        S = F.setup(name, geo, step=1); a0, a1 = ax[2 * (i // 4), i % 4], ax[2 * (i // 4) + 1, i % 4]
        for var, c in (('free', 'C0'), (PICK[name], 'C3')):
            r = R[(name, var)]; v = r['struct']; psi, dl = P.psidelta(*F.model(S, F.nk_of(r, S['wl']), v['d'], v.get('s', 1.0), v.get('d_r', 0.0), v.get('g', 0.0)))
            for q, ls in enumerate(('-', '--', ':')):
                a0.plot(S['wl'], psi[:, q], ls, color=c, lw=1, label='%s, MSE %.1f' % ('isotropic' if var == 'free' else var, r['mse']) if q == 0 else None); a1.plot(S['wl'], np.mod(dl[:, q], 360), ls, color=c, lw=1)
            if PICK[name] == 'free': break
        for q in range(3): a0.plot(S['wl'][::3], S['d']['psi'][::3, q], 'k.', ms=1.5); a1.plot(S['wl'][::3], np.mod(S['d']['del'][::3, q], 360), 'k.', ms=1.5)
        a0.set_title('%s, %.1f nm' % (name, R[(name, PICK[name])]['struct']['d'])); a0.legend(fontsize=7); a0.set_ylabel('Psi (65 / 70 / 75 deg)'); a1.set_ylabel('Delta'); a1.set_xlabel('wavelength (nm)')
    fig.tight_layout(); fig.savefig(W + 'sj_fit.png', dpi=120); plt.close(fig)
    print('%-8s %-9s %5s %7s %5s %5s %5s | n,k 450 / 550 / 633' % ('film', 'model', 'MSE', 'd', 's', 'd_r', 'g'))
    for name in L.FILMS:
        r = R[(name, PICK[name])]; v = r['struct']
        print('%-8s %-9s %5.2f %7.1f %5.2f %5.1f %+5.2f | ' % (name, PICK[name], r['mse'], v['d'], v.get('s', 1), v.get('d_r', 0), v.get('g', 0)) + '  '.join('%.3f %.3f' % tuple(r['nk'][w]) for w in ('450', '550', '633')))


if __name__ == '__main__':
    main()
