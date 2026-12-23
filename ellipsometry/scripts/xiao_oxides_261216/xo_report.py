"""Figures of the second Xiao set from mod_xiao/mod_check.json (the Gen-Osc result that is in the .mod files):
xo_nk.png (n and k per material), xo_fit.png (measured against model, one film per material)."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__))
for p in ('', '../grahil_perov_261124'): sys.path.insert(0, _os.path.join(_H, p))
import gp_model as P, gp_make_mod as MM, xo_load as L, xo_fit as F, xo_mod as Z
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, ''); MATS = ('IZO', 'SiO2', 'Ta2O5', 'ZrO2')


def nk(c, wl):
    N = np.sqrt(MM.parse(Z.OUT + c['file'])['layers'][2]['eps'](wl).astype(complex)); return np.where(N.imag < 0, -N, N)


def main():
    C = json.load(open(Z.OUT + 'mod_check.json')); wl = np.arange(246.0, 1000.1, 2.0)
    mats = [m for m in MATS if any(c['mat'] == m for c in C)]; cols = ['C%d' % i for i in range(10)] + ['k', '0.5', 'navy', 'olive', 'teal']
    fig, ax = plt.subplots(2, len(mats), figsize=(5 * len(mats) + 2, 8), squeeze=False)
    for j, mat in enumerate(mats):
        for c, col in zip([c for c in C if c['mat'] == mat], cols):
            N = nk(c, wl); lab = '%s: %.1f nm' % (c['name'], c['d_nm']) + (' + %.1f rough' % c['roughness_nm'] if c['roughness_nm'] > 0 else '') + ', MSE %.1f' % c['mse_file']
            ax[0, j].plot(wl, N.real, color=col, label=lab); ax[1, j].plot(wl, N.imag, color=col)
        ax[0, j].set_title(mat + ': n'); ax[1, j].set_title(mat + ': k'); ax[0, j].legend(fontsize=7)
        for a in ax[:, j]: a.set_xlabel('wavelength (nm)'); a.set_xlim(246, 1000); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(W + 'xo_nk.png', dpi=130); plt.close(fig)
    fig, ax = plt.subplots(2, len(mats), figsize=(5 * len(mats) + 2, 8), squeeze=False)
    for j, mat in enumerate(mats):
        c = [c for c in C if c['mat'] == mat][0]; d = L.load(c['name'], F.LO, F.HI, 1); w = d['wl']; psi, dl = P.psidelta(*Z.stack(d, w, nk(c, w), c['d_nm'], c['roughness_nm']))
        for q in range(4):
            ax[0, j].plot(w[::3], d['psi'][::3, q], 'k.', ms=1.5); ax[0, j].plot(w, psi[:, q], color='C%d' % q, lw=1, label='%.0f deg' % d['ang'][q])
            ax[1, j].plot(w[::3], np.mod(d['del'][::3, q], 360), 'k.', ms=1.5); ax[1, j].plot(w, np.mod(dl[:, q], 360), '.', color='C%d' % q, ms=1)
        ax[0, j].set_title('%s: Psi, measured (black) and model' % c['name']); ax[1, j].set_title('Delta'); ax[0, j].legend(fontsize=7)
        for a in ax[:, j]: a.set_xlabel('wavelength (nm)')
    fig.tight_layout(); fig.savefig(W + 'xo_fit.png', dpi=120); plt.close(fig)
    for c in C: print('%-14s %7.2f %5.2f %6.2f | %s | k300 %.3f k400 %.3f' % (c['name'], c['d_nm'], c['roughness_nm'], c['mse_file'], ' '.join('%.3f' % c['nk'][w][0] for w in ('450', '550', '633', '1000')), c['nk']['300'][1], c['nk']['400'][1]))


if __name__ == '__main__':
    main()
