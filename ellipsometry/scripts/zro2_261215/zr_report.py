"""Summary of the ZrO2 set from mod_zro2/mod_check.json (the Gen-Osc result that is in the .mod files):
zro2_summary.csv, nk_ZrO2_<film>.csv, zro2_nk.png (n, k of the fifteen films; thickness and roughness per film),
zro2_fit.png (measured against model at the four angles, three films)."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__))
for p in ('', '../grahil_perov_261124'): sys.path.insert(0, _os.path.join(_H, p))
import gp_model as P, gp_make_mod as MM, zr_load as L, zr_fit as F, zr_mod as Z
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, '')


def main():
    C = json.load(open(Z.OUT + 'mod_check.json')); wl = np.arange(246.0, 1000.1, 2.0)
    fig, ax = plt.subplots(1, 4, figsize=(21, 5)); col = {a: c for a, c in zip('123', ('C0', 'C1', 'C2'))}; rows = []
    for c in C:
        m = MM.parse(Z.OUT + c['file']); N = np.sqrt(m['layers'][2]['eps'](wl).astype(complex)); N = np.where(N.imag < 0, -N, N); a = c['name'][0]
        np.savetxt(W + 'nk_ZrO2_%s.csv' % c['name'], np.c_[wl, N.real, N.imag], delimiter=',', fmt='%.5f', header='ZrO2 %s, d = %.2f nm, roughness %.2f nm, MSE %.2f\nwavelength_nm,n,k' % (c['name'], c['d_nm'], c['roughness_nm'], c['mse_file']))
        ax[0].plot(wl, N.real, color=col[a], lw=0.9, label='series %s' % a if c['name'].endswith('_1') else None); ax[1].plot(wl, N.imag, color=col[a], lw=0.9)
        rows.append((c['name'], c['d_nm'], c['roughness_nm'], c['d_nm'] + 0.5 * c['roughness_nm'], c['mse_file'], *[float(np.interp(w, wl, N.real)) for w in (450, 550, 633)], float(np.interp(300, wl, N.imag))))
    np.savetxt(W + 'zro2_summary.csv', np.array([r[1:] for r in rows]), delimiter=',', fmt='%.4f', comments='',
               header='# rows in the order ' + ' '.join(r[0] for r in rows) + '\nd_nm,roughness_nm,d_plus_half_roughness_nm,MSE,n450,n550,n633,k300')
    x = np.arange(len(rows)); ax[2].bar(x, [r[1] for r in rows], color=[col[r[0][0]] for r in rows], label='ZrO2'); ax[2].bar(x, [r[2] for r in rows], bottom=[r[1] for r in rows], color='0.7', label='roughness layer')
    ax[2].set_xticks(x); ax[2].set_xticklabels([r[0] for r in rows], rotation=90); ax[2].set_ylabel('nm'); ax[2].set_title('thickness'); ax[2].legend(fontsize=8); ax[2].set_ylim(40, 82)
    ax[3].scatter([r[1] for r in rows], [r[2] for r in rows], c=[col[r[0][0]] for r in rows])
    for r in rows: ax[3].annotate(r[0], (r[1], r[2]), fontsize=7, xytext=(3, 3), textcoords='offset points')
    ax[3].set_xlabel('ZrO2 thickness (nm)'); ax[3].set_ylabel('roughness layer (nm)'); ax[3].set_title('roughness against thickness'); ax[3].grid(alpha=0.3)
    ax[0].set_title('n'); ax[1].set_title('k'); ax[0].legend(fontsize=8)
    for a in ax[:2]: a.set_xlabel('wavelength (nm)'); a.set_xlim(246, 1000); a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(W + 'zro2_nk.png', dpi=140); plt.close(fig)
    best, worst = min(C, key=lambda c: c['mse_file'])['name'], max(C, key=lambda c: c['mse_file'])['name']; mid = sorted(C, key=lambda c: c['mse_file'])[len(C) // 2]['name']
    fig, ax = plt.subplots(2, 3, figsize=(16, 7.5))
    for i, name in enumerate((best, mid, worst)):
        c = [q for q in C if q['name'] == name][0]; m = MM.parse(Z.OUT + c['file']); d = L.load(name, F.LO, F.HI, 1); w = d['wl']; N = np.sqrt(m['layers'][2]['eps'](w).astype(complex)); N = np.where(N.imag < 0, -N, N)
        psi, dl = P.psidelta(*Z.stack(d, w, N, c['d_nm'], c['roughness_nm']))
        for q in range(4):
            ax[0, i].plot(w[::3], d['psi'][::3, q], 'k.', ms=1.5); ax[0, i].plot(w, psi[:, q], color='C%d' % q, lw=1, label='%.0f deg' % d['ang'][q])
            ax[1, i].plot(w[::3], np.mod(d['del'][::3, q], 360), 'k.', ms=1.5); ax[1, i].plot(w, np.mod(dl[:, q], 360), color='C%d' % q, lw=1)
        ax[0, i].set_title('ZrO2 %s: %.1f nm + %.1f nm roughness, MSE %.1f' % (name, c['d_nm'], c['roughness_nm'], c['mse_file'])); ax[0, i].legend(fontsize=7); ax[0, i].set_ylabel('Psi'); ax[1, i].set_ylabel('Delta'); ax[1, i].set_xlabel('wavelength (nm)')
    fig.tight_layout(); fig.savefig(W + 'zro2_fit.png', dpi=130); plt.close(fig)
    print('%-4s %7s %6s %8s %6s %6s %6s %6s %6s' % ('film', 'd', 'rough', 'd+r/2', 'MSE', 'n450', 'n550', 'n633', 'k300'))
    for r in rows: print('%-4s %7.2f %6.2f %8.2f %6.2f %6.3f %6.3f %6.3f %6.4f' % r)
    a = np.array([r[1:] for r in rows]); print('mean ', ' '.join('%.3f' % v for v in a.mean(0))); print('sd   ', ' '.join('%.3f' % v for v in a.std(0)))


if __name__ == '__main__':
    main()
