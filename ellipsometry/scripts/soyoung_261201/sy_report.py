"""Doping series ASCL_0 / 20 / 50 / 100 -> $ELLIPS_OUT/soyoung/
  <sheet>_nk.csv       wavelength_nm, n, k (isotropic fit), n_o, k_o, n_e, k_e (uniaxial fit)
  soyoung_summary.png  Psi / Delta fits (uniaxial model), n and k of the four films, thickness scan"""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
ELLIPS_OUT  = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sy_load as L, sy_fit as F, gp_model as P
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

W = _os.path.join(ELLIPS_OUT, ''); OUT = _os.path.join(ELLIPS_OUT, 'soyoung', '')
INK, INK2, MUTED, GRID, AXIS, SURF = '#0b0b0b', '#52514e', '#898781', '#e1e0d9', '#c3c2b7', '#fcfcfb'
SEQ = ['#9cc3ee', '#5b9be0', '#2a78d6', '#154a8a']                 # one hue, light to dark = 0 -> 100 %


def style(a):
    a.set_facecolor(SURF); a.grid(color=GRID, lw=0.6); a.tick_params(colors=MUTED, labelsize=8)
    for s in a.spines.values(): s.set_color(AXIS)


def main():
    _os.makedirs(OUT, exist_ok=True); J = json.load(open(W + 'soyoung_fits.json')); pick = lambda sh, v: [r for r in J['fits'] if r['sheet'] == sh and r['variant'] == v][0]
    wl = np.arange(246.0, 1000.5, 1.0); lab = dict(color=INK2, fontsize=8.5); ttl = dict(color=INK, fontsize=9.5, loc='left')
    fig = plt.figure(figsize=(14, 9.5), facecolor=SURF); gs = fig.add_gridspec(3, 4, hspace=0.42, wspace=0.3, left=0.05, right=0.985, top=0.94, bottom=0.07)
    axn, axk, axs = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1]), fig.add_subplot(gs[2, 2:4])
    for i, sh in enumerate(L.SHEETS):
        iso, uni = pick(sh, 'free'), pick(sh, 'uniaxial'); Ni = F.nk_of(iso, wl); No = F.nk_of(uni, wl); Ne = np.sqrt(1 + uni['struct']['s'] * (No**2 - 1))
        np.savetxt(OUT + sh + '_nk.csv', np.c_[wl, Ni.real, Ni.imag, No.real, No.imag, Ne.real, Ne.imag], delimiter=',', fmt='%.5f', comments='', header='wavelength_nm,n,k,n_o,k_o,n_e,k_e')
        S = F.setup(sh, F.LO, F.HI, 1); ps, dl = P.psidelta(*F.model(S, F.nk_of(uni, S['wl']), uni['struct']['d'], uni['struct']['s'])); d = S['d']
        for j, (key, mod) in enumerate((('psi', ps), ('del', dl))):
            a = fig.add_subplot(gs[j, i]); style(a)
            for k in (0, 2, 4, 6):
                c = plt.cm.viridis(0.15 + 0.11 * k); y = (d[key][:, k] % 360).copy() if key == 'del' else d[key][:, k].copy(); mm = mod[:, k].copy()
                for arr in (y, mm): arr[np.r_[False, np.abs(np.diff(arr)) > 180]] = np.nan
                a.plot(S['wl'], y, color=c, lw=2.8, alpha=0.35); a.plot(S['wl'], mm, color=c, lw=1.0, label='%g°' % L.ANG[k])
            if j == 0:
                a.set_title('%s: %.1f nm, MSE %.1f' % (sh, uni['struct']['d'], uni['mse']), **ttl); a.set_ylabel('Ψ (deg)' if i == 0 else '', **lab)
                if i == 0: a.legend(frameon=False, fontsize=7, labelcolor=INK2, ncol=2)
            else: a.set_xlabel('wavelength (nm)', **lab); a.set_ylabel('Δ (deg)' if i == 0 else '', **lab)
        axn.plot(wl, Ni.real, color=SEQ[i], lw=1.7, label=sh); axk.plot(wl, Ni.imag, color=SEQ[i], lw=1.7, label=sh)
        sa = [a_ for a_ in J['stage_a'] if a_['sheet'] == sh][0]; axs.semilogy([o['d'] for o in sa['scan']], [o['mse'] for o in sa['scan']], color=SEQ[i], lw=1.7, label='%s: %.1f nm' % (sh, sa['d']))
    for a, t, y in ((axn, 'Refractive index (isotropic fit)', 'n'), (axk, 'Extinction coefficient (isotropic fit)', 'k')):
        style(a); a.set_title(t, **ttl); a.set_xlabel('wavelength (nm)', **lab); a.set_ylabel(y, **lab); a.legend(frameon=False, fontsize=7.5, labelcolor=INK2)
    axk.set_xlim(246, 700)
    style(axs); axs.axvline(40, color=MUTED, lw=1, ls=(0, (4, 2))); axs.set_xlabel('imposed thickness (nm)', **lab); axs.set_ylabel('MSE, 650-1000 nm', **lab)
    axs.set_title('Thickness scan in the transparent range (Cauchy index refitted; dashed: nominal 40 nm)', **ttl); axs.legend(frameon=False, fontsize=7.5, labelcolor=INK2, loc='upper right')
    fig.suptitle('Thick lines measured, thin lines model (uniaxial fit); four of the seven angles shown', color=INK2, fontsize=8.5, x=0.05, ha='left', y=0.985)
    fig.savefig(OUT + 'soyoung_summary.png', dpi=170, facecolor=SURF, bbox_inches='tight'); print('->', OUT)


if __name__ == '__main__':
    main()
