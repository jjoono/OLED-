"""Instrument pattern in the HATCN data, and its removal.

The four bare sheets share a fine ripple in Delta (and, much weaker, Psi) at fixed wavelengths: after a high-pass
(data minus a cubic Savitzky-Golay smooth over 31 points, about 50 nm) the three thin films (2 / 4 / 6 nm, nearly
bare Si, which has no structure above 380 nm) correlate at 0.7-0.9 with one another and with the 30 nm film.  A
pattern that does not care about the film is the instrument's.

Correction (FROM nm upward, tapered in over 20 nm): the median of the high-pass of the three thin films, per angle,
is subtracted from Psi and Delta of HATCN30; for a thin film the median of the other two thin films is used.
Below FROM the high-pass is dominated by the critical points of Si and by the HATCN bands, and nothing is removed.
Isolated outliers left after that (more than 8 robust sigma, and at least 0.16 deg, from a 7-point median) are
replaced by the median.
-> hatcn_clean.npz (read by hc_load when HATCN_CLEAN points at it), hatcn_clean.png"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H)
import hc_load as L
from scipy.signal import savgol_filter, medfilt

W = _os.path.join(ELLIPS_OUT, ''); FROM = 380.0; WIN = 31


def hp(y): return y - savgol_filter(y, WIN, 3)


def main():
    _os.environ.pop('HATCN_CLEAN', None); L.CLEAN = None
    D = {sh: L.load(sh) for sh in L.BARE}; wl = D['HATCN2']['wl']; taper = np.clip((wl - FROM) / 20.0, 0, 1)[:, None]
    dl = {sh: np.rad2deg(np.unwrap(np.deg2rad(D[sh]['del']), axis=0)) for sh in L.BARE}
    H = {sh: dict(psi=np.stack([hp(D[sh]['psi'][:, j]) for j in range(5)], 1), dl=np.stack([hp(dl[sh][:, j]) for j in range(5)], 1)) for sh in L.BARE}
    out = {}; rep = {}
    for sh in L.BARE:
        ref = [s for s in L.BARE[:3] if s != sh]; pat = {k: np.median([H[s][k] for s in ref], 0) * taper for k in ('psi', 'dl')}
        psi = D[sh]['psi'] - pat['psi']; de = dl[sh] - pat['dl']; n_out = 0
        for y in (psi, de):
            for j in range(5):
                r = y[:, j] - medfilt(y[:, j], 7); sc = np.maximum(1.4826 * medfilt(np.abs(r), 41), 0.02); bad = (np.abs(r) > 8 * sc) & (wl >= FROM); y[bad, j] = medfilt(y[:, j], 7)[bad]; n_out += int(bad.sum())
        out['psi_' + sh] = psi; out['del_' + sh] = de; m = (wl >= 400) & (wl <= 1000)
        rep[sh] = (float(np.sqrt(np.mean(pat['psi'][m]**2))), float(np.sqrt(np.mean(pat['dl'][m]**2))), float(np.sqrt(np.mean(H[sh]['dl'][m]**2))), float(np.sqrt(np.mean(np.stack([hp(de[:, j]) for j in range(5)], 1)[m]**2))), n_out)
        print('%-8s pattern removed 400-1000 nm: Psi %.3f deg rms, Delta %.3f deg rms | fine structure of Delta %.3f -> %.3f deg | isolated outliers replaced: %d' % (sh, *rep[sh]))
    np.savez(W + 'hatcn_clean.npz', wl=wl, **out)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(13, 7.5), sharex=True); m = (wl >= 380) & (wl <= 1000)
    for sh, c in zip(L.BARE, ('C0', 'C1', 'C2', 'k')): ax[0].plot(wl[m], H[sh]['dl'][m, 4], color=c, lw=0.9, label=sh)
    ax[0].set_title('fine structure of Delta at 65 deg (data minus a 50 nm smooth): the same ripple in all four films'); ax[0].set_ylabel('deg'); ax[0].legend(ncol=4, fontsize=8)
    ax[1].plot(wl[m], H['HATCN30']['dl'][m, 4], 'k', lw=0.9, label='HATCN30 as measured'); ax[1].plot(wl[m], hp(out['del_HATCN30'][:, 4])[m], 'C3', lw=0.9, label='after removing the pattern of the thin films')
    ax[1].set_ylabel('deg'); ax[1].set_xlabel('wavelength (nm)'); ax[1].legend(fontsize=8); ax[1].set_ylim(ax[0].get_ylim())
    for a in ax: a.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(W + 'hatcn_clean.png', dpi=130)


if __name__ == '__main__':
    main()
