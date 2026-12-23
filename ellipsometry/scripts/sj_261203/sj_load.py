"""Loader for the 261203 set: one CompleteEASE export (.xlsx) per film on Si, sheets Psi / Delta (and Rho, NCS,
Intensity, Depolarization, Sigma), 65 / 70 / 75 deg, 192.4-1688.3 nm.

  bare Si | TAPC | TcTa | B3PYMPM | CS2CO3 | LiF 1, LiF 2 | ZnS 1, Zn 2 (= ZnS 2)"""
import os as _os
import numpy as np

DIR = _os.environ.get('SJ_DIR', '.')
ANG = np.array([65.0, 70.0, 75.0])
FILMS = ('TAPC', 'TcTa', 'B3PYMPM', 'CS2CO3', 'LiF 1', 'LiF 2', 'ZnS 1', 'Zn 2'); BARE = 'bare Si'
_C = {}


def raw(name):
    if name not in _C:
        import openpyxl
        wb = openpyxl.load_workbook(_os.path.join(DIR, name + '.xlsx'), data_only=True, read_only=True); out = {}
        for sh in ('Psi', 'Delta', 'Depolarization'):
            out[sh] = np.array([[np.nan if c is None else c for c in r[:4]] for r in wb[sh].iter_rows(values_only=True) if isinstance(r[0], (int, float))], float)
        _C[name] = out
    return _C[name]


DESPIKE = _os.environ.get('SJ_DESPIKE', '0') == '1'      # replace isolated jumps above DESPIKE_FROM nm by the 7-point median
DESPIKE_FROM = 380.0


def despike(wl, y, nsig=6.0, floor=0.02):
    """y [n_wl, n_ang] (Delta unwrapped by the caller).  A point is a spike when it is more than nsig robust sigma
    (at least nsig x floor deg) from the 7-point running median and at most two neighbours in a row are; below
    DESPIKE_FROM nothing is touched (sharp real structure of the film and of Si).  -> cleaned copy, mask"""
    from scipy.signal import medfilt
    y = y.copy(); bad = np.zeros(y.shape, bool)
    for j in range(y.shape[1]):
        med = medfilt(y[:, j], 7); r = y[:, j] - med; sc = np.maximum(1.4826 * medfilt(np.abs(r), 41), floor); b = (np.abs(r) > nsig * sc) & (wl >= DESPIKE_FROM)
        run = np.convolve(b.astype(int), np.ones(5, int), 'same'); b &= run <= 2; y[b, j] = med[b]; bad[:, j] = b
    return y, bad


def load(name, lo=0.0, hi=1e9, step=1):
    r = raw(name); wl = r['Psi'][:, 0]
    if DESPIKE and 'clean' not in r:
        p_, bp = despike(wl, r['Psi'][:, 1:]); d_, bd = despike(wl, np.rad2deg(np.unwrap(np.deg2rad(r['Delta'][:, 1:]), axis=0))); r['clean'] = (p_, d_, bp, bd)
    P_, D_ = (r['clean'][0], r['clean'][1]) if DESPIKE else (r['Psi'][:, 1:], r['Delta'][:, 1:])
    m = (wl >= lo) & (wl <= hi); psi, dl = P_[m][::step], D_[m][::step]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=wl[m][::step], ang=ANG, psi=psi, **{'del': dl}, dep=r['Depolarization'][m][::step, 1:], N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))


if __name__ == '__main__':
    for n in (BARE,) + FILMS:
        d = load(n, 210, 1000)
        print('%-8s %d points | psi, delta (70 deg) at 250/400/633/1000: ' % (n, len(d['wl'])) + ' '.join('%5.1f %6.1f |' % (np.interp(w, d['wl'], d['psi'][:, 1]), np.interp(w, d['wl'], np.mod(d['del'][:, 1], 360))) for w in (250, 400, 633, 1000))
              + ' mean |depol| %.1f %%' % np.nanmean(np.abs(d['dep'])))
