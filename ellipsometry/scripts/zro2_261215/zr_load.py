"""Loader for the ZrO2 set: fifteen CompleteEASE exports Xiao_ZrO2_<a>_<b>.xlsx (a = 1..3, b = 1..5), one film
of 50-70 nm on Si each, sheets Psi / Delta / Depolarization, 45 / 55 / 65 / 75 deg, 245.8-1688 nm."""
import os as _os, glob
import numpy as np

DIR = _os.environ.get('ZRO2_DIR', '.')
ANG = np.array([45.0, 55.0, 65.0, 75.0])
FILMS = tuple('%d_%d' % (a, b) for a in (1, 2, 3) for b in (1, 2, 3, 4, 5))
_C = {}


def raw(name):
    if name not in _C:
        import openpyxl
        wb = openpyxl.load_workbook(_os.path.join(DIR, 'Xiao_ZrO2_%s.xlsx' % name), data_only=True, read_only=True); out = {}
        for sh in ('Psi', 'Delta', 'Depolarization'):
            out[sh] = np.array([[np.nan if c is None else c for c in r[:5]] for r in wb[sh].iter_rows(values_only=True) if isinstance(r[0], (int, float))], float)
        _C[name] = out
    return _C[name]


def load(name, lo=0.0, hi=1e9, step=1):
    r = raw(name); wl = r['Psi'][:, 0]; m = (wl >= lo) & (wl <= hi); psi, dl = r['Psi'][m][::step, 1:], r['Delta'][m][::step, 1:]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=wl[m][::step], ang=ANG, psi=psi, **{'del': dl}, dep=r['Depolarization'][m][::step, 1:], N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))


if __name__ == '__main__':
    for n in FILMS:
        d = load(n, 246, 1000)
        print('%-4s %d points | psi, delta (65 deg) at 300/400/633/1000: ' % (n, len(d['wl'])) + ' '.join('%5.1f %6.1f |' % (np.interp(w, d['wl'], d['psi'][:, 2]), np.interp(w, d['wl'], np.mod(d['del'][:, 2], 360))) for w in (300, 400, 633, 1000))
              + ' mean |depol| 246-400: %.1f %%, 400-1000: %.1f %%' % (np.nanmean(np.abs(d['dep'][d['wl'] < 400])), np.nanmean(np.abs(d['dep'][d['wl'] >= 400]))))
