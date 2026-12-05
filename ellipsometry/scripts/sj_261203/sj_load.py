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


def load(name, lo=0.0, hi=1e9, step=1):
    r = raw(name); wl = r['Psi'][:, 0]; m = (wl >= lo) & (wl <= hi); psi, dl = r['Psi'][m][::step, 1:], r['Delta'][m][::step, 1:]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=wl[m][::step], ang=ANG, psi=psi, **{'del': dl}, dep=r['Depolarization'][m][::step, 1:], N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))


if __name__ == '__main__':
    for n in (BARE,) + FILMS:
        d = load(n, 210, 1000)
        print('%-8s %d points | psi, delta (70 deg) at 250/400/633/1000: ' % (n, len(d['wl'])) + ' '.join('%5.1f %6.1f |' % (np.interp(w, d['wl'], d['psi'][:, 1]), np.interp(w, d['wl'], np.mod(d['del'][:, 1], 360))) for w in (250, 400, 633, 1000))
              + ' mean |depol| %.1f %%' % np.nanmean(np.abs(d['dep'])))
