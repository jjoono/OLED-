"""Loader for summary.xlsx (HATCN set): sheets HATCN<t> and HATCN<t>_Ag<a>, t = 2 / 4 / 6 / 30 nm nominal HATCN on Si,
a = 3 / 5 / 25 nm nominal Ag on top.  45-65 deg in 5 deg steps, 245.8-1688 nm, Psi/Delta interleaved by angle."""
import os as _os
import numpy as np

XL = _os.environ.get('HATCN_XLSX', 'summary.xlsx')
ANG = np.arange(45.0, 66.0, 5.0)
BARE = ('HATCN2', 'HATCN4', 'HATCN6', 'HATCN30'); NOM = dict(HATCN2=2.0, HATCN4=4.0, HATCN6=6.0, HATCN30=30.0)
CLEAN = _os.environ.get('HATCN_CLEAN')          # hatcn_clean.npz of hc_clean.py: Psi, Delta with the instrument pattern removed
_C = {}


def raw(sh):
    if sh not in _C:
        import openpyxl
        ws = openpyxl.load_workbook(XL, data_only=True, read_only=True)[sh]
        _C[sh] = np.array([[np.nan if c is None else c for c in r[:11]] for r in ws.iter_rows(values_only=True) if isinstance(r[0], (int, float))], float)
    return _C[sh]


def load(sh, lo=0.0, hi=1e9, step=1):
    a = raw(sh)
    if CLEAN and sh in BARE:
        if 'clean' not in _C: _C['clean'] = dict(np.load(CLEAN))
        a = a.copy(); a[:, 1:11:2] = _C['clean']['psi_' + sh]; a[:, 2:11:2] = _C['clean']['del_' + sh]
    m = (a[:, 0] >= lo) & (a[:, 0] <= hi); a = a[m][::step]; psi, dl = a[:, 1:11:2], a[:, 2:11:2]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=a[:, 0], ang=ANG, psi=psi, **{'del': dl}, N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))


if __name__ == '__main__':
    for sh in BARE:
        d = load(sh, 246, 1000); print('%-8s psi, delta (65 deg) at 250/300/400/633/1000: ' % sh + ' '.join('%5.1f %6.1f |' % (np.interp(w, d['wl'], d['psi'][:, 4]), np.interp(w, d['wl'], np.mod(d['del'][:, 4], 360))) for w in (250, 300, 400, 633, 1000)))
