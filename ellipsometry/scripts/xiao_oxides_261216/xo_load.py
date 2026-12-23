"""Loader for the second Xiao set: fourteen CompleteEASE exports Xiao_<name>.xlsx, one film on Si each
(IZO_3_1..3, SiO2_2_1..3, Ta2O5_1_1..3, largeZrO2_1_1..5), sheets Psi / Delta / Depolarization,
45 / 55 / 65 / 75 deg, 245.8-1688 nm."""
import os as _os, glob
import numpy as np

DIR = _os.environ.get('XO_DIR', '.')
ANG = np.array([45.0, 55.0, 65.0, 75.0])
FILMS = tuple(['IZO_3_%d' % i for i in (1, 2, 3)] + ['SiO2_2_%d' % i for i in (1, 2, 3)] + ['Ta2O5_1_%d' % i for i in (1, 2, 3)] + ['largeZrO2_1_%d' % i for i in (1, 2, 3, 4, 5)])
if _os.environ.get('XO_FILMS'): FILMS = tuple(_os.environ['XO_FILMS'].split(','))      # another list of names (Xiao_<name>.xlsx)
_C = {}


def material(name): return name.split('_')[0].replace('large', '')


def raw(name):
    if name not in _C:
        import openpyxl
        wb = openpyxl.load_workbook(_os.path.join(DIR, 'Xiao_%s.xlsx' % name), data_only=True, read_only=True); out = {}
        for sh in ('Psi', 'Delta', 'Depolarization'):
            out[sh] = np.array([[np.nan if c is None else c for c in r[:5]] for r in wb[sh].iter_rows(values_only=True) if isinstance(r[0], (int, float))], float)
        _C[name] = out
    return _C[name]


def load(name, lo=0.0, hi=1e9, step=1):
    r = raw(name); wl = r['Psi'][:, 0]; m = (wl >= lo) & (wl <= hi); psi, dl = r['Psi'][m][::step, 1:], r['Delta'][m][::step, 1:]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=wl[m][::step], ang=ANG, psi=psi, **{'del': dl}, dep=r['Depolarization'][m][::step, 1:], N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))
