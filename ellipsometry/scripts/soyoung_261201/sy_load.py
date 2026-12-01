"""Loader for Soyoung_summary.xlsx: sheets ASCL_0 / 20 / 50 / 100 (one film per sheet, ~40 nm, differing
only in doping concentration), Si wafer, 45-75 deg in 5 deg steps, 245.8-1688.1 nm.
Psi/Delta interleaved by angle; N, C, S are rebuilt from them."""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
import numpy as np

XL = _os.environ.get('SOYOUNG_XLSX', _os.path.join(ELLIPS_DATA, 'Soyoung_summary.xlsx'))
ANG = np.arange(45.0, 76.0, 5.0); SHEETS = ('ASCL_0', 'ASCL_20', 'ASCL_50', 'ASCL_100')
_C = {}


def raw(sh):
    if sh not in _C:
        import openpyxl
        ws = openpyxl.load_workbook(XL, data_only=True, read_only=True)[sh]
        rows = list(ws.iter_rows(values_only=True)); hdr = [i for i, r in enumerate(rows) if r and r[0] == 'Wavelength (nm)'][0]
        _C[sh] = (rows[hdr], np.array([[np.nan if c is None else c for c in r] for r in rows[hdr + 1:] if isinstance(r[0], (int, float))], float))
    return _C[sh]


def load(sh, lo=0.0, hi=1e9, step=1, angles=None):
    h, a = raw(sh); m = (a[:, 0] >= lo) & (a[:, 0] <= hi); a = a[m][::step]; na = len(ANG)
    psi, dl = a[:, 1:1 + 2 * na:2], a[:, 2:2 + 2 * na:2]
    if angles is not None: psi, dl = psi[:, angles], dl[:, angles]
    p, d = np.deg2rad(psi), np.deg2rad(dl)
    return dict(wl=a[:, 0], ang=ANG if angles is None else ANG[angles], psi=psi, **{'del': dl}, N=np.cos(2 * p), C=np.sin(2 * p) * np.cos(d), S=np.sin(2 * p) * np.sin(d))


if __name__ == '__main__':
    for sh in SHEETS:
        h, a = raw(sh); d = load(sh)
        print(sh, a.shape, 'wl %.1f-%.1f' % (a[0, 0], a[-1, 0]), '| header cells:', [c for c in h if c][:14])
        print('   psi(65 deg) at 250/300/400/550/800/1000: ' + ' '.join('%.1f' % np.interp(w, d['wl'], d['psi'][:, 4]) for w in (250, 300, 400, 550, 800, 1000)))
