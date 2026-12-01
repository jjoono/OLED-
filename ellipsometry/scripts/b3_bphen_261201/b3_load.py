"""Loader for B3_Bphen_Cs2CO3.xlsx: eight sheets, one film on a Si wafer each, 45-75 deg in 5 deg steps,
245.8-1688.1 nm, Psi/Delta interleaved by angle (the layout of Soyoung_summary.xlsx).

  B3_1, Bphen_1, Bphen_2, Bphen_3   undoped, ~50 nm; two of them are B3 and two Bphen (saved under wrong names)
  B3_cs_1, B3_cs_2                  B3:Cs2CO3, ~150 nm
  Bphen_cs_1, Bphen_cs_2            Bphen:Cs2CO3, ~200 nm"""
import os as _os
ELLIPS_DATA = _os.environ.get('ELLIPS_DATA', '.')
import numpy as np

XL = _os.environ.get('B3_XLSX', _os.path.join(ELLIPS_DATA, 'B3_Bphen_Cs2CO3.xlsx'))
ANG = np.arange(45.0, 76.0, 5.0)
UNDOPED = ('B3_1', 'Bphen_1', 'Bphen_2', 'Bphen_3'); DOPED = ('B3_cs_1', 'B3_cs_2', 'Bphen_cs_1', 'Bphen_cs_2'); SHEETS = UNDOPED + DOPED
D_NOM = dict(B3_1=50.0, Bphen_1=50.0, Bphen_2=50.0, Bphen_3=50.0, B3_cs_1=150.0, B3_cs_2=150.0, Bphen_cs_1=200.0, Bphen_cs_2=200.0)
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
    D = {sh: load(sh, 246, 1000) for sh in SHEETS}
    for sh in SHEETS:
        d = D[sh]; print('%-11s psi(65 deg) at 250/300/400/550/800/1000: ' % sh + ' '.join('%5.1f' % np.interp(w, d['wl'], d['psi'][:, 4]) for w in (250, 300, 400, 550, 800, 1000)))
    print('rms difference of (N, C, S) between the undoped sheets, x1000, 246-1000 nm:')
    for i, a in enumerate(UNDOPED):
        print('  %-8s' % a + ' '.join('%7.1f' % (1e3 * np.sqrt(np.mean([(D[a][k] - D[b][k])**2 for k in 'NCS']))) for b in UNDOPED))
