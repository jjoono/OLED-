"""One worksheet with thickness and n,k of every film of the 261203 set (from sj_fits.json) -> sj_nk_summary.xlsx
Rows 1-8: per-film summary above its columns; from row 10: wavelength, then n_o, k_o, n_e, k_e, n_iso, k_iso per film
(isotropic equivalent: eps_iso = (2 eps_o + eps_e) / 3; equal to n_o, k_o for an isotropic film)."""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sj_load as L, sj_fit as F
from sj_report import PICK
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

W = _os.path.join(ELLIPS_OUT, '')
LABEL = {'Zn 2': 'ZnS 2 (file "Zn 2")', 'CS2CO3': 'Cs2CO3'}


def main():
    J = json.load(open(W + 'sj_fits.json')); R = {(r['name'], r['variant']): r for r in J['fits']}
    wl = np.arange(210.0, 1000.1, 2.0); wb = Workbook(); ws = wb.active; ws.title = 'n,k'
    rows = ['film', 'thickness (nm)', 'model', 'MSE', 's = out-of-plane/in-plane (eps-1)', 'roughness (nm)', 'grading g', 'n, k at 550 nm (in-plane)']
    bold = Font(bold=True); fill = PatternFill('solid', fgColor='DDEBF7')
    for i, t in enumerate(rows): c = ws.cell(i + 1, 1, t); c.font = bold
    ws.cell(10, 1, 'wavelength (nm)').font = bold
    for i, w in enumerate(wl): ws.cell(11 + i, 1, float(w))
    for j, name in enumerate(L.FILMS):
        r = R[(name, PICK[name])]; v = r['struct']; s = v.get('s', 1.0); N = F.nk_of(r, wl); Ne = np.sqrt(1 + s * (N**2 - 1) + 0j); Ni = np.sqrt((2 * N**2 + Ne**2) / 3); c0 = 2 + 6 * j
        model = {'free': 'isotropic', 'uniaxial': 'uniaxial', 'graded': 'graded + roughness (depth-mean n,k)'}[PICK[name]]
        vals = [LABEL.get(name, name), round(v['d'], 1), model, round(r['mse'], 2), round(s, 2), round(v.get('d_r', 0.0), 1), round(v.get('g', 0.0), 2), '%.3f, %.3f' % tuple(r['nk']['550'])]
        for i, val in enumerate(vals):
            ws.merge_cells(start_row=i + 1, start_column=c0, end_row=i + 1, end_column=c0 + 5); c = ws.cell(i + 1, c0, val); c.alignment = Alignment(horizontal='center')
            if i < 2: c.font = bold; c.fill = fill
        for q, h in enumerate(('n_o (in-plane)', 'k_o', 'n_e (out-of-plane)', 'k_e', 'n_iso', 'k_iso')): c = ws.cell(10, c0 + q, h); c.font = bold; c.alignment = Alignment(horizontal='center')
        for q, col in enumerate((N.real, N.imag, Ne.real, Ne.imag, Ni.real, Ni.imag)):
            for i, x in enumerate(col): ws.cell(11 + i, c0 + q, round(float(x), 5))
    ws.cell(9, 1, 'Si / native oxide %.2f nm / film; angle offset %+.2f deg from the bare Si applied; fitted 210-1000 nm' % (J['bare']['d_ox'], J['bare']['offset'])).font = Font(italic=True)
    ws.column_dimensions['A'].width = 34
    for c in range(2, 2 + 6 * len(L.FILMS)): ws.column_dimensions[get_column_letter(c)].width = 13
    ws.freeze_panes = 'B11'; wb.save(W + 'sj_nk_summary.xlsx'); print('written', W + 'sj_nk_summary.xlsx')


if __name__ == '__main__':
    main()
