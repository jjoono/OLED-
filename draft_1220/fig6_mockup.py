"""Mock-up of the revised Fig. 6: panels (a), (b), (d) redrawn with the ray tracing that contains the auxiliary Al
reflector (orange: nominal stack; green: B3PyMPM 60 nm, EML 30.4 nm, TAPC 105 nm); panel (c) is cut from the figure in the manuscript.
Lines in (a), (b) are splines through the simulated 10-degree points. Data: ../figures_oe/fig6_devices_aux_reflector.xlsx
(Python, approximate reflector model). Run from draft_1220/:  python3 fig6_mockup.py"""
import zipfile, io, numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from PIL import Image
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'], 'font.size': 9, 'mathtext.fontset': 'custom', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.rm': 'Liberation Sans'})
wb = openpyxl.load_workbook('../figures_oe/fig6_devices_aux_reflector.xlsx'); P = {}; F = {}
for r in list(wb['profiles'].iter_rows(values_only=True))[2:]: P[(r[0], r[1], r[2])] = [v for v in r[3:12] if v is not None]
for r in list(wb['angular_factor'].iter_rows(values_only=True))[1:]: F[(r[0], r[1], r[2])] = r[3]
SIM = {'orange': 'with reflector (nominal stack)', 'green': 'with reflector (B3PyMPM 60 / EML 30.4 / TAPC 105)'}; OLD = {'orange': 'no reflector (nominal stack)', 'green': 'no reflector (B3PyMPM 65 / TAPC 80, earlier fit)'}
C = {'bare': '#4d4d4d', 'hemisphere': '#e8413c', 'freeform': '#1f6fd6'}; NM = ('bare', 'hemisphere', 'freeform')
src = Image.open(io.BytesIO(zipfile.ZipFile('Manuscript_v4_endnote_fmt3.docx').read('word/media/image6.tiff'))).convert('RGBA')
bg = Image.new('RGBA', src.size, 'white'); bg.alpha_composite(src); src = bg.convert('RGB'); W, H = src.size; dpi = 220
fig = plt.figure(figsize=(W / dpi, H / dpi))
tt = np.linspace(0, 90, 181)
for em, x0, lab, ttl in (('orange', 0.158, 'a', 'Orange OLED'), ('green', 0.556, 'b', 'Green OLED')):
    ax = fig.add_axes([x0, 0.560, 0.239, 0.321], projection='polar'); ax.set_theta_zero_location('N'); ax.set_theta_direction(-1); ax.set_thetalim(0, np.pi / 2); ax.set_rlim(0, 1.1)
    ax.set_thetagrids(range(0, 91, 10), fontsize=7.5); ax.set_rgrids([0.2, 0.4, 0.6, 0.8, 1.0], fontsize=7.5, angle=0); ax.grid(lw=0.3, color='#999999'); ax.tick_params(pad=1)
    ax.plot(np.radians(tt), np.cos(np.radians(tt)), '--', color='#109010', lw=1.2, zorder=2)
    for nm in NM:
        s = P[(em, nm, SIM[em])]; cs = CubicSpline(np.r_[np.arange(0, 81, 10), 90], np.r_[s, 0.0])
        ax.plot(np.radians(tt), np.clip(cs(tt), 0, None), '-', color=C[nm], lw=1.4, zorder=3)
        m = P[(em, nm, 'measured mean')]; ax.plot(np.radians(np.arange(len(m)) * 10), m, 'o', mfc='white', mec=C[nm], mew=1.1, ms=4.5, zorder=4, clip_on=False)
    fig.text(x0 + 0.12, 0.535, ttl, ha='center', va='top', fontsize=10.5); fig.text(x0 - 0.075, 0.72, 'Normalized EL intensity', rotation=90, va='center', fontsize=9.5)
    fig.text(x0 - 0.135, 0.975, lab, fontsize=15, fontweight='bold', va='top')
la = fig.add_axes([0.70, 0.835, 0.29, 0.14]); la.axis('off'); la.set_xlim(0, 1); la.set_ylim(0, 4.6)
la.text(0.62, 4.2, 'Sim.', ha='center', fontsize=8.5); la.text(0.86, 4.2, 'Exp.', ha='center', fontsize=8.5)
for k, (nm, lb) in enumerate((('bare', 'Bare'), ('hemisphere', 'Hemisph. MLA'), ('freeform', 'Freeform MLA'))):
    y = 3.2 - k; la.text(0.48, y, lb, ha='right', va='center', fontsize=8.5); la.plot([0.53, 0.71], [y, y], '-', color=C[nm], lw=1.4); la.plot(0.86, y, 'o', mfc='white', mec=C[nm], mew=1.1, ms=4.5)
la.text(0.48, 0.2, 'Lambertian', ha='right', va='center', fontsize=8.5); la.plot([0.77, 0.95], [0.2, 0.2], '--', color='#109010', lw=1.2)
d = fig.add_axes([0.564, 0.098, 0.330, 0.362]); xs = {'bare': 0, 'hemisphere': 1, 'freeform': 2}
for nm in NM:
    for em, dx, mk in (('orange', -0.25, 'o'), ('green', 0.25, '^')):
        x = xs[nm] + dx; col = {'bare': 'k', 'hemisphere': '#c00000', 'freeform': '#2a4fd6'}[nm]
        d.plot([x - 0.17, x + 0.17], [F[(em, nm, SIM[em])]] * 2, '-', color=col, lw=1.3)
        d.plot([x - 0.17, x + 0.17], [F[(em, nm, OLD[em])]] * 2, ':', color='#9a9a9a', lw=1.0)
        d.plot(x, F[(em, nm, 'measured mean')], mk, mfc='none', mec=col, mew=1.2, ms=6)
d.set_xlim(-0.6, 2.6); d.set_ylim(0, 1.25); d.set_xticks([0, 1, 2]); d.set_xticklabels(['Bare', 'Hemisph.', 'Freeform']); d.set_ylabel(r'Angular factor, $F$'); d.tick_params(direction='in', labelsize=8.5)
from matplotlib.lines import Line2D
d.legend(handles=[Line2D([], [], color='k', lw=1.3, label='Ray tracing with the auxiliary reflector'), Line2D([], [], color='#9a9a9a', lw=1.0, ls=':', label='Earlier ray tracing (not for the final figure)'),
                  Line2D([], [], ls='none', marker='o', mfc='none', mec='k', label='Orange (measured)'), Line2D([], [], ls='none', marker='^', mfc='none', mec='k', label='Green (measured)')], loc='lower right', fontsize=7, frameon=False)
fig.text(0.49, 0.50, 'd', fontsize=15, fontweight='bold', va='top')
fig.savefig('_m.png', dpi=dpi); out = Image.open('_m.png').convert('RGB').resize((W, H))
box = (0, int(0.495 * H), int(0.475 * W), H); out.paste(src.crop(box), box[:2]); out.save('Fig6_mockup_aux_reflector.png', dpi=(dpi, dpi))
import os; os.remove('_m.png')
