"""Fig. 2(c), new version: what the gain depends on.
Top: gain in eta_sta for complete mixing at the escape interface against the angular mixing number N_mix.
Bottom: gain predicted by the fully randomized model against p - p_mix = sigma_p^2/(1 - p).
Al device, 550 nm; 37 non-planar library structures (the planar interface is off scale and given as text).
Data: figures_oe/fig2_complete_mixing.xlsx (c_gain, a_p_mix) and fig4_structure_map.xlsx (N_mix).
Run from selectivity/:  python3 fig2c_gain_drivers.py"""
import numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import sys; sys.path.insert(0, '..'); import figstyle as FS
FS.apply()
def rows(f, s): return list(openpyxl.load_workbook('../figures_oe/%s.xlsx' % f, data_only=True)[s].iter_rows(values_only=True))[1:]
A = {r[0]: r for r in rows('fig2_complete_mixing', 'a_p_mix')}; C = rows('fig2_complete_mixing', 'c_gain'); F = {r[0]: r for r in rows('fig4_structure_map', 'structures')}
ST = {'scatter': ('#808000', 'D', 'HG layer'), 'MLA hemi': ('#ff0000', 'o', 'Hemisph. MLA'), 'MLA free': ('#00007f', 'p', 'Freeform MLA'), 'random lens': ('#0000ff', '^', 'Random MLA'), 'wavy': ('#c000c0', 'v', 'Wavy surface')}
D = [(r[0], r[1], F[r[0]][4], A[r[0]][2] - A[r[0]][4], r[6], r[7]) for r in C]          # name, class, N_mix, p - p_mix, gain complete mixing, gain FR
pl = [d for d in D if d[1] == 'planar'][0]; D = [d for d in D if d[1] != 'planar']
fig, (a, b) = plt.subplots(2, 1, figsize=(2.25, 4.45))
for nm, cl, nmix, dp, gm, gf in D:
    col, mk, _ = ST[cl]
    a.plot(nmix, gm, mk, color=col, ms=4.3, mec='white', mew=0.3, zorder=3)
    b.plot(dp, gf, mk, color=col, ms=4.3, mfc='white', mew=0.9, zorder=3)
a.axhline(0, color='k', lw=0.5, ls=':'); a.set_xscale('log'); a.set_xlim(0.9, 10); a.set_xticks([1, 2, 5, 10]); a.set_xticklabels(['1', '2', '5', '10']); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_ylim(-0.7, 2.6); a.set_xlabel(r'Mixing number, $N_{\mathrm{mix}}$'); a.set_ylabel(r'Gain, complete mixing (pp)')
a.text(0.04, 0.96, 'Al, 550 nm', transform=a.transAxes, fontsize=7, va='top')
a.text(0.97, 0.05, 'Planar ($N_{\\mathrm{mix}}$ = ∞): %.1f pp' % pl[4], transform=a.transAxes, fontsize=6.3, ha='right', color='k')
x = np.array([d[3] for d in D]); y = np.array([d[5] for d in D]); k = float((x @ y) / (x @ x)); xx = np.linspace(0, 0.27, 10)
b.plot(xx, k * xx, '-', color='#909090', lw=0.8, zorder=1)
b.set_xlim(0, 0.27); b.set_ylim(0, 21); b.set_xlabel(r'$p-p_{\mathrm{mix}}$'); b.set_ylabel('Gain, fully randomized model (pp)')
b.text(0.97, 0.05, 'Planar: %.1f pp at %.2f' % (pl[5], pl[3]), transform=b.transAxes, fontsize=6.3, ha='right')
b.legend(handles=[Line2D([], [], ls='none', marker=m, color=c, ms=4.3, label=l) for c, m, l in ST.values()], loc='upper left', fontsize=6.3, labelspacing=0.25, handletextpad=0.2, borderaxespad=0.4)
fig.tight_layout(pad=0.4, h_pad=1.0); fig.savefig('../figures_oe/fig2c_gain_drivers.png', dpi=600); fig.savefig('../figures_oe/fig2c_gain_drivers.pdf')
wb = openpyxl.Workbook(); w = wb.active; w.title = 'Fig2c'
w.append(['structure', 'class', 'N_mix', 'p - p_mix', 'gain complete mixing at the escape interface (pp)', 'gain fully randomized model (pp)'])
for d in [pl] + D: w.append([d[0], d[1], float(min(d[2], 1e9)), float(d[3]), float(d[4]), float(d[5])])
wb.save('../figures_oe/fig2c_gain_drivers.xlsx')
g = np.array([d[4] for d in D]); n = np.array([d[2] for d in D])
print('complete-mixing gain: %.2f..%.2f pp; corr with log N_mix %.2f | FR gain: %.2f..%.2f pp; corr with p-p_mix %.3f; slope %.1f pp per unit' % (g.min(), g.max(), np.corrcoef(np.log(n), g)[0, 1], y.min(), y.max(), np.corrcoef(x, y)[0, 1], k))

# Fig. 2 without the former panel (b): the two panels above become (b) and (c) of the top row; (d), (e) are centred below.
# Panels (a), (d), (e) are taken unchanged from figures_oe/fig2_new_c.png (the image of the earlier layout).
from PIL import Image
src = Image.open('../figures_oe/fig2_new_c.png').convert('RGB'); Wp, Hp = src.size; dpi = Wp / FS.W / 1.375   # the lettering of the earlier layout corresponds to a 7.2 in wide drawing
f2 = plt.figure(figsize=(Wp / dpi, Hp / dpi)); box = lambda x0: [x0 / Wp, 1 - 1489 / Hp, 1017 / Wp, 1279 / Hp]
a = f2.add_axes(box(1593)); b = f2.add_axes(box(2891))
for nm, cl, nmix, dp, gm, gf in D:
    col, mk, _ = ST[cl]
    a.plot(nmix, gm, mk, color=col, ms=4.5, mec='white', mew=0.3, zorder=3)
    b.plot(dp, gf, mk, color=col, ms=4.5, mfc='white', mew=0.9, zorder=3)
a.axhline(0, color='k', lw=0.5, ls=':'); a.set_xscale('log'); a.set_xlim(0.9, 10); a.set_xticks([1, 2, 5, 10]); a.set_xticklabels(['1', '2', '5', '10']); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_ylim(-0.7, 2.6); a.set_xlabel(r'Mixing number, $N_{\mathrm{mix}}$'); a.set_ylabel('Gain, complete mixing (pp)')
a.text(0.04, 0.96, 'Al, 550 nm', transform=a.transAxes, fontsize=7.5, va='top')
a.text(0.97, 0.04, 'Planar ($N_{\\mathrm{mix}}$ = ∞): %.1f pp' % pl[4], transform=a.transAxes, fontsize=6.8, ha='right')
b.plot(xx, k * xx, '-', color='#909090', lw=0.8, zorder=1); b.set_xlim(0, 0.27); b.set_ylim(0, 21)
b.set_xlabel(r'$p-p_{\mathrm{mix}}$'); b.set_ylabel('Gain, fully randomized model (pp)')
b.text(0.04, 0.96, 'Al, 550 nm', transform=b.transAxes, fontsize=7.5, va='top')
b.text(0.97, 0.04, 'Planar: %.1f pp at %.2f' % (pl[5], pl[3]), transform=b.transAxes, fontsize=6.8, ha='right')
b.set_yticks([0, 5, 10, 15, 20]); FS.label(a, 'b', x=-0.23, y=1.02); FS.label(b, 'c', x=-0.23, y=1.02)
f2.savefig('../figures_oe/_tmp_bc.png', dpi=dpi); new = Image.open('../figures_oe/_tmp_bc.png').convert('RGB').resize((Wp, Hp))
xc, yr = 1335, 1800; out = Image.new('RGB', (Wp, Hp), 'white')
out.paste(src.crop((0, 0, xc, yr)), (0, 0)); out.paste(new.crop((xc, 0, Wp, yr)), (xc, 0))
xe = 2640; out.paste(src.crop((0, yr, xe, Hp)), ((Wp - xe) // 2, yr))
out.save('../figures_oe/fig2_v2.png', dpi=(Wp / FS.W, Wp / FS.W)); import os; os.remove('../figures_oe/_tmp_bc.png')
