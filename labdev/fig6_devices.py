"""Fig. 6 (fabricated devices) with one consistent set of devices in every panel.
The total EQE in (d), the angular profiles in (b), (c) and the angular factors in (e) are means over the same devices:
  orange (260328): bare 5, hemispherical 5, freeform 4 (S4D3 excluded);
  green  (251120): bare 2, hemispherical 1, freeform 3 (s5d3 excluded); profiles and angular factors as in fig_experiment.py.
Ray tracing: mean over the lattice orientation and the goniometer geometry (gonio_az.py).
Run from labdev/:  python3 fig6_devices.py"""
import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch, Patch
from matplotlib.lines import Line2D
from openpyxl import Workbook
import sys; sys.path.insert(0, '..')
import figstyle as FS
FS.apply()
C = {'bare': '#666666', 'hemisphere': '#ff0000', 'freeform': '#00007f'}
A10 = np.arange(0, 90, 10); NM = ('bare', 'hemisphere', 'freeform')
# measured, means over the devices listed above (normalized intensity at 0, 10, ... deg)
PROF = {'orange': {'bare': [1.0, 0.977, 0.945, 0.891, 0.777, 0.636, 0.503, 0.280, 0.138],
                   'hemisphere': [1.0, 0.959, 0.838, 0.668, 0.478, 0.341, 0.270, 0.190, 0.121],
                   'freeform': [1.0, 0.940, 0.808, 0.803, 0.806, 0.743, 0.513, 0.423, 0.238]},
        'green': {'bare': [1.0, 0.980, 0.931, 0.854, 0.768, 0.679, 0.554, 0.339, 0.162],
                  'hemisphere': [1.0, 0.958, 0.859, 0.768, 0.547, 0.450, 0.266],
                  'freeform': [1.0, 0.943, 0.844, 0.732, 0.609, 0.524, 0.463]}}
F_DEV = {'orange': {'bare': [1.01, 1.08, 0.95, 1.02, 0.97], 'hemisphere': [0.63, 0.69, 0.63, 0.71, 0.66], 'freeform': [1.13, 0.99, 1.11, 1.03]},
         'green': {'bare': [1.013, 1.019], 'hemisphere': [0.710], 'freeform': [0.824, 0.878, 0.894]}}
EQE_O = {'bare': [28.55, 26.30, 28.63, 28.76, 30.14], 'hemisphere': [21.40, 26.79, 22.22, 23.64, 23.90], 'freeform': [17.47, 25.19, 22.87, 27.80]}
FRONT_G = {'bare': [20.82, 20.54], 'hemisphere': [25.33], 'freeform': [19.21, 21.08, 21.49]}
EQE = {'orange': {k: float(np.mean(v)) for k, v in EQE_O.items()},
       'green': {k: float(np.mean([f * p for f, p in zip(FRONT_G[k], F_DEV['green'][k])])) for k in FRONT_G}}
F = {em: {k: float(np.mean(v)) for k, v in F_DEV[em].items()} for em in F_DEV}
GZ = {'orange': json.load(open('gonio_az_orange.json')), 'green': json.load(open('gonio_az_e65h80.json'))}


def sim(em, nm):
    S = [s for k in GZ[em] if k.startswith(nm + '|') for s in GZ[em][k]['scans'].values()]
    return np.mean([s['sym'] for s in S], 0), float(np.mean([s['PE'] for s in S]))


SIM = {em: {nm: sim(em, nm) for nm in NM} for em in GZ}
fig = plt.figure(figsize=(6.69, 4.57))
ax_a = fig.add_axes([0.04, 0.55, 0.25, 0.40])
ax_b = fig.add_axes([0.34, 0.53, 0.27, 0.40], projection='polar'); ax_c = fig.add_axes([0.665, 0.53, 0.27, 0.40], projection='polar')
ax_d = fig.add_axes([0.075, 0.09, 0.33, 0.35]); ax_e = fig.add_axes([0.49, 0.09, 0.49, 0.35])
# (a) layout
a = ax_a; a.set_aspect('equal'); a.set_xlim(-4, 31); a.set_ylim(-4.5, 32); a.axis('off')
a.add_patch(Rectangle((0, 12.7), 25.4, 12.7, color='#d9e6f2', lw=0)); a.add_patch(Rectangle((0, 0), 25.4, 25.4, fill=False, lw=0.9, ec='k'))
for xc in 25.4 - np.array([4.7, 8.6898, 12.6796, 16.6694, 20.6592]):
    a.add_patch(FancyBboxPatch((xc - 1.3919, 4.5618 - 1.3919), 2 * 1.3919, 9.9263 + 2 * 1.3919, boxstyle='round,pad=0,rounding_size=1.3919', fc='#c9c9c4', ec='#8a8a85', lw=0.4))
a.add_patch(Rectangle((1.7, 25.4 - 1.7497 - 4.57), 22.0, 4.57, fc='#c9c9c4', ec='#8a8a85', lw=0.4))
px, py = 12.7, 14.4882
a.add_patch(Rectangle((px - 1.5, py - 1.5), 3, 3, fill=False, ec='#1f5fd0', lw=1.2)); a.add_patch(Circle((px, py), 1.0, color='#f2a53a'))
kw = dict(fontsize=7, arrowprops=dict(arrowstyle='-', lw=0.5, shrinkA=1, shrinkB=0))
a.annotate('3 × 3 mm² MLA patch', (px + 1.5, py + 1.3), (31.0, 31.0), color='#1f5fd0', ha='right', va='center', **kw)
a.annotate('Pixel, $r$ = 1 mm', (px - 0.3, py + 0.6), (2.0, 27.6), ha='left', va='center', **kw)
a.text(-0.8, 21.0, 'ITO', fontsize=7, ha='right', va='center'); a.text(-0.8, 8.5, 'Al', fontsize=7, ha='right', va='center')
a.annotate('', (0, -1.6), (25.4, -1.6), arrowprops=dict(arrowstyle='<->', lw=0.6)); a.text(12.7, -2.3, '25.4 mm', fontsize=7, ha='center', va='top')
fig.text(0.03, 0.935, '(a)', fontsize=9)
# (b), (c) polar plots
rows = []
for axp, em, letter, title, x0 in ((ax_b, 'orange', 'b', 'Orange', 0.30), (ax_c, 'green', 'c', 'Green', 0.625)):
    axp.set_theta_zero_location('N'); axp.set_theta_direction(-1); axp.set_thetamin(0); axp.set_thetamax(90); axp.set_ylim(0, 1.05)
    axp.set_xticks(np.radians([0, 15, 30, 45, 60, 75, 90])); axp.set_yticks([0.5, 1.0]); axp.tick_params(labelsize=7, pad=1); axp.grid(lw=0.4, color='#d0d0d0')
    th = np.radians(np.linspace(0, 90, 91)); axp.plot(th, np.cos(th), ':', color='#808080', lw=0.8)
    for nm in NM:
        p, _ = SIM[em][nm]; axp.plot(np.radians(A10), p, '-', color=C[nm], lw=1.3)
        m = np.array(PROF[em][nm]); n = len(m)
        axp.plot(np.radians(A10[:n]), m, 'o' if em == 'orange' else '^', ms=4, color=C[nm], mfc=C[nm] if em == 'orange' else 'white', mew=0.9, ls='none', zorder=3, clip_on=False)
        rows += [[em, nm, 'ray tracing', *np.asarray(p).tolist()], [em, nm, 'measured mean', *m.tolist()]]
    axp.text(np.radians(69), 0.93, title, fontsize=8, ha='center'); axp.text(np.radians(98), 0.52, 'Normalized intensity', fontsize=7.5, ha='center', va='top')
    fig.text(x0, 0.935, f'({letter})', fontsize=9)
fig.text(0.99, 0.985, 'Lines: ray tracing\nSymbols: measured (mean)\nDotted: Lambertian', fontsize=7, ha='right', va='top', linespacing=1.25)
# (d) total EQE
d = ax_d; xs = {'orange': 0, 'green': 1}
for em in xs:
    for j, nm in enumerate(('hemisphere', 'freeform')):
        x = xs[em] + (j - 0.5) * 0.28; v = EQE[em][nm]
        d.bar(x, v, 0.27, fc=C[nm] if em == 'orange' else 'white', ec=C[nm], lw=1.0); d.text(x, v + 0.4, f'{v:.1f}', ha='center', va='bottom', fontsize=7)
d.set_xticks([0, 1]); d.set_xticklabels(['Orange', 'Green'], fontsize=8); d.set_xlim(-0.55, 1.55); d.set_ylim(0, 30); d.set_yticks([0, 10, 20, 30]); d.set_ylabel('Total EQE (%)')
d.tick_params(axis='x', which='both', top=False, length=0)
d.text(0.97, 0.95, '1000 cd m$^{-2}$', transform=d.transAxes, ha='right', va='top', fontsize=7)
d.legend(handles=[Patch(fc=C['hemisphere'], ec='none', label='Hemisph. MLA'), Patch(fc=C['freeform'], ec='none', label='Freeform MLA')], loc='upper right', bbox_to_anchor=(1.0, 0.89), fontsize=7, handlelength=1.0)
fig.text(0.015, 0.455, '(d)', fontsize=9)
# (e) angular factor
e = ax_e; rows_e = []
for i, nm in enumerate(NM):
    for em, dx in (('orange', -0.17), ('green', 0.17)):
        fs = SIM[em][nm][1]; e.plot([i + dx - 0.12, i + dx + 0.12], [fs, fs], color='k', lw=1.5, zorder=2)
        e.plot(i + dx, F[em][nm], 'o' if em == 'orange' else '^', ms=5.5, color=C[nm], mfc=C[nm] if em == 'orange' else 'white', mew=1.0, zorder=3)
        rows_e.append([em, nm, fs, F[em][nm], len(F_DEV[em][nm]), EQE[em][nm]])
e.axhline(1, color='k', lw=0.6, ls=':'); e.set_xticks(range(3)); e.set_xticklabels(['Bare', 'Hemisph. MLA', 'Freeform MLA'], fontsize=8); e.set_xlim(-0.5, 2.5); e.set_ylim(0.55, 1.25)
e.tick_params(axis='x', which='both', top=False, length=0); e.set_ylabel('Angular factor, $F$')
e.legend(handles=[Line2D([], [], color='k', lw=1.5, label='Ray tracing'), Line2D([], [], ls='none', marker='o', ms=5, color='#4d4d4d', label='Orange (measured)'),
                  Line2D([], [], ls='none', marker='^', ms=5, mfc='white', mew=1.0, color='#4d4d4d', label='Green (measured)')], loc='upper center', bbox_to_anchor=(0.5, 0.99), fontsize=7)
fig.text(0.435, 0.455, '(e)', fontsize=9)
fig.savefig('../figures_oe/fig6_devices.png', dpi=600); fig.savefig('../figures_oe/fig6_devices.pdf'); plt.close(fig)
wb = Workbook(); wb.remove(wb.active)
ws = wb.create_sheet('bc_profiles'); ws.append(['emitter', 'structure', 'series'] + [f'{x}deg' for x in A10])
for r in rows: ws.append([float(x) if isinstance(x, np.floating) else x for x in r])
ws = wb.create_sheet('de_EQE_angular_factor'); ws.append(['emitter', 'structure', 'F_ray_tracing', 'F_measured_mean', 'n_devices', 'total_EQE_1000cdm2_pct'])
for r in rows_e: ws.append(r)
wb.save('../figures_oe/fig6_devices.xlsx')
for r in rows_e: print(r[0], r[1], 'F sim %.3f meas %.3f (n=%d) EQE %.2f' % tuple(r[2:]))
