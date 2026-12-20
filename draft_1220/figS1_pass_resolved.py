"""Fig. S1 of the Supplement: angular distribution of the light incident on the hemispherical MLA at pass k
(Al device, 550 nm). This is the former Fig. 1(e) of the main text. Data: sheet Fig1e of ../Figure_source_data_v2.xlsx
(Python results, to be replaced by the author's recalculation). Run from draft_1220/:  python3 figS1_pass_resolved.py"""
import numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, '..'); import figstyle as FS
FS.apply()
rs = list(openpyxl.load_workbook('../Figure_source_data_v2.xlsx', data_only=True)['Fig1e'].iter_rows(values_only=True))
th = np.arange(90) + 0.5; D = {int(r[0]): (float(r[1]), np.array(r[2:92], float)) for r in rs[2:] if r[0] is not None}
fig, ax = plt.subplots(figsize=(3.2, 2.5)); cols = ['#1a1a1a', '#1f5fd0', '#1baf7a', '#e08a1e', '#d42020']
for c, k in zip(cols, (0, 1, 2, 4, 10)):
    ax.plot(th, D[k][1], color=c, lw=1.2, label='%d' % k)
ax.set_xlim(0, 90); ax.set_ylim(0, None); ax.set_xticks([0, 30, 60, 90]); ax.set_xlabel(r'Angle in the substrate, $\theta$ (°)'); ax.set_ylabel('Share of the incident light (%/°)')
ax.legend(title=r'Pass $k$', loc='upper left', fontsize=7, title_fontsize=7, labelspacing=0.25)
fig.tight_layout(pad=0.4); fig.savefig('FigS1_pass_resolved.png', dpi=600)
wb = openpyxl.Workbook(); w = wb.active; w.title = 'FigS1'
w.append(['Angular distribution of the light incident on the hemispherical MLA at pass k (Al device, 550 nm): share of the light incident on that pass per degree (%/deg). Python results.'])
w.append(['theta (deg)'] + ['k = %d' % k for k in sorted(D)])
for i in range(90): w.append([float(th[i])] + [float(D[k][1][i]) for k in sorted(D)])
w.append([]); w.append(['share at theta > 60 deg (%)'] + [float(D[k][1][60:].sum()) for k in sorted(D)])
w.append(['total incident power (first pass = 1)'] + [D[k][0] for k in sorted(D)])
wb.save('FigS1_pass_resolved.xlsx')
print('share above 60 deg: k=0 %.1f%%, k=10 %.1f%%; sums %.2f %.2f' % (D[0][1][60:].sum(), D[10][1][60:].sum(), D[0][1].sum(), D[10][1].sum()))
