"""Fig. 1(c), temporary alternative: normalized reflection part M(theta_i, theta_r) of the wavy surface (rms slope 1.0)
in place of the hemispherical MLA. Traced matrix: multipass_reset/random_sweep/W_slope1.0.npz (Python ray tracing).
Same construction and colour scale as Fig. 1(b)-(d). Run from selectivity/:  python3 fig1c_wavy.py"""
import numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, '..'); import figstyle as FS
FS.apply(); NM = 'W_slope1.0'
z = np.load('../multipass_reset/random_sweep/%s.npz' % NM); BR = z['BR']; BT = z['BT'].sum(1)      # BR[i, r]
M = (BR / BR.sum(1, keepdims=True)).T                                                              # M[r, i], columns sum to 1
th = np.arange(90) + 0.5; g = np.cos(np.radians(th)) * np.sin(np.radians(th)); g /= g.sum()
p = g @ BT; pmix = p - (g @ (BT - p) ** 2) / (1 - p); print('p %.4f  p_mix %.4f  lost max %.1e' % (p, pmix, z['lost'].max()))
fig, ax = plt.subplots(figsize=(2.0, 2.0))
im = ax.imshow(np.log10(np.maximum(M, 1e-3)), origin='lower', extent=[0, 90, 0, 90], cmap='Blues', vmin=-3, vmax=0, aspect='equal')
ax.set_xticks([0, 30, 60, 90]); ax.set_yticks([0, 30, 60, 90]); ax.set_xlabel(r'$\theta_i$ (°)'); ax.set_ylabel(r'Returned angle $\theta_r$ (°)')
ax.set_title('Wavy surface', fontsize=7.5, pad=3); fig.tight_layout(pad=0.4); fig.savefig('../figures_oe/fig1c_wavy.png', dpi=600)
wb = openpyxl.Workbook(); w = wb.active; w.title = 'Fig1c_wavy'
w.append(['Normalized reflection part M(theta_i, theta_r) of the wavy surface (rms slope 1.0). Rows: reflected angle theta_r (deg), columns: incident angle theta_i (deg), 1-deg bins (bin centers). Python ray tracing, temporary data.'])
w.append(['theta_r \\ theta_i (deg)'] + [float(t) for t in th])
for r in range(90): w.append([float(th[r])] + [float(v) for v in M[r]])
s = wb.create_sheet('B_T'); s.append(['theta_i (deg)', 'B_T', '1 - B_T (total reflected fraction)'])
for i in range(90): s.append([float(th[i]), float(BT[i]), float(1 - BT[i])])
x = wb.create_sheet('XYZ'); x.append(['theta_i (deg)', 'theta_r (deg)', 'M', 'log10(max(M, 1e-3))'])
for r in range(90):
    for i in range(90): x.append([float(th[i]), float(th[r]), float(M[r, i]), float(np.log10(max(M[r, i], 1e-3)))])
wb.save('../figures_oe/fig1c_wavy.xlsx')
