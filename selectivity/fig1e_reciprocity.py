"""Fig. 1(e), new version: the light returned on the first pass compared with g(1 - B_T).
For uniform-radiance input (distribution g), the ray-traced returned distribution sum_i g_i B_R(i, r) of three traced
structures (hemispherical MLA, random MLA, wavy surface) is compared with the reciprocity prediction g_r [1 - B_T(r)].
The traced matrices are used as traced (not symmetrized).  Dashed: the same quantity for the light actually launched
by the Al device at 550 nm (hemispherical MLA), which is not uniform radiance.
Run from selectivity/:  python3 fig1e_reciprocity.py"""
import numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, '..'); import figstyle as FS
FS.apply()
th = np.arange(90) + 0.5; g = np.cos(np.radians(th)) * np.sin(np.radians(th)); g /= g.sum()
MB = np.load('../multipass_reset/bsdfs.npz')
def load(nm):
    if nm == 'hemi': return MB['hemi_total_BT'].sum(1), MB['hemi_total_BR'], MB['hemi_total_lost']
    z = np.load('../multipass_reset/random_sweep/%s.npz' % nm); return z['BT'].sum(1), z['BR'], z['lost']
S = [('hemi', 'Hemisph. MLA', '#ff0000', 'o'), ('A_shape1.0', 'Random MLA', '#0000ff', '^'), ('W_slope1.0', 'Wavy surface', '#c000c0', 'v')]
ws = openpyxl.load_workbook('../figures_oe/fig1_mixing_concept.xlsx', data_only=True)['e_pass_resolved']
P0 = np.array(list(ws.iter_rows(values_only=True))[1][2:92], float) / 100.0          # Al device, 550 nm, first pass
fig, ax = plt.subplots(figsize=(3.15, 2.35)); rows = []
ax.plot(th, g * 100, ':', color='#808080', lw=1.0)
ax.text(33, 1.70, 'Incident, $g(\\theta)$', color='#606060', fontsize=7, ha='right')
for nm, lab, col, mk in S:
    BT, BR, lost = load(nm)
    traced = g @ BR                               # returned distribution, ray traced:  sum_i g_i B_R(i, r)
    pred = g * BR.sum(1)                          # reciprocity:  g_r sum_i B_R(r, i) = g_r [1 - B_T(r)]
    p = g @ BT; sig2 = g @ (BT - p) ** 2; pmix_f = p - sig2 / (1 - p); pmix_t = (traced @ BT) / traced.sum()
    dev = np.abs(traced - pred).max() / pred.max()
    print('%-13s p %.4f  p_mix formula %.4f  traced 2nd pass %.4f | max |traced-pred|/max %.3f | energy defect (lost) %.4f, max|1-BT-sumBR| %.4f' % (lab, p, pmix_f, pmix_t, dev, g @ lost, np.abs(1 - BT - BR.sum(1)).max()))
    ax.plot(th, g * (1 - BT) * 100, '-', color=col, lw=1.3)
    ax.plot(th[1::3], traced[1::3] * 100, mk, color=col, ms=3.4, mfc='white', mew=0.9, ls='none')
    rows.append((lab, BT, traced, pred, p, pmix_f, pmix_t))
BT, BR, _ = load('hemi'); dev_ret = P0 @ BR; ax.plot(th, dev_ret * 100, '--', color='#ff0000', lw=1.0)
q = g * (1 - BT); print('hemi MLA: 2nd-pass escape, uniform radiance %.4f (%.3f p); Al device 550 nm %.4f (%.3f p)' % ((q @ BT) / q.sum(), (q @ BT) / q.sum() / (g @ BT), (dev_ret @ BT) / dev_ret.sum(), (dev_ret @ BT) / dev_ret.sum() / (g @ BT)))
ax.set_xlim(0, 90); ax.set_ylim(0, 2.6); ax.set_xticks(range(0, 91, 15)); ax.set_xlabel(r'Angle in the substrate, $\theta$ (°)'); ax.set_ylabel('Power per degree (%)')
from matplotlib.lines import Line2D
h1 = [Line2D([], [], color=c, lw=1.3, marker=m, mfc='white', mew=0.9, ms=3.4, label=l) for _, l, c, m in S]
leg1 = ax.legend(handles=h1, loc='upper left', fontsize=6.6, handlelength=1.9, borderaxespad=0.5, labelspacing=0.3)
ax.add_artist(leg1)
h2 = [Line2D([], [], color='k', lw=1.3, label=r'$g(1-B_{\mathrm{T}})$'), Line2D([], [], color='k', ls='none', marker='o', mfc='white', mew=0.9, ms=3.4, label='Returned light (ray traced)'),
      Line2D([], [], color='#ff0000', ls='--', lw=1.0, label='Al device (hemisph. MLA)')]
ax.legend(handles=h2, loc='upper right', fontsize=6.3, handlelength=1.7, borderaxespad=0.5, labelspacing=0.3)
fig.tight_layout(pad=0.4); fig.savefig('../figures_oe/fig1e_reciprocity.png', dpi=600); fig.savefig('../figures_oe/fig1e_reciprocity.pdf')
wb = openpyxl.Workbook(); w = wb.active; w.title = 'Fig1e'
w.append(['Power per degree as a fraction of the incident power (uniform radiance g unless noted). traced = sum_i g_i B_R(i, r); prediction = g_r [1 - B_T(r)]'])
w.append(['theta_deg', 'g'] + [x for lab, *_ in rows for x in (lab + ' B_T', lab + ' returned (traced)', lab + ' g(1-B_T)')] + ['P_sub Al device 550 nm (first pass)', 'Hemisph. MLA returned, Al device'])
for i in range(90): w.append([float(th[i]), float(g[i])] + [float(v[i]) for _, BT_, tr, pr, *_ in rows for v in (BT_, tr, pr)] + [float(P0[i]), float(dev_ret[i])])
w2 = wb.create_sheet('second_pass'); w2.append(['structure', 'p', 'p_mix = p - sigma_p^2/(1-p)', 'second-pass escape from traced B_R'])
for lab, _, _, _, p, a, b in rows: w2.append([lab, float(p), float(a), float(b)])
wb.save('../figures_oe/fig1e_reciprocity.xlsx')
