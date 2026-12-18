"""Trial for Fig. 2(b), 2(c): structures of one series are joined in the order of their parameter and shaded from light to dark,
so that the reader sees which parameter moves a point. Only one-parameter series and the full-azimuth MLAs are kept.
Data: figures_oe/fig2c_gain_drivers.xlsx. Run from selectivity/:  python3 fig2bc_series_trial.py"""
import numpy as np, openpyxl, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.colors as mc
import sys; sys.path.insert(0, '..'); import figstyle as FS
FS.apply()
R = {r[0]: r for r in list(openpyxl.load_workbook('../figures_oe/fig2c_gain_drivers.xlsx').active.iter_rows(values_only=True))[1:]}
S = [('Wavy surface, rms slope', '#c000c0', 'v', ['W_slope0.2', 'W_slope0.4', 'W_slope0.7', 'W_slope1.0', 'W_slope1.5'], ['0.2', '', '', '', '1.5']),
     ('Random MLA, shape randomness', '#0000ff', '^', ['A_shape0.0', 'A_shape0.1', 'A_shape0.2', 'A_shape0.4', 'A_shape0.7', 'A_shape1.0'], ['0', '', '', '', '', '1']),
     (r'HG layer ($g_{\mathrm{HG}}$ = 0.8), $\tau^*$', '#808000', 'D', ['scatter g0.8_t0.25', 'scatter g0.8_t1.0', 'scatter g0.8_t4.0'], ['', '', ''])]
P = [('Hemisph. MLA', '#ff0000', 'o', 'MLA hemi_total'), ('Freeform MLA', '#00007f', 'p', 'MLA free_total')]
def shade(c, t): return tuple(np.array(mc.to_rgb(c)) * (0.45 + 0.55 * t) + (1 - (0.45 + 0.55 * t)) * np.ones(3)) if t < 1 else c
fig, ax = plt.subplots(1, 2, figsize=(5.0, 2.5))
for j, (xi, yi) in enumerate([(2, 4), (3, 5)]):
    a = ax[j]
    for lab, col, mk, names, ends in S:
        x = [R[n][xi] for n in names]; y = [R[n][yi] for n in names]
        a.plot(x, y, '-', color=col, lw=0.7, alpha=0.6, zorder=2)
        for k, n in enumerate(names):
            a.plot(x[k], y[k], mk, color=shade(col, k / (len(names) - 1)), ms=4.8, mec=col, mew=0.5, zorder=3, label=lab if k == len(names) - 1 else None)
            if ends[k] and (j == 0 or n == 'W_slope0.2'): a.annotate(ends[k], (x[k], y[k]), xytext=(-16, -3) if (j == 1) else ((5, -11) if n == 'W_slope1.5' else (5, 3)), textcoords='offset points', fontsize=6.3, color=col)
    for lab, col, mk, n in P: a.plot(R[n][xi], R[n][yi], mk, color=col, ms=5, zorder=4, label=lab)
a, b = ax
a.axhline(0, color='k', lw=0.5, ls=':'); a.set_xscale('log'); a.set_xlim(0.9, 10); a.set_xticks([1, 2, 5, 10]); a.set_xticklabels(['1', '2', '5', '10']); a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_ylim(-0.7, 2.6); a.set_xlabel(r'Mixing number, $N_{\mathrm{mix}}$'); a.set_ylabel('Gain, complete mixing (pp)')
b.set_xlim(0, 0.27); b.set_ylim(0, 21); b.set_yticks([0, 5, 10, 15, 20]); b.set_xlabel(r'$p-p_{\mathrm{mix}}$'); b.set_ylabel('Gain, fully randomized model (pp)')
b.legend(loc='upper left', fontsize=6.3, labelspacing=0.3, handletextpad=0.3)
FS.label(a, 'b', x=-0.23, y=1.02); FS.label(b, 'c', x=-0.23, y=1.02)
fig.tight_layout(pad=0.5, w_pad=1.2); fig.savefig('../figures_oe/fig2bc_series_trial.png', dpi=400)
