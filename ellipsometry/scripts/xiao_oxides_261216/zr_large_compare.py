"""The fifteen ZrO2 films on large pieces (Xiao_largeZrO2_<process>_<position>): process against chamber position.
Two-way analysis of variance without replication on the values that are in the .mod files (mod_xiao/mod_check.json).
-> zro2_large_compare.csv / .png"""
import os as _os, json, numpy as np
from scipy import stats
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.'); W = _os.path.join(ELLIPS_OUT, '')


def main():
    C = {c['name']: c for c in json.load(open(W + 'mod_xiao/mod_check.json'))}; g = lambda a, b: C['largeZrO2_%d_%d' % (a, b)]
    Q = dict(d=lambda c: c['d_nm'], roughness=lambda c: c['roughness_nm'], total=lambda c: c['d_nm'] + 0.5 * c['roughness_nm'], n550=lambda c: c['nk']['550'][0], mse=lambda c: c['mse_file']); T = {}
    for q, f in Q.items():
        A = np.array([[f(g(a, b)) for b in range(1, 6)] for a in (1, 2, 3)]); T[q] = A; m = A.mean(); ra, cb = A.mean(1), A.mean(0)
        ssa = 5 * ((ra - m)**2).sum(); ssb = 3 * ((cb - m)**2).sum(); sse = ((A - ra[:, None] - cb[None, :] + m)**2).sum(); Fa = (ssa / 2) / (sse / 8); Fb = (ssb / 4) / (sse / 8)
        print('%-9s process means %s F %.1f p %.4f | position means %s F %.1f p %.5f | residual sd %.3g | variance: process %.0f %%, position %.0f %%, rest %.0f %%' % (q, np.round(ra, 3), Fa, stats.f.sf(Fa, 2, 8), np.round(cb, 3), Fb, stats.f.sf(Fb, 4, 8), np.sqrt(sse / 8), *(100 * np.array([ssa, ssb, sse]) / (ssa + ssb + sse))))
    for q in ('d', 'roughness', 'total', 'n550'): print(q); print(np.round(T[q], 3))
    rel = T['total'] / T['total'].mean(1, keepdims=True); print('total thickness relative to its process mean'); print(np.round(rel, 3)); print('correlation roughness - thickness: %.2f' % np.corrcoef(T['d'].ravel(), T['roughness'].ravel())[0, 1], '| n550 - thickness: %.2f' % np.corrcoef(T['d'].ravel(), T['n550'].ravel())[0, 1])
    np.savetxt(W + 'zro2_large_compare.csv', np.c_[np.repeat([1, 2, 3], 5), np.tile(range(1, 6), 3), T['d'].ravel(), T['roughness'].ravel(), T['total'].ravel(), T['n550'].ravel(), T['mse'].ravel()], delimiter=',', fmt=['%d', '%d', '%.2f', '%.2f', '%.2f', '%.4f', '%.2f'], header='process,position,d_nm,roughness_nm,d_plus_half_roughness_nm,n550,MSE', comments='')
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6)); x = np.arange(1, 6)
    for a, c in zip(range(3), ('C0', 'C1', 'C2')):
        ax[0].plot(x, T['total'][a], 'o-', color=c, label='process %d' % (a + 1)); ax[1].plot(x, T['roughness'][a], 'o-', color=c); ax[2].plot(x, T['n550'][a], 'o-', color=c); ax[3].plot(T['d'][a], T['roughness'][a], 'o', color=c)
    for a, t in zip(ax[:3], ('ZrO2 + half the roughness layer (nm)', 'roughness layer (nm)', 'n(550 nm)')): a.set_title(t); a.set_xlabel('position in the chamber'); a.set_xticks(x); a.grid(alpha=0.3)
    ax[3].set_title('roughness layer against ZrO2 thickness'); ax[3].set_xlabel('ZrO2 (nm)'); ax[3].set_ylabel('roughness layer (nm)'); ax[3].grid(alpha=0.3); ax[0].legend()
    fig.tight_layout(); fig.savefig(W + 'zro2_large_compare.png', dpi=130)


if __name__ == '__main__':
    main()
