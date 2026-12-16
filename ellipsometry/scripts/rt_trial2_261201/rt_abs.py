"""R / T spectra of the encapsulated Cs2CO3-doped films ("trial2", 320-880 nm, 1 nm, %): absorptance A = 100 - T - R.

File names: <what>-<s|p>pol-<R|T>[-tN][-temp].csv
  glass             bare glass substrate
  encap             encapsulation glass alone         (encap-reverse: turned over)
  glass-encap       glass + encap glass bonded with the adhesive
  glass-encap ... temp   glass + encap glass pressed together without adhesive
  B3-Cs2CO3[-2], Bphen-Cs2CO3[-2]   the samples (film between glass and encap)
tN = repeat N of the same measurement.

For every (what, polarization): A = 100 - <T> - <R>, with <T>, <R> the mean over the repeats and the spread of the
repeats kept as the uncertainty.  For the samples also A' = A - A(glass-encap, bonded, same polarization):
what the film adds to the loss of the empty package.   -> rt_abs.csv, rt_abs.json, rt_abs.png"""
import os as _os, sys, re, glob, json, csv
import numpy as np
IN = _os.environ.get('RT_DIR', '.'); OUT = _os.path.join(_os.environ.get('ELLIPS_OUT', '.'), '')
SAMPLES = ('B3-Cs2CO3', 'B3-Cs2CO3-2', 'Bphen-Cs2CO3', 'Bphen-Cs2CO3-2'); REFS = ('glass', 'encap', 'glass-encap', 'glass-encap-temp')
PAT = re.compile(r'^(?P<what>.+?)-(?P<pol>[sp])pol-(?P<q>[RT])(?P<rest>(-t\d+)?(-temp)?)\.csv$')


def read(path):
    rows = []
    for r in csv.reader(open(path, newline='', encoding='utf-8-sig')):
        try: rows.append((float(r[0]), float(r[1])))
        except (ValueError, IndexError): pass
    a = np.array(rows); return a[np.argsort(a[:, 0])]


def collect():
    D = {}
    for p in sorted(glob.glob(_os.path.join(IN, '*.csv'))):
        m = PAT.match(_os.path.basename(p))
        if not m: print('skipped', _os.path.basename(p)); continue
        what = m['what'] + ('-temp' if 'temp' in m['rest'] else '')
        if what == 'encap-reverse': what = 'encap'                      # the same plate turned over: a repeat of T
        D.setdefault((what, m['pol']), {}).setdefault(m['q'], []).append((_os.path.basename(p), read(p)))
    return D


def main():
    D = collect(); wl = np.arange(320.0, 880.5, 1.0); res = {}
    for (what, pol), q in sorted(D.items()):
        if 'R' not in q or 'T' not in q: print('%s %s-pol: only %s measured, no A' % (what, pol, '/'.join(q))); continue
        st = {}
        for k in 'RT':
            a = np.array([np.interp(wl, d[:, 0], d[:, 1]) for _, d in q[k]]); st[k] = a.mean(0); st['d' + k] = (a.max(0) - a.min(0)) / 2; st['n' + k] = len(a)
        res[(what, pol)] = dict(R=st['R'], T=st['T'], A=100 - st['R'] - st['T'], dA=st['dR'] + st['dT'], nR=st['nR'], nT=st['nT'], files=[f for k in 'RT' for f, _ in q[k]])
    for (what, pol), r in res.items():
        if what in SAMPLES and ('glass-encap', pol) in res:
            ref = res[('glass-encap', pol)]; r['Ap'] = r['A'] - ref['A']; r['dAp'] = r['dA'] + ref['dA']
    cols = ['wavelength_nm']; M = [wl]
    for (what, pol), r in res.items():
        for k in ('T', 'R', 'A') + (('Ap',) if 'Ap' in r else ()): cols.append('%s_%s_%s' % (what, pol, {'Ap': "A'"}.get(k, k))); M.append(r[k])
    np.savetxt(OUT + 'rt_abs.csv', np.array(M).T, delimiter=',', fmt='%.4f', header=','.join(cols), comments='')
    pts = (350, 400, 450, 500, 550, 600, 650, 700, 800, 880); at = lambda y, w: float(np.interp(w, wl, y))
    json.dump({'%s_%s' % k: dict(files=r['files'], **{q: {str(w): at(r[q], w) for w in pts} for q in ('T', 'R', 'A', 'dA') + (('Ap', 'dAp') if 'Ap' in r else ())}) for k, r in res.items()}, open(OUT + 'rt_abs.json', 'w'), indent=1)
    print('\n%-18s %-3s %-5s | A (%%) at ' % ('what', 'pol', 'nR/nT') + ' '.join('%5d' % w for w in pts) + ' | repeat spread at 550')
    for (what, pol), r in res.items(): print('%-18s %-3s %d/%d   | %s' % (what, pol, r['nR'], r['nT'], ' ' * 9) + ' '.join('%5.1f' % at(r['A'], w) for w in pts) + ' | +-%.1f' % at(r['dA'], 550))
    print("\nA' = A(sample) - A(glass-encap bonded), %")
    for (what, pol), r in res.items():
        if 'Ap' in r: print('%-18s %-3s       | %s' % (what, pol, ' ' * 9) + ' '.join('%5.1f' % at(r['Ap'], w) for w in pts) + ' | +-%.1f' % at(r['dAp'], 550))
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(13, 9)); col = dict(zip(SAMPLES, ('C0', 'C9', 'C1', 'C3'))); rc = dict(zip(REFS, ('0.6', '0.4', 'k', 'C2')))
    for (what, pol), r in res.items():
        ls = '-' if pol == 's' else '--'; c = col.get(what, rc.get(what)); lab = '%s (%s)' % (what, pol)
        if what in SAMPLES:
            ax[0, 0].plot(wl, r['T'], ls, color=c, label=lab); ax[0, 1].plot(wl, r['R'], ls, color=c, label=lab); ax[1, 0].plot(wl, r['A'], ls, color=c, label=lab)
            if 'Ap' in r: ax[1, 1].plot(wl, r['Ap'], ls, color=c, label=lab); ax[1, 1].fill_between(wl, r['Ap'] - r['dAp'], r['Ap'] + r['dAp'], color=c, alpha=0.12, lw=0)
        else:
            ax[0, 0].plot(wl, r['T'], ls, color=c, lw=1, label=lab); ax[0, 1].plot(wl, r['R'], ls, color=c, lw=1, label=lab); ax[1, 0].plot(wl, r['A'], ls, color=c, lw=1, label=lab)
    for a, t in zip(ax.ravel(), ('T (%)', 'R (%)', 'A = 100 - T - R (%)', "A' = A(sample) - A(glass-encap, bonded) (%), band = spread of the repeats")):
        a.set_title(t); a.set_xlabel('wavelength (nm)'); a.set_xlim(320, 880); a.grid(alpha=0.3); a.legend(fontsize=7, ncol=2)
    ax[1, 0].set_ylim(-3, 40); ax[1, 1].set_ylim(-3, 35); ax[1, 1].axhline(0, color='k', lw=0.5)
    fig.tight_layout(); fig.savefig(OUT + 'rt_abs.png', dpi=140)


if __name__ == '__main__':
    main()
