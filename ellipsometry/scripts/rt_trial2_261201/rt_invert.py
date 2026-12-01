"""n,k of the encapsulated Cs2CO3-doped films from R and T ("trial2"), by a layer model.

What is in the beam.  The bonded glass-encap reference reflects 14 %, like two separate plates (four glass/air
faces, 14.6 % expected) and unlike an index-matched bond (8 %): there is a gap between the plates, the adhesive
is at the edge.  So the sample is

    air | glass (thick) | film d (coherent) | gap n = 1 (thick) | encap glass (thick) | air

Thick parts are added as intensities (no interference), the film coherently.  s-polarization; T at normal
incidence, R at 8 deg.

Step 1  glass and encap alone: index from R (Cauchy), internal transmittance from T, per wavelength.
Step 2  check: the two plates in series against the measured glass-encap references (pressed and bonded).
Step 3  film: Kramers-Kronig-consistent dispersion (Gaussians every 0.1 eV, 1.2-4.0 eV, UV pole, eps_inf) and
        thickness fitted to T and R, 370-880 nm; every thickness imposed in turn first (thickness scan).
        Variants: light entering through the glass or through the encap; package 'ideal' (step 1 as is) or
        'bonded' (model T and R scaled by measured-bonded / modelled reference: the extra loss of the bonded
        reference taken to be present on the sample too).
-> rt_invert.json, nk_rt_<sample>.csv, rt_invert.png"""
import os as _os, sys, json
import numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import rt_abs as A
from scipy.optimize import least_squares, brentq

OUT = A.OUT; LO, HI = 370.0, 880.0; ANG_R = 8.0
SMOOTH = 0.02; E_UV = 7.0; HC = 1239.841984
SAMPLES = A.SAMPLES


def fres_s(n1, n2, s):
    q1, q2 = np.sqrt(n1**2 - s**2 + 0j), np.sqrt(n2**2 - s**2 + 0j); return (q1 - q2) / (q1 + q2), 2 * q1 / (q1 + q2), q1, q2


def iface(n1, n2, ang):
    """intensity (R_front, R_back, T) of a bare interface, s-pol"""
    r, t, q1, q2 = fres_s(n1, n2, np.sin(np.deg2rad(ang))); R = np.abs(r)**2; return R, R, 1 - R


def film(n1, N, n3, d, wl, ang):
    """coherent film between media n1 and n3 (real): (R seen from 1, R seen from 3, T), s-pol"""
    s = np.sin(np.deg2rad(ang)); r12, t12, q1, q2 = fres_s(n1, N, s); r23, t23, _, q3 = fres_s(N, n3, s); e = np.exp(1j * 2 * np.pi * q2 * d / wl)
    den = 1 + r12 * r23 * e**2; r = (r12 + r23 * e**2) / den; t = t12 * t23 * e / den
    rb = (-r23 - r12 * e**2) / den
    return np.abs(r)**2, np.abs(rb)**2, np.abs(t)**2 * (q3.real / q1.real)


def slab(tau): return 0.0 * tau, 0.0 * tau, tau


def chain(els):
    Rf, Rb, T = els[0]
    for rf, rb, t in els[1:]:
        den = 1 - Rb * rf; Rf, Rb, T = Rf + T**2 * rf / den, rb + t**2 * Rb / den, T * t / den
    return Rf, Rb, T


def cauchy(p, wl): return p[0] + p[1] * (1000.0 / wl)**2


def plate(wl, Rm, Tm):
    """index (Cauchy, from R at 8 deg) and internal transmittance (from T at 0 deg, per wavelength) of a bare plate"""
    def tau_of(n):
        r = ((n - 1) / (n + 1))**2; b = (1 - r)**2 / Tm; return (-b + np.sqrt(b**2 + 4 * r**2)) / (2 * r**2)      # T = (1-r)^2 tau / (1 - r^2 tau^2)
    def res(p):
        n = cauchy(p, wl); tau = tau_of(n); Rf, _, _ = chain([iface(1.0, n, ANG_R), slab(tau), iface(n, 1.0, ANG_R)]); return Rf - Rm
    p = least_squares(res, [1.5, 0.005], bounds=([1.3, 0], [1.8, 0.05])).x; n = cauchy(p, wl)
    return dict(p=[float(t) for t in p], n=n, tau=np.clip(tau_of(n), 0, 1), rms_R=float(100 * np.sqrt(np.mean(res(p)**2))))


def package(G, E, Nf, d, wl, side):
    """-> T (0 deg), R (8 deg) of air | glass | film | gap | encap | air, light entering through `side`"""
    out = []
    for ang in (0.0, ANG_R):
        els = [iface(1.0, G['n'], ang), slab(G['tau'])] + ([film(G['n'], Nf, 1.0, d, wl, ang)] if Nf is not None else [iface(G['n'], 1.0, ang)]) + [iface(1.0, E['n'], ang), slab(E['tau']), iface(E['n'], 1.0, ang)]
        out.append(chain(els))
    return out[0][2], (out[1][0] if side == 'glass' else out[1][1])


class Basis:
    def __init__(self, wl):
        import gp_model as P
        c = np.arange(1.2, 4.01, 0.1); self.kb = P.KKBasis(wl, c, np.full(len(c), 0.16), E_UV); self.n = self.kb.n
    def N(self, x): return self.kb.N(x[2:], x[1], x[0])


def load():
    D = A.collect(); wl = np.arange(LO, HI + 0.5, 2.0)
    get = lambda what, q, pol='s': np.mean([np.interp(wl, d[:, 0], d[:, 1]) for _, d in D[(what, pol)][q]], 0) / 100
    return wl, get


def fit_film(a):
    name, side, pkg, d_fix = a[:4]; wl, get = load(); Tm, Rm = get(name, 'T'), get(name, 'R')
    G = plate(wl, get('glass', 'R'), get('glass', 'T')); E = plate(wl, get('encap', 'R'), get('encap', 'T'))
    cT = cR = 1.0
    if pkg == 'bonded':
        T0, R0 = package(G, E, None, 0, wl, side); cT, cR = get('glass-encap', 'T') / T0, get('glass-encap', 'R') / R0
    B = Basis(wl); nb = B.n; D2 = np.diff(np.eye(nb), 2, axis=0)
    def res(x, reg=True):
        d = d_fix if d_fix else x[0]; y = x if d_fix else x[1:]; T, R = package(G, E, B.N(y), d, wl, side)
        r = np.r_[cT * T - Tm, cR * R - Rm]; return np.r_[r, SMOOTH * 0.01 * (D2 @ y[2:])] if reg else r
    lo = np.r_[1.0, 0.0, np.zeros(nb)]; hi = np.r_[4.0, 300.0, np.full(nb, 5.0)]; x0 = np.r_[1.8, 40.0, np.full(nb, 0.05)]
    if not d_fix: lo, hi, x0 = np.r_[60.0, lo], np.r_[320.0, hi], np.r_[a[4], a[5]]
    r = least_squares(res, np.clip(x0, lo + 1e-9, hi - 1e-9), bounds=(lo, hi), x_scale='jac', max_nfev=300)
    y = r.x if d_fix else r.x[1:]; q = res(r.x, False); N = B.N(y); n2 = len(wl)
    out = dict(sample=name, side=side, pkg=pkg, d=float(d_fix if d_fix else r.x[0]), rms=float(100 * np.sqrt(np.mean(q**2))), rms_T=float(100 * np.sqrt(np.mean(q[:n2]**2))), rms_R=float(100 * np.sqrt(np.mean(q[n2:]**2))),
               x=[float(t) for t in y], nk={str(w): [float(np.interp(w, wl, N.real)), float(np.interp(w, wl, N.imag))] for w in (400, 450, 500, 550, 600, 650, 700, 800, 880)})
    if not d_fix:
        J = r.jac; out['d_ci'] = float(1.645 * np.sqrt(np.linalg.pinv(J.T @ J)[0, 0] * np.sum(r.fun**2) / (r.fun.size - r.x.size)))
    return out


def main():
    from multiprocessing import Pool
    wl, get = load(); G = plate(wl, get('glass', 'R'), get('glass', 'T')); E = plate(wl, get('encap', 'R'), get('encap', 'T'))
    print('glass: n(550) %.3f, internal T(550) %.4f, R misfit %.2f %% | encap: n(550) %.3f, internal T(550) %.4f, R misfit %.2f %%' % (cauchy(G['p'], 550), np.interp(550, wl, G['tau']), G['rms_R'], cauchy(E['p'], 550), np.interp(550, wl, E['tau']), E['rms_R']))
    T0, R0 = package(G, E, None, 0, wl, 'glass'); _, R0e = package(G, E, None, 0, wl, 'encap'); at = lambda y, w=550: 100 * float(np.interp(w, wl, y))
    D = A.collect(); tempT = np.mean([np.interp(wl, d[:, 0], d[:, 1]) for _, d in D[('glass-encap-temp', 's')]['T']], 0) / 100
    print('two plates in series at 550 nm: model T %.1f, R %.1f (glass first) / %.1f (encap first) | measured pressed T %.1f | bonded T %.1f, R %.1f' % (at(T0), at(R0), at(R0e), at(tempT), at(get('glass-encap', 'T')), at(get('glass-encap', 'R'))))
    grid = np.arange(80.0, 300.1, 5.0)
    with Pool(8) as pool:
        scan = pool.map(fit_film, [(s, side, pkg, float(d)) for s in SAMPLES for side in ('glass', 'encap') for pkg in ('ideal', 'bonded') for d in grid], chunksize=4)
        key = lambda o: (o['sample'], o['side'], o['pkg']); best = {}
        for o in scan:
            if key(o) not in best or o['rms'] < best[key(o)]['rms']: best[key(o)] = o
        fits = pool.map(fit_film, [(k[0], k[1], k[2], None, o['d'], o['x']) for k, o in best.items()], chunksize=1)
    json.dump(dict(glass=G['p'], encap=E['p'], scan=[{k: v for k, v in o.items() if k != 'x'} for o in scan], fits=fits), open(OUT + 'rt_invert.json', 'w'), indent=1)
    print('\n%-15s %-6s %-7s %6s %6s %6s %12s | n,k at 450 / 550 / 650 / 800 | thicknesses within 1.5 x the best misfit' % ('sample', 'enters', 'package', 'rms %', 'T', 'R', 'd (nm)'))
    for o in fits:
        sc = [s for s in scan if key(s) == key(o)]; ok = [s['d'] for s in sc if s['rms'] < 1.5 * o['rms']]
        print('%-15s %-6s %-7s %6.2f %6.2f %6.2f %6.1f+-%.1f | ' % (o['sample'], o['side'], o['pkg'], o['rms'], o['rms_T'], o['rms_R'], o['d'], o['d_ci']) + '  '.join('%.3f %.4f' % tuple(o['nk'][w]) for w in ('450', '550', '650', '800')) + ' | %s' % (', '.join('%.0f' % d for d in ok) or '-'))
    # outputs for the preferred variant of each sample: the side with the smaller misfit, ideal package; the bonded package as the band
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(16, 8.5)); col = dict(zip(SAMPLES, ('C0', 'C9', 'C1', 'C3'))); B = Basis(wl); pref = {}
    for s in SAMPLES:
        side = min((o for o in fits if o['sample'] == s and o['pkg'] == 'ideal'), key=lambda o: o['rms'])['side']
        oi, ob = [[o for o in fits if o['sample'] == s and o['side'] == side and o['pkg'] == p][0] for p in ('ideal', 'bonded')]; pref[s] = side
        Ni, Nb = B.N(np.array(oi['x'])), B.N(np.array(ob['x']))
        np.savetxt(OUT + 'nk_rt_%s.csv' % s, np.c_[wl, Ni.real, Ni.imag, Nb.real, Nb.imag], delimiter=',', fmt='%.5f', comments='',
                   header='# %s, light enters through the %s; ideal package d = %.1f nm; bonded-reference package d = %.1f nm\nwavelength_nm,n_ideal,k_ideal,n_bonded,k_bonded' % (s, side, oi['d'], ob['d']))
        ax[0, 0].plot(wl, Ni.imag, color=col[s], label='%s, d %.0f nm' % (s, oi['d'])); ax[0, 0].plot(wl, Nb.imag, '--', color=col[s], lw=1)
        ax[0, 1].plot(wl, Ni.real, color=col[s], label='%s' % s); ax[0, 1].plot(wl, Nb.real, '--', color=col[s], lw=1)
        T, R = package(G, E, Ni, oi['d'], wl, side)
        ax[1, 0].plot(wl, 100 * get(s, 'T'), '.', ms=2, color=col[s]); ax[1, 0].plot(wl, 100 * T, color=col[s], lw=1, label=s)
        ax[1, 1].plot(wl, 100 * get(s, 'R'), '.', ms=2, color=col[s]); ax[1, 1].plot(wl, 100 * R, color=col[s], lw=1, label=s)
        for pkg, ls in (('ideal', '-'), ('bonded', '--')):
            sc = sorted((o for o in scan if o['sample'] == s and o['side'] == side and o['pkg'] == pkg), key=lambda o: o['d'])
            ax[0, 2].semilogy([o['d'] for o in sc], [o['rms'] for o in sc], ls, color=col[s], label='%s, %s' % (s, pkg)); ax[1, 2].plot([o['d'] for o in sc], [o['nk']['600'][1] for o in sc], ls, color=col[s])
    for a, t, xl in ((ax[0, 0], 'k (solid: ideal package, dashed: bonded-reference package)', 0), (ax[0, 1], 'n', 0), (ax[1, 0], 'T (%): measured dots, model line', 0), (ax[1, 1], 'R (%): measured dots, model line', 0),
                     (ax[0, 2], 'thickness scan: rms misfit of T and R (%)', 1), (ax[1, 2], 'thickness scan: k(600 nm) at each imposed thickness', 1)):
        a.set_title(t); a.set_xlabel('thickness (nm)' if xl else 'wavelength (nm)'); a.grid(alpha=0.3)
        if a is not ax[1, 2]: a.legend(fontsize=7)
    ax[0, 0].set_ylim(0, 0.1)
    fig.tight_layout(); fig.savefig(OUT + 'rt_invert.png', dpi=140); print('preferred side:', pref)


if __name__ == '__main__':
    main()
