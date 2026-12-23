"""A CompleteEASE result for the same nine files (table of n,k at 1 nm + thickness, roughness, oxide; tab-separated,
path in SJ_CE_TSV) against this session's fit: its n,k and thicknesses put into the same stack and scored on the
measured data, with no angle offset and with the offset as the only free parameter.  -> sj_compare.json / .png"""
import os as _os
ELLIPS_OUT = _os.environ.get('ELLIPS_OUT', '.')
import sys, json, numpy as np
_H = _os.path.dirname(_os.path.abspath(__file__)); sys.path.insert(0, _H); sys.path.insert(0, _os.path.join(_H, '../grahil_perov_261124'))
import sj_load as L, sj_fit as F, gp_model as P, gp_grahil as GH
from sj_report import PICK
from scipy.optimize import least_squares

W = _os.path.join(ELLIPS_OUT, '')
# CompleteEASE summary (thickness and roughness in nm), column label in the table per film
CE = {'B3PYMPM': dict(col='B3PYMPM', d=36.831, mse=4.758), 'CS2CO3': dict(col='CS2CO3', d=40.534, mse=10.772), 'LiF 1': dict(col='LiF 1', d=96.41, mse=8.188),
      'LiF 2': dict(col='LiF 2', d=94.001, mse=8.317), 'TAPC': dict(col='TAPC', d=36.188, mse=12.137), 'TcTa': dict(col='TcTa', d=35.081, mse=14.62),
      'ZnS 1': dict(col='ZnS', d=88.769, d_r=2.802, mse=3.882), 'Zn 2': dict(col='ZnS 2', d=88.496, d_r=3.361, mse=3.99)}
CE_OX = 2.6


def table():
    rows = [l.rstrip('\n').split('\t') for l in open(_os.environ['SJ_CE_TSV'], encoding='utf-8')]; h = rows[0]; a = np.array(rows[1:], float); out = {}
    for name, c in CE.items():
        g = lambda pre: a[:, h.index('%s, %s' % (pre, c['col']))]
        if 'n_o, ' + c['col'] in h: out[name] = (g('n_o') + 1j * g('k_o'), g('n_e') + 1j * g('k_e'))
        else: out[name] = (g('n') + 1j * g('k'), None)
    return a[:, 0], out


def score(name, wlt, No, Ne, lo, hi):
    d = L.load(name, lo, hi, 2); wl = d['wl']; air, ox, si = P.n_air(wl), P.n_ox(wl), P.n_si(wl); meas = P.data_ncs(d); c = CE[name]
    no = np.interp(wl, wlt, No.real) + 1j * np.interp(wl, wlt, No.imag)
    def mod(off):
        ang = d['ang'] + off
        if Ne is not None:
            ne = np.interp(wl, wlt, Ne.real) + 1j * np.interp(wl, wlt, Ne.imag)
            return GH.ncs_uni(wl, ang, [air**2, no**2, ox**2, si**2], [air**2, ne**2, ox**2, si**2], [c['d'], CE_OX])
        Ls = [air] + ([P.bruggeman(no, air, 0.5)] if 'd_r' in c else []) + [no, ox, si]
        return P.ncs(wl, ang, Ls, ([c['d_r']] if 'd_r' in c else []) + [c['d'], CE_OX])
    r0 = P.resid(mod(0.0), meas); r1 = least_squares(lambda x: P.resid(mod(x[0]), meas), [0.2], bounds=([-2], [2]))
    return float(P.mse_ncs(r0, 0)), float(r1.x[0]), float(P.mse_ncs(r1.fun, 1))


def main():
    wlt, T = table(); J = json.load(open(W + 'sj_fits.json')); R = {(r['name'], r['variant']): r for r in J['fits']}; out = {}
    print('%-8s | CE: d (nm)  n,k(550)       CE MSE | its n,k on the data, 210-1000 nm: MSE, [offset fitted: deg, MSE] | 192-1688 nm: MSE, [deg, MSE] | this fit: d, n,k(550), MSE' % 'film')
    for name in L.FILMS:
        No, Ne = T[name]; a = score(name, wlt, No, Ne, 210, 1000); b = score(name, wlt, No, Ne, 192, 1690); r = R[(name, PICK[name])]; n550 = complex(np.interp(550, wlt, No.real), np.interp(550, wlt, No.imag))
        out[name] = dict(ce_d=CE[name]['d'], ce_n550=[n550.real, n550.imag], ce_mse=CE[name]['mse'], on_210_1000=a, on_192_1688=b, fit_d=r['struct']['d'], fit_n550=r['nk']['550'], fit_mse=r['mse'])
        print('%-8s | %6.1f  %.3f %.3f  %6.2f | %6.2f [%+.2f %6.2f] | %6.2f [%+.2f %6.2f] | %6.1f  %.3f %.3f  %5.2f' % (name, CE[name]['d'], n550.real, n550.imag, CE[name]['mse'], *a, *b, r['struct']['d'], *r['nk']['550'], r['mse']))
    json.dump(out, open(W + 'sj_compare.json', 'w'), indent=1)
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 8, figsize=(30, 8)); wl = np.arange(210.0, 1000.1, 2.0)
    for i, name in enumerate(L.FILMS):
        r = R[(name, PICK[name])]; N = F.nk_of(r, wl); s = r['struct'].get('s', 1.0); Ne2 = np.sqrt(1 + s * (N**2 - 1) + 0j); No, Ne = T[name]; m = wlt <= 1000
        for a, f in ((ax[0, i], np.real), (ax[1, i], np.imag)):
            a.plot(wl, f(N), 'C3', label='this fit, %.1f nm' % r['struct']['d']); a.plot(wlt[m], f(No)[m], 'C0', label='CompleteEASE, %.1f nm' % CE[name]['d'])
            if s != 1: a.plot(wl, f(Ne2), 'C3--')
            if Ne is not None: a.plot(wlt[m], f(Ne)[m], 'C0--')
            a.set_xlabel('wavelength (nm)'); a.grid(alpha=0.3); a.set_xlim(192, 1000)
        ax[0, i].set_title('%s: n (dashed out-of-plane)' % name); ax[1, i].set_title('k'); ax[0, i].legend(fontsize=7)
        if name not in F.ZNS and name != 'B3PYMPM' and name not in ('TAPC', 'TcTa'): ax[1, i].set_ylim(-0.005, 0.06)
    fig.tight_layout(); fig.savefig(W + 'sj_compare.png', dpi=110)


if __name__ == '__main__':
    main()
