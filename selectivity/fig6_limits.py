"""Fig. 6: what limits each structure, dependence on the round-trip loss, and upper bounds for passive structures.

(a) Loss budget (Al device, 550 nm): extracted share eta_sta; share lost to missing or reflective mixing, FR(p) - eta_sta;
    share lost to an escape probability below the etendue limit, FR(1/n^2) - FR(p); remainder 1 - FR(1/n^2).
    FR(p) = p / [p + (1 - p) A'].
(b) eta_sta against the round-trip loss, with the loss of the Al stack scaled as R = 1 - s (1 - R_LED); symbols: the three
    actual stacks (not shown for the planar interface, which does not mix and follows the launched distribution).
(c) Upper bounds under p <= 1/n^2 and 0 <= B_T <= 1 for the launched distribution of the Al device: angle-independent
    B_T = 1/n^2; the best B_T for a face that mixes its returned light itself (Eq. 7); the best B_T when the returned light is
    mixed in transmission (returns distributed as g).  Shown relative to the hemispherical MLA.
Also checks that, for uniform-radiance input and angle-independent reflectance, the second-pass escape probability of every
library structure equals p_mix.  Writes ../figures_oe/fig6_design_limits.{png,pdf,xlsx}."""
import sys, glob, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import minimize
from openpyxl import Workbook
from matplotlib.ticker import NullFormatter
import sel
sys.path.insert(0, '..'); import figstyle as FS; FS.apply()
DV = np.load('data/devices.npz'); MB = np.load('../multipass_reset/bsdfs.npz'); SL = np.load('data/slabs.npz'); g = sel.WL.reshape(90, 2).sum(1); g = g / g.sum()
I = np.eye(sel.NB); Rf, Tf = sel.tmm_RT([], 550.0, sel.TH, 1.51)


def slab(Ts, Rs):
    U = np.linalg.solve(I - Rs * Rf[None, :], Ts); BT = (Tf[:, None] * U).sum(0); BR = Rs + (Ts * Rf[None, :]) @ U
    W2 = sel.WL.reshape(90, 2); f = (W2 / W2.sum(1, keepdims=True)).ravel()
    return (BT * f).reshape(90, 2).sum(1), (BR * f[None, :]).reshape(90, 2, 90, 2).sum(axis=(1, 3))


LIB = {'planar': slab(I, np.zeros_like(I))}
for k in ('g0.0_t0.25_w1', 'g0.0_t1.0_w1', 'g0.8_t0.25_w1', 'g0.8_t1.0_w1', 'g0.9_t1.0_w1', 'g0.8_t4.0_w1'): LIB['scatter ' + k[:-3]] = slab(*SL[k])
for d in sorted({k.rsplit('_', 1)[0] for k in MB.files if k.endswith('_BT')} - {'free_0-20'}): LIB['MLA ' + d] = (MB[d + '_BT'].sum(1), MB[d + '_BR'].T)
for f in sorted(glob.glob('../multipass_reset/random_sweep/*.npz')):
    z = np.load(f); LIB[os.path.basename(f)[:-4]] = (z['BT'].sum(1), z['BR'].T)
# ---- check: second-pass escape probability for uniform-radiance input equals p_mix
dev = []
for nm, (pT, BR) in LIB.items():
    p = pT @ g; pm = p - ((pT - p) ** 2 @ g) / (1 - p); v = BR @ g; dev.append(abs(pT @ v / v.sum() - pm))
print(f'second pass vs p_mix, uniform radiance, {len(LIB)} structures: max |difference| {max(dev):.4f}')
P = DV['Al_P'][75].reshape(90, 2).sum(1); R0 = DV['Al_R'][75].reshape(90, 2).mean(1); A0 = 1 - R0 @ g; CAP = 1 / 1.51 ** 2
full = lambda pT, BR, R, Pin=P: float(pT @ np.linalg.solve(np.eye(90) - R[:, None] * BR, Pin)); FRm = lambda p, a: p / (p + (1 - p) * a)
scaled = lambda a: np.clip(1 - (a / A0) * (1 - R0), 0, 1)
SEL = [('Planar interface', 'planar', '#7d7c76'), ('Wavy surface, slope 0.2', 'W_slope0.2', '#f3b6cd'), ('Wavy surface, slope 0.4', 'W_slope0.4', '#e87ba4'),
       ('Scattering layer, $\\tau^*$ = 4', 'scatter g0.8_t4.0', '#0d7a53'), ('Scattering layer, $\\tau^*$ = 0.25', 'scatter g0.8_t0.25', '#1baf7a'),
       ('Freeform MLA', 'MLA free_total', '#eb6834'), ('Hemispherical MLA', 'MLA hemi_total', '#2a78d6'), ('Random MLA', 'A_shape0.2', '#6250d6'), ('Wavy surface, slope 1.5', 'W_slope1.5', '#b8456f')]
fig = plt.figure(figsize=(FS.W, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1], hspace=0.5, wspace=0.42)
# (a)
a = fig.add_subplot(gs[0, :]); CC = ['#2a78d6', '#eb6834', '#f2b134', '#cfcfca']; rows_a = []
LAB = ['Extracted', 'Lost to missing or reflective mixing', 'Lost to an escape probability below $1/n^2$', 'Remaining device loss']
for k, (lab, nm, _) in enumerate(SEL[::-1]):
    pT, BR = LIB[nm]; p = pT @ g; e = full(pT, BR, R0); f1 = FRm(p, A0); f2 = FRm(CAP, A0); seg = [e, max(f1 - e, 0), max(f2 - max(f1, e), 0), 1 - f2]; x = 0
    for j, sv in enumerate(seg):
        a.barh(k, sv * 100, left=x, color=CC[j], height=0.7, label=LAB[j] if k == 0 else None)
        if sv > 0.03: a.text(x + sv * 50, k, f'{sv * 100:.0f}', ha='center', va='center', fontsize=6.6, color='white' if j < 2 else 'k')
        x += sv * 100
    rows_a.append([lab.replace('$\\tau^*$', 'tau*'), float(p)] + [float(s * 100) for s in seg])
a.set_yticks(range(len(SEL))); a.set_yticklabels([s[0] for s in SEL[::-1]], fontsize=7); a.set_xlim(0, 100); a.set_ylim(-0.6, len(SEL) - 0.4)
a.set_xlabel('Share of the light in the substrate (%)'); a.tick_params(axis='y', which='both', length=0, right=False)
a.legend(ncol=2, fontsize=6.8, loc='lower center', bbox_to_anchor=(0.42, 1.0), columnspacing=1.2, handlelength=1.2); FS.label(a, 'a', x=-0.38, y=1.08)
# (b)
b = fig.add_subplot(gs[1, 0]); As = np.geomspace(0.01, 0.3, 28); rows_b = []
for lab, nm, c in SEL:
    if nm in ('W_slope0.2', 'MLA free_total', 'W_slope1.5'): continue
    pT, BR = LIB[nm]; y = [full(pT, BR, scaled(x)) for x in As]; b.plot(As, y, color=c, lw=1.3, label=lab); rows_b.append([lab.replace('$\\tau^*$', 'tau*'), 'scaled Al stack'] + y)
    if nm == 'planar': continue
    for d in ('Al', 'Ag', 'LL15'):
        Pd = DV[f'{d}_P'][75].reshape(90, 2).sum(1); Rd = DV[f'{d}_R'][75].reshape(90, 2).mean(1)
        b.plot(1 - Rd @ g, full(pT, BR, Rd, Pd), 'o', color=c, ms=3.4, mec='k', mew=0.4, zorder=3)
b.set_xscale('log'); b.set_xticks([0.01, 0.03, 0.1, 0.3]); b.set_xticklabels(['0.01', '0.03', '0.1', '0.3']); b.set_xlim(0.01, 0.3); b.xaxis.set_minor_formatter(NullFormatter()); b.set_ylim(0.3, 1.0)
b.set_xlabel(r"Round-trip loss $A'$"); b.set_ylabel(r'$\eta_{\mathrm{sta}}$'); b.legend(fontsize=5.8, loc='lower left', labelspacing=0.2, handlelength=1.1, bbox_to_anchor=(0.0, 0.1)); FS.label(b, 'b')


def eta_refl(B, R): q = g * (1 - B); q = q / q.sum(); u = q * R; return P @ B + (u @ B) * (P @ (1 - B)) / (1 - u @ (1 - B))
def eta_trans(B, R): u = g * R; return P @ B + (u @ B) * (P @ (1 - B)) / (1 - u @ (1 - B))
def best(fun, R):
    out = None
    for x0 in (np.full(90, CAP), np.where(np.argsort(np.argsort(-(P / g))) < 40, 0.9, 0.05)):
        x0 = np.clip(x0 * CAP / (g @ x0), 1e-3, 1 - 1e-3)
        r = minimize(lambda B: -fun(B, R), x0, bounds=[(0, 1)] * 90, constraints=[{'type': 'ineq', 'fun': lambda B: CAP - g @ B}], method='SLSQP', options=dict(maxiter=400, ftol=1e-10))
        if out is None or -r.fun > out[0]: out = (-r.fun, r.x)
    return out


# (c)
c = fig.add_subplot(gs[1, 1]); A2 = np.unique(np.r_[np.geomspace(0.01, 0.3, 8)[[0, 1, 2, 3, 4, 5, 7]], A0]); pT, BR = LIB['MLA hemi_total']; rows_c = []
for x in A2:
    R = scaled(x); h = full(pT, BR, R); fl = eta_refl(np.full(90, CAP), R); er, Br = best(eta_refl, R); et, Bt = best(eta_trans, R)
    rows_c.append([float(x), h, fl, er, et, float(P @ Br), float(P @ Bt)])
    if abs(x - A0) < 1e-9: print(f"A' = {x:.3f}: hemispherical MLA {h:.3f}, angle-independent {fl:.3f}, best self-mixing face {er:.3f} (first pass {P @ Br:.3f}), selective + transmissive {et:.3f} (first pass {P @ Bt:.3f})")
rc = np.array(rows_c)
for j, col, ls, lab in ((4, '#0d7a53', '-', 'Angle-selective face with\nseparate transmissive mixing'), (3, '#eb6834', '-', 'Best self-mixing face'), (2, 'k', ':', 'Angle-independent $B_T$')):
    c.plot(rc[:, 0], (rc[:, j] - rc[:, 1]) * 100, ls, color=col, lw=1.3, marker='o', ms=2.8, label=lab)
c.axhline(0, color='#2a78d6', lw=1.2); c.text(0.28, -0.15, 'Hemispherical MLA', color='#2a78d6', fontsize=6.4, va='top', ha='right')
c.set_xscale('log'); c.set_xticks([0.01, 0.03, 0.1, 0.3]); c.set_xticklabels(['0.01', '0.03', '0.1', '0.3']); c.set_xlim(0.01, 0.3); c.xaxis.set_minor_formatter(NullFormatter()); c.set_ylim(-1, 9)
c.set_xlabel(r"Round-trip loss $A'$"); c.set_ylabel(r'Upper bound of $\eta_{\mathrm{sta}}$ (pp)'); c.legend(fontsize=5.8, loc='upper left', labelspacing=0.3, handlelength=1.3); FS.label(c, 'c')
FS.save(fig, '../figures_oe/fig6_design_limits'); plt.close(fig)
wb = Workbook(); wb.remove(wb.active)
for title, hdr, rows in (('a_loss_budget', ['structure', 'p', 'extracted_pct', 'lost_mixing_pct', 'lost_low_p_pct', 'remaining_device_loss_pct'], rows_a),
                         ('b_eta_vs_loss', ['structure', 'series'] + [f'A={x:.4f}' for x in As], rows_b),
                         ('c_upper_bounds', ['A', 'eta_hemispherical_MLA', 'eta_angle_independent', 'eta_best_self_mixing', 'eta_selective_plus_transmissive', 'first_pass_self_mixing', 'first_pass_selective'], rows_c)):
    ws = wb.create_sheet(title); ws.append(hdr)
    for r in rows: ws.append([float(x) if isinstance(x, (np.floating, np.integer)) else x for x in r])
wb.save('../figures_oe/fig6_design_limits.xlsx')
for r in rows_a[::-1]: print('  budget', r[0], [round(x, 1) for x in r[2:]])
