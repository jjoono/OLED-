"""LightTools elements (.ent) of the 31 surface structures of the structure library (Supplement Table S2; the planar
interface and the six HG scattering layers are not surface structures), taken from the same geometry definitions as the
Python ray tracing:
  hex MLA (9)    one axisymmetric lenslet (radius 1, circular aperture), profile of multipass_reset/run_bsdfs.py
  random MLA (17) one periodic supercell of 6 x 6 lenslets as a height grid, geometry of multipass_reset/run_random_sweep.py
  wavy (5)       ../wavy_P7_slope1.1.ent with the texture parameter StretchZ = rms slope (the height scales linearly)
File structure: ../template_surfacepair_freeform.ent (LightTools 2023.03 SurfacePairLens with a freeform front surface).
Output: ent/<name>.1.ent, structures.csv (list read by bsdf_all_structures.m), structures_check.txt.
Run from lighttools/bsdf_library/:  python3 make_library_ents.py"""
import re, sys, csv, numpy as np
from scipy.io import loadmat
from scipy.interpolate import PchipInterpolator
sys.path.insert(0, '../../multipass_reset'); import hftrace_gen as G, hftrace_rand as T
R = '../../'; TPL = open('../template_surfacepair_freeform.ent').read(); SQ3 = np.sqrt(3.0); A = 2.0; K = 6
rows = []; chk = []

def block(gx, gy, Z):
    out = ['0 1 %d %d 0 0 %d 0 0 0' % (len(gx), len(gy), len(gx) * len(gy))]
    for j, y in enumerate(gy):                                     # x is the inner loop, as in LightTools-saved files
        out.append(' '.join('%.10g %.10g %.10g' % (x, y, z) for x, z in zip(gx, Z[j])))
    out.append('0 0 4 CartesianMapper 1 0 0 0 0'); return ' '.join(out) + ' \n'

def write(name, gx, gy, Z, W=None, Hh=None, tbase=0.3):
    """W, Hh = None: circular lenslet of diameter 2 (template unchanged). Otherwise a rectangular tile W x Hh."""
    hx, hy = 1.2 * abs(gx[0]), 1.2 * abs(gy[0])
    t = TPL.replace('@@FRONT_GRID@@\n', block(gx, gy, Z)).replace('@@REAR_GRID@@\n', block(np.linspace(-hx, hx, 5), np.linspace(-hy, hy, 5), np.zeros((5, 5))))
    if W is not None:
        lt = lambda v: ('%.10g' % v) + ('' if '.' in '%.10g' % v else '.')                       # LightTools writes 12 as "12."
        t, k1 = re.subn(r'setWidth: 2\.;', 'setWidth: %s;' % lt(W), t); t, k2 = re.subn(r'setHeight: 2\.;', 'setHeight: %s;' % lt(Hh), t)
        t, k3 = re.subn(r'(setApertureType: "Primitive";\s*setElementShape: )"Circular"', r'\1"Rectangular"', t)
        assert (k1, k2, k3) == (3, 3, 1)
    t, k4 = re.subn(r'(setPosition:  \{ 0\. 0\. )-0\.3(  \} ;\s*setOrientation: [^\n]*\n\s*setName: "SecondLensSurfacePrimitive")', r'\g<1>-%g\2' % tbase, t); assert k4 == 1
    assert '@@' not in t; open('ent/%s.1.ent' % name, 'w', newline='\n').write(t)

# ---------------------------------------------------------------- hexagonal MLAs: one lenslet
C = loadmat(R + 'opt_4band_result_25by25.mat'); H = loadmat(R + 'opt_hemisphere_result.mat'); F = loadmat(R + 'freeform_EQEtotal_result.mat')
HX, HY = H['HEMI_X'].ravel(), H['HEMI_Y'].ravel(); bands = ['0-20', '20-40', '40-60', '60-80', 'total']
designs = [('hemi_' + bands[j], np.concatenate((HX, HY, H['hemi_x'][j])), 'hemispherical MLA', 'EQE ' + bands[j]) for j in range(5)]
designs += [('free_' + bands[j], C['band_x'][j], 'freeform MLA', 'EQE ' + bands[j]) for j in (1, 2, 3)] + [('free_total', F['gBestX'].ravel(), 'freeform MLA', 'EQE total')]
g = np.linspace(-1.2138837776006681, 1.2138837776006681, 161); X, Y = np.meshgrid(g, g); RR = np.hypot(X, Y)
for name, xv, cls, target in designs:
    px = np.concatenate(([0.0], np.sort(xv[0:5]), [1.0])); py = np.concatenate(([1.0], xv[5:10], [0.0])); px, u = np.unique(px, return_index=True); py = py[u]
    f = PchipInterpolator(px, py); sz = float(xv[12]); s = float(f.derivative()(1.0)) * sz            # slope at the rim (negative)
    Z = np.where(RR <= 1, f(np.clip(RR, 0, 1)) * sz, -0.25 * np.tanh(abs(s) * (RR - 1) / 0.25))      # smooth continuation outside the aperture
    write(name, g, g, Z)
    rows.append([name, cls, target, 'hex', name + '.1.ent', 1.0, 1.0, 'XSpacing 1.7321, YSpacing 2 (hexagonal placement), lens radius 1'])
    chk.append('%-18s height %.4f (stretch %.4f), rim slope %.2f, grid 161 x 161' % (name, f(0.0) * sz, sz, s))

# ---------------------------------------------------------------- random MLAs: periodic supercell 12 x 20.785 (two skew cells)
rng = np.random.default_rng(11); r = np.linspace(0, 1, T.NT); jobs = []                              # same random sequence as run_random_sweep.py
HX5 = np.array([0.3, 0.5, 0.7, 0.85, 0.95]); HY5 = np.sqrt(1 - HX5 ** 2)
def hemi_sites(jitter=0.0, rspread=0.0, nprof=1):
    S = np.zeros((K, K, 4)); S[..., 0:2] = rng.uniform(-1, 1, (K, K, 2)) * jitter * G.A; S[..., 2] = 1.0 + rspread * rng.uniform(-1, 1, (K, K))
    S[..., 3] = rng.integers(0, nprof, (K, K)) if nprof > 1 else 0; return S
for s in (0.0, 0.1, 0.2, 0.4, 0.7, 1.0):
    prof = []
    while len(prof) < K * K:
        xv = np.concatenate([np.clip(HX5 + s * rng.normal(0, 0.25, 5), 0.02, 0.98), np.clip(HY5 + s * rng.normal(0, 0.4, 5), 0, 1.5), [1.0]])
        h = np.clip(T.spline_profile(xv), 0, None)
        if np.abs(np.gradient(h, r)).max() < 60: prof.append(h)
    Hs = np.array(prof); S = hemi_sites(nprof=K * K); S[..., 3] = rng.permutation(K * K).reshape(K, K); jobs.append(('A_shape%s' % s, Hs, S, 'lenslet shape, spread %s' % s))
hemi = np.sqrt(np.clip(1 - r ** 2, 0, None))
for s in (0.2, 0.4, 0.6):
    sc = 1 + s * rng.uniform(-1, 1, K * K); Hs = hemi[None, :] * sc[:, None]; S = hemi_sites(nprof=K * K); S[..., 3] = np.arange(K * K).reshape(K, K)
    jobs.append(('B_aspect%s' % s, Hs, S, 'lenslet height, spread %s' % s))
for d in (0.05, 0.1, 0.2, 0.3):
    jobs.append(('C_jitter%s' % d, hemi[None, :], hemi_sites(jitter=d), 'lenslet position, jitter %s' % d))
    jobs.append(('C2_jitter%s_r20' % d, hemi[None, :], hemi_sites(jitter=d, rspread=0.2), 'lenslet position, jitter %s, radius spread 0.2' % d))
WX, WY, DG, MG = K * A, K * A * SQ3, 0.05, 0.6                                                      # tile, grid spacing, margin
gx = np.linspace(-WX / 2 - MG, WX / 2 + MG, int(round((WX + 2 * MG) / DG)) + 1); ny = int(round((WY + 2 * MG) / DG)) + 1; gy = np.linspace(-WY / 2 - MG, WY / 2 + MG, ny)
X, Y = np.meshgrid(gx, gy)
def height(Hs, S, X, Y):
    Z = np.zeros_like(X)
    for jj in range(-9, 10):
        cy0 = jj * A * SQ3 / 2
        if abs(cy0) > WY / 2 + MG + 2.5: continue
        for ii in range(-12, 13):
            cx0 = ii * A + jj * A / 2
            if abs(cx0) > WX / 2 + MG + 2.5: continue
            jx, jy, rad, p = S[ii % K, jj % K]; ux = X - (cx0 + jx); uy = Y - (cy0 + jy); m = (np.abs(ux) < rad) & (np.abs(uy) < rad)
            rho = np.hypot(ux[m], uy[m]) / rad; h = np.where(rho < 1, rad * np.interp(rho, r, Hs[int(p)]), 0.0); Z[m] = np.maximum(Z[m], h)
    return Z
rq = np.random.default_rng(0); xq = rq.uniform(-6, 6, 400); yq = rq.uniform(-10, 10, 400)
for name, Hs, S, var in jobs:
    Z = height(Hs, S, X, Y); write(name, gx, gy, Z, WX, WY)
    D = np.ascontiguousarray(np.gradient(Hs, r, axis=1)); reach = float((S[..., 2] + np.hypot(S[..., 0], S[..., 1])).max())
    P = (np.ascontiguousarray(Hs), D, np.ascontiguousarray(S), np.zeros(K), np.array([1.0 if reach <= 1.6 else 2.0]), np.zeros(1))
    ref = np.array([G._surf_lens(a, b, *P)[0] for a, b in zip(xq, yq)]); mine = height(Hs, S, xq[None, :], yq[None, :])[0]
    per = max(abs(np.array([G._surf_lens(a + WX, b, *P)[0] for a, b in zip(xq, yq)]) - ref).max(), abs(np.array([G._surf_lens(a, b + WY, *P)[0] for a, b in zip(xq, yq)]) - ref).max())
    rows.append([name, 'random MLA', var, 'random', name + '.1.ent', 0.1, 1.0, 'tile 12 x 20.7846 (one period of the 6 x 6 supercell), XSpacing 1.2, YSpacing 2.07846 at Scale 0.1'])
    chk.append('%-18s height max %.3f, grid %d x %d, difference from the traced height function %.1e, periodicity error %.1e' % (name, Z.max(), len(gx), ny, abs(ref - mine).max(), per))

# ---------------------------------------------------------------- wavy surfaces: one file, StretchZ
for sg in (0.2, 0.4, 0.7, 1.0, 1.5):
    rows.append(['W_slope%s' % sg, 'wavy surface', 'rms slope %s' % sg, 'wavy', 'wavy_P7_slope1.1.ent', 0.1, sg, 'one element of 7 x 7 periods, XSpacing = YSpacing = zone = 8.4 at Scale 0.1'])
# ---------------------------------------------------------------- resolution test for the supercell grids (2026-12-28)
# A_shape0.0 (identical lenslets on the regular lattice) traced in LightTools with the 0.05 grid gave N_mix 4.6 where the
# Python tracing has 7.1: the grid rounds the creases between touching lenslets. Two test elements of the same structure:
#   A_shape0.0_lenslet  one lenslet with the smooth continuation, for the hexagonal model (no crease in the grid)
#   A_shape0.0_d025     the supercell tile with half the grid spacing
name0, Hs0, S0, _ = jobs[0]; f0 = PchipInterpolator(r, Hs0[0]); s0 = float(f0.derivative()(1.0))
g2 = np.linspace(-1.2138837776006681, 1.2138837776006681, 241); X2, Y2 = np.meshgrid(g2, g2); R2 = np.hypot(X2, Y2)
write('A_shape0.0_lenslet', g2, g2, np.where(R2 <= 1, f0(np.clip(R2, 0, 1)), -0.25 * np.tanh(abs(s0) * (R2 - 1) / 0.25)))
rows.append(['A_shape0.0_lenslet', 'random MLA', 'resolution test: single lenslet of A_shape0.0', 'hex', 'A_shape0.0_lenslet.1.ent', 1.0, 1.0, 'as the hexagonal MLAs'])
DG2 = 0.025; gx2 = np.linspace(-WX / 2 - MG, WX / 2 + MG, int(round((WX + 2 * MG) / DG2)) + 1); gy2 = np.linspace(-WY / 2 - MG, WY / 2 + MG, int(round((WY + 2 * MG) / DG2)) + 1)
write('A_shape0.0_d025', gx2, gy2, height(Hs0, S0, *np.meshgrid(gx2, gy2)), WX, WY)
rows.append(['A_shape0.0_d025', 'random MLA', 'resolution test: A_shape0.0 with grid spacing 0.025', 'random', 'A_shape0.0_d025.1.ent', 0.1, 1.0, 'as the random MLAs'])
chk.append('A_shape0.0_lenslet height %.4f, rim slope %.2f, grid 241 x 241; A_shape0.0_d025 grid %d x %d' % (f0(0.0), s0, len(gx2), len(gy2)))
# ---------------------------------------------------------------- list-placement models (make_list_models.py): one lenslet at listed positions
rows.append(['list_regular', 'random MLA', 'control: regular lattice by list placement (should equal A_shape0.0_lenslet)', 'list', 'A_shape0.0_lenslet.1.ent', 1.0, 1.0, 'open lts/bsdf_list_regular.1.lts'])
for nm, txt in (('union2_regular', 'control: two lenslets united into one element, regular lattice (should equal list_regular)'), ('A_shape0.0_union', 'control: 36 identical lenslets united into one element (should equal list_regular)'), ('A_shape1.0_union', 'lenslet shape, spread 1.0, 36 lenslets united into one element')) + tuple(('A_shape%s_union' % q, 'lenslet shape, spread %s, 36 lenslets united into one element' % q) for q in (0.1, 0.2, 0.4, 0.7)):
    rows.append([nm, 'random MLA', txt, 'list', nm + '.1.ent', 1.0, 1.0, 'open lts/bsdf_%s.1.lts' % nm])
rows.append(['zones_regular', 'random MLA', 'control: regular lattice split into two texture zones (should equal list_regular)', 'zones', 'A_shape0.0_lenslet.1.ent', 1.0, 1.0, 'open lts/bsdf_zones_regular.1.lts'])
for nm in ['C2_jitter%s_r20' % d for d in (0.05, 0.1, 0.2, 0.3)] + ['B_aspect%s' % a for a in (0.2, 0.4, 0.6)]:
    rows.append([nm + '_list', 'random MLA', 'by list placement with per-lenslet Scale / StretchZ', 'list', 'hemisphere_lenslet.1.ent', 1.0, 1.0, 'open lts/bsdf_%s.1.lts' % nm])
for d in (0.05, 0.1, 0.2, 0.3):
    rows.append(['C_jitter%s_list' % d, 'random MLA', 'lenslet position, jitter %s, by list placement' % d, 'list', 'hemisphere_lenslet.1.ent', 1.0, 1.0, 'open lts/bsdf_C_jitter%s.1.lts' % d])
with open('structures.csv', 'w', newline='') as fo:
    w = csv.writer(fo); w.writerow(['name', 'class', 'varied', 'group', 'ent_file', 'Scale', 'StretchZ', 'placement']); w.writerows(rows)
open('structures_check.txt', 'w').write('\n'.join(chk) + '\n'); print('\n'.join(chk)); print(len(rows), 'structures')
