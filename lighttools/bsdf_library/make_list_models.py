"""LightTools models (.lts) of random MLAs built from ONE lenslet element placed at listed positions (texture placement
"List"), instead of the supercell height grid: the grid rounds the creases between lenslets and gave N_mix 4.6 for
A_shape0.0 where the single-lenslet element and the Python tracing both give 7.0.

Template: lts_template/hex_list_template.lts, the author's hexagonal BSDF model saved with the placement switched to
"List" (ZoneTextureListPlacement: two arrays X, Y in chunks of 200 values). Replaced: the two position arrays and their
sizes, and the size of the rectangular source (several supercells, so that the 36 lenslets are sampled evenly).
The list holds positions only; Scale and StretchZ stay texture-wide constants, so only structures whose lenslets are
identical can be built this way (position jitter). Lens centres use the coordinates of the Python tracing
(multipass_reset/hftrace_gen._surf_lens): (i A + j A/2 + jx, j A sqrt(3)/2 + jy), A = 2, site (i mod 6, j mod 6).

Output: lts/bsdf_<name>.1.lts and ent/hemisphere_lenslet.1.ent. Run from lighttools/bsdf_library/: python3 make_list_models.py"""
import re, numpy as np
src = open('make_library_ents.py').read()
exec(src[:src.index('# ---------------------------------------------------------------- hexagonal MLAs')])       # imports, block(), write()
exec(src[src.index('# ---------------------------------------------------------------- random MLAs'):src.index('WX, WY, DG, MG')])   # jobs (same random sequence)
JOB = {n: (Hs, S) for n, Hs, S, _ in jobs}
LTS = open('lts_template/hex_list_template.lts').read().split('\n')
ZX, ZY = 346.4101615137755 / 2, 100.0                                 # half size of the texture zone in the template

def lt(v):
    s = '%.10g' % v
    return s if ('.' in s or 'e' in s) else s + '.'

def centres(S, margin):
    out = []
    for jj in range(-80, 81):
        for ii in range(-140, 141):
            jx, jy, rad, _ = S[ii % K, jj % K]; x = ii * A + jj * A / 2 + jx; y = jj * A * SQ3 / 2 + jy
            if abs(x) <= ZX - margin and abs(y) <= ZY - margin: out.append((x, y))
    return np.array(out)

def model(name, P, src_w, src_h):
    L = list(LTS); n = len(P)
    i0 = next(i for i, l in enumerate(L) if 'ZoneTextureListPlacement create' in l); i1 = next(i for i, l in enumerate(L) if 'setPlacement: $ZoneTextureListPlacement_0' in l)
    blk = L[i0:i1 + 1]; old = int(re.search(r'setNumCells: (\d+);', '\n'.join(blk)).group(1))
    a = [i for i, l in enumerate(blk) if l.strip().startswith('setArrCol:')]; cut = next(k for k in range(1, len(a)) if a[k] != a[k - 1] + 1)
    xs, ys = (a[0], a[cut - 1]), (a[cut], a[-1])
    def chunks(v): return ['\tsetArrCol:  { ' + ' '.join(lt(t) for t in v[k:k + 200]) + '  } ;' for k in range(0, len(v), 200)]
    new = blk[:xs[0]] + chunks(P[:, 0]) + blk[xs[1] + 1:ys[0]] + chunks(P[:, 1]) + blk[ys[1] + 1:]
    new = [l.replace('setNumCells: %d;' % old, 'setNumCells: %d;' % n).replace('setYDim: %d;' % old, 'setYDim: %d;' % n).replace('setDim: %d;' % old, 'setDim: %d;' % n) for l in new]
    L[i0:i1 + 1] = new; t = '\n'.join(L)
    assert t.count('setDim: %d;' % n) == 2 and t.count('setNumCells: %d;' % n) == 1
    t, k1 = re.subn(r'restoreRectWidth: [^;]+;', 'restoreRectWidth: %s;' % lt(src_w), t); t, k2 = re.subn(r'restoreRectHeight: [^;]+;', 'restoreRectHeight: %s;' % lt(src_h), t); assert (k1, k2) == (1, 1)
    open('lts/bsdf_%s.1.lts' % name, 'w', newline='\n').write(t)
    d = np.sqrt(((P[:, None, :] - P[None, :400, :]) ** 2).sum(2)); d[d == 0] = 9; print('%-22s %5d lenslets, nearest-neighbour distance min %.3f (2 = touching), source %g x %g' % (name, n, d.min(), src_w, src_h))

# exact hemisphere used by the position-jitter structures; the outer 1 % of the radius is a straight segment to the rim
g = np.linspace(-1.2138837776006681, 1.2138837776006681, 241); X, Y = np.meshgrid(g, g); RR = np.hypot(X, Y); r0 = 0.99; h0 = np.sqrt(1 - r0 ** 2); sl = h0 / (1 - r0)
Z = np.where(RR <= r0, np.sqrt(np.clip(1 - RR ** 2, 0, None)), np.where(RR <= 1, h0 * (1 - RR) / (1 - r0), -0.25 * np.tanh(sl * (RR - 1) / 0.25)))
write('hemisphere_lenslet', g, g, Z)
SRC = (2 * K * A * SQ3, 3 * K * A)                                   # source: width (zone Y direction) 41.57 = two supercell periods, height (zone X direction) 36 = three periods
model('list_regular', centres(np.zeros((K, K, 4)) + [0, 0, 1, 0], 1.0), *SRC)           # control: regular lattice, to be run with A_shape0.0_lenslet
for d in (0.05, 0.1, 0.2, 0.3):
    model('C_jitter%s' % d, centres(JOB['C_jitter%s' % d][1], 1.0 + 2 * d + 0.05), *SRC)
