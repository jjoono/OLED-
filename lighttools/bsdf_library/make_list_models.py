"""LightTools models (.lts) of random MLAs built from ONE lenslet element placed at listed positions (texture placement
"List"), instead of the supercell height grid: the grid rounds the creases between lenslets and gave N_mix 4.6 for
A_shape0.0 where the single-lenslet element and the Python tracing both give 7.0.

Template: lts_template/hex_list_template.lts, the author's hexagonal BSDF model saved with the placement switched to
"List" (ZoneTextureListPlacement: two arrays X, Y in chunks of 200 values). Replaced: the two position arrays and their
sizes, and the size of the rectangular source (several supercells, so that the 36 lenslets are sampled evenly).
Scale and StretchZ can also be given per lenslet (texture parameters of the type "List", one value per list entry;
template lts_template/hex_list_param_template.lts), which covers the radius spread and the height spread. Lenslets with
different profiles (shape spread) cannot be built this way. Lens centres use the coordinates of the Python tracing
(multipass_reset/hftrace_gen._surf_lens): (i A + j A/2 + jx, j A sqrt(3)/2 + jy), A = 2, site (i mod 6, j mod 6).

Output: lts/bsdf_<name>.1.lts and ent/hemisphere_lenslet.1.ent. Run from lighttools/bsdf_library/: python3 make_list_models.py"""
import re, numpy as np
src = open('make_library_ents.py').read()
exec(src[:src.index('# ---------------------------------------------------------------- hexagonal MLAs')])       # imports, block(), write()
exec(src[src.index('# ---------------------------------------------------------------- random MLAs'):src.index('WX, WY, DG, MG')])   # jobs (same random sequence)
JOB = {n: (Hs, S) for n, Hs, S, _ in jobs}
LTS = open('lts_template/hex_list_template.lts').read().split('\n')
LTSP = open('lts_template/hex_list_param_template.lts').read().split('\n')    # the same model saved with Scale and StretchZ of the type 'List'
ZX, ZY = 346.4101615137755 / 2, 100.0                                 # half size of the texture zone in the template

def lt(v):
    s = '%.10g' % v
    return s if ('.' in s or 'e' in s) else s + '.'

def centres(S, margin):
    out = []
    for jj in range(-80, 81):
        for ii in range(-140, 141):
            jx, jy, rad, _ = S[ii % K, jj % K]; x = ii * A + jj * A / 2 + jx; y = jj * A * SQ3 / 2 + jy
            if abs(x) <= ZX - margin and abs(y) <= ZY - margin: out.append((x, y, ii % K, jj % K))
    out = np.array(out); return out[:, :2], out[:, 2].astype(int), out[:, 3].astype(int)

def model(name, P, src_w, src_h, scale=None, stretch=None):
    """scale, stretch: per-lenslet Scale and StretchZ in list order (texture parameters of the type 'List'); None = constant 1."""
    par = scale is not None or stretch is not None
    L = list(LTSP if par else LTS); n = len(P)
    i0 = next(i for i, l in enumerate(L) if 'ZoneTextureListPlacement create' in l); i1 = next(i for i, l in enumerate(L) if 'setPlacement: $ZoneTextureListPlacement_0' in l)
    blk = L[i0:i1 + 1]; old = int(re.search(r'setNumCells: (\d+);', '\n'.join(blk)).group(1))
    a = [i for i, l in enumerate(blk) if l.strip().startswith('setArrCol:')]; cut = next(k for k in range(1, len(a)) if a[k] != a[k - 1] + 1)
    xs, ys = (a[0], a[cut - 1]), (a[cut], a[-1])
    def chunks(v): return ['\tsetArrCol:  { ' + ' '.join(lt(t) for t in v[k:k + 200]) + '  } ;' for k in range(0, len(v), 200)]
    new = blk[:xs[0]] + chunks(P[:, 0]) + blk[xs[1] + 1:ys[0]] + chunks(P[:, 1]) + blk[ys[1] + 1:]
    new = [l.replace('setNumCells: %d;' % old, 'setNumCells: %d;' % n).replace('setYDim: %d;' % old, 'setYDim: %d;' % n).replace('setDim: %d;' % old, 'setDim: %d;' % n) for l in new]
    L[i0:i1 + 1] = new
    if par:                                                          # one "setNextValue" line per lenslet, in list order
        for pname, v in (('Scale', scale), ('StretchZ', stretch)):
            v = np.ones(n) if v is None else np.asarray(v, float); assert len(v) == n
            j0 = next(i for i, l in enumerate(L) if 'setParameterName: "%s";' % pname in l and 'ZoneTextureListParameter' in ''.join(L[i - 4:i]))
            j1 = next(i for i in range(j0, len(L)) if 'set%sParameter: $ZoneTextureListParameter' % pname in L[i])
            ind = L[j0][:len(L[j0]) - len(L[j0].lstrip())]; assert all('setNextValue' in l for l in L[j0 + 1:j1])
            L[j0 + 1:j1] = [ind + 'setNextValue: %s;' % lt(t) for t in v]
    t = '\n'.join(L)
    assert t.count('setDim: %d;' % n) == 2 and t.count('setNumCells: %d;' % n) == 1 and (not par or t.count('setNextValue:') == 2 * n)
    t, k1 = re.subn(r'restoreRectWidth: [^;]+;', 'restoreRectWidth: %s;' % lt(src_w), t); t, k2 = re.subn(r'restoreRectHeight: [^;]+;', 'restoreRectHeight: %s;' % lt(src_h), t); assert (k1, k2) == (1, 1)
    open('lts/bsdf_%s.1.lts' % name, 'w', newline='\n').write(t)
    d = np.sqrt(((P[:, None, :] - P[None, :400, :]) ** 2).sum(2)); d[d == 0] = 9
    print('%-22s %5d lenslets, nearest-neighbour distance min %.3f, Scale %s, StretchZ %s' % (name, n, d.min(), 'constant' if scale is None else '%.3f..%.3f' % (min(scale), max(scale)), 'constant' if stretch is None else '%.3f..%.3f' % (min(stretch), max(stretch))))

def model_zones(name, zones, src_w, src_h):
    """Several texture zones on the same face, each with its own list of positions (and, later, its own lenslet element).
    The zone block of the one-zone template is repeated; the handles assigned inside it get new numbers and the entity,
    primitive and zone names a suffix, as in a model saved by LightTools with two zones (multi_texture_test.lts)."""
    L = list(LTS)
    z0 = next(i for i, l in enumerate(L) if '$ORAPropertyZoneObj create' in l and 'VariableSpacedTexture create' in L[i + 2]); z1 = next(i for i, l in enumerate(L) if 'addPropertyZone:' in l)
    blk = L[z0:z1 + 1]; handles = sorted(set(re.findall(r'-> (\$\w+_\d+)', '\n'.join(blk))), key=len, reverse=True); out = []
    for k, P in enumerate(zones):
        b = list(blk); n = len(P)
        i0 = next(i for i, l in enumerate(b) if 'ZoneTextureListPlacement create' in l); i1 = next(i for i, l in enumerate(b) if 'setPlacement: $ZoneTextureListPlacement_0' in l)
        sub = b[i0:i1 + 1]; old = int(re.search(r'setNumCells: (\d+);', '\n'.join(sub)).group(1))
        a = [i for i, l in enumerate(sub) if l.strip().startswith('setArrCol:')]; cut = next(q for q in range(1, len(a)) if a[q] != a[q - 1] + 1)
        ch = lambda v: ['\tsetArrCol:  { ' + ' '.join(lt(t) for t in v[q:q + 200]) + '  } ;' for q in range(0, len(v), 200)]
        sub = sub[:a[0]] + ch(P[:, 0]) + sub[a[cut - 1] + 1:a[cut]] + ch(P[:, 1]) + sub[a[-1] + 1:]
        b[i0:i1 + 1] = [l.replace('setNumCells: %d;' % old, 'setNumCells: %d;' % n).replace('setYDim: %d;' % old, 'setYDim: %d;' % n).replace('setDim: %d;' % old, 'setDim: %d;' % n) for l in sub]
        if k:
            t = '\n'.join(b)
            for h in handles:
                base, num = h.rsplit('_', 1); t = re.sub(re.escape(h) + r'(?!\d)', '%s_%d' % (base, 1000 * k + int(num)), t)
            t = t.replace('setName: "FreeformEntity";', 'setName: "FreeformEntity_%d";' % k).replace('setName: "LensElementPrimitive_1";', 'setName: "LensElementPrimitive_%d";' % (k + 1)).replace('setName: "Texture";', 'setName: "Texture_%d";' % k)
            b = t.split('\n')
        out += b
    L[z0:z1 + 1] = out; t = '\n'.join(L)
    t, k1 = re.subn(r'restoreRectWidth: [^;]+;', 'restoreRectWidth: %s;' % lt(src_w), t); t, k2 = re.subn(r'restoreRectHeight: [^;]+;', 'restoreRectHeight: %s;' % lt(src_h), t); assert (k1, k2) == (1, 1)
    assert t.count('addPropertyZone:') == len(zones) and len(set(re.findall(r'create -> (\$\w+_\d+)', t))) == len(re.findall(r'create -> (\$\w+_\d+)', t))
    open('lts/bsdf_%s.1.lts' % name, 'w', newline='\n').write(t); print('%-22s %d zones with %s lenslets' % (name, len(zones), [len(P) for P in zones]))

# exact hemisphere used by the position-jitter structures; the outer 1 % of the radius is a straight segment to the rim
g = np.linspace(-1.2138837776006681, 1.2138837776006681, 241); X, Y = np.meshgrid(g, g); RR = np.hypot(X, Y); r0 = 0.99; h0 = np.sqrt(1 - r0 ** 2); sl = h0 / (1 - r0)
Z = np.where(RR <= r0, np.sqrt(np.clip(1 - RR ** 2, 0, None)), np.where(RR <= 1, h0 * (1 - RR) / (1 - r0), -0.25 * np.tanh(sl * (RR - 1) / 0.25)))
write('hemisphere_lenslet', g, g, Z)
SRC = (2 * K * A * SQ3, 3 * K * A)                                   # source: width (zone Y direction) 41.57 = two supercell periods, height (zone X direction) 36 = three periods
model('list_regular', centres(np.zeros((K, K, 4)) + [0, 0, 1, 0], 1.0)[0], *SRC)        # control: regular lattice, to be run with A_shape0.0_lenslet
for d in (0.05, 0.1, 0.2, 0.3):
    model('C_jitter%s' % d, centres(JOB['C_jitter%s' % d][1], 1.0 + 2 * d + 0.05)[0], *SRC)
    S = JOB['C2_jitter%s_r20' % d][1]; P, si, sj = centres(S, 1.2 + 2 * d + 0.05)        # radius spread: Scale = lenslet radius (the height scales with it)
    model('C2_jitter%s_r20' % d, P, *SRC, scale=S[si, sj, 2])
for a in (0.2, 0.4, 0.6):                                                               # height spread: StretchZ = lenslet height / radius
    Hs, S = JOB['B_aspect%s' % a]; P, si, sj = centres(S, 1.0)
    model('B_aspect%s' % a, P, *SRC, stretch=Hs[S[si, sj, 3].astype(int), 0])
# control for several zones on one face: the regular lattice split by rows into two zones with the same lenslet; must equal list_regular
P, si, sj = centres(np.zeros((K, K, 4)) + [0, 0, 1, 0], 1.0)
model_zones('zones_regular', [P[sj % 2 == 0], P[sj % 2 == 1]], *SRC)

# ---------------------------------------------------------------- several lenslets united into ONE library element (2026-12-31)
# Two texture zones on one face are not traced together (control zones_regular: p 0.30 instead of 0.42), so lenslets with
# different profiles are put into one element instead: a CSG union of lenslet primitives, in the form LightTools saves
# when two lenslets are united and stored as a library element (ORACSGUnionOperatorObj with setLeftChild / setRightChild).
# The element holds one cell (2 lenslets) or one supercell (36 lenslets); the list placement gives the cell origins.
def union_ent(name, items, g, tbase=1.05):
    """items: (x, y, Z) per lenslet, Z = height grid on g x g (circular aperture of radius 1)."""
    prim = []
    for k, (x, y, Z) in enumerate(items):
        write('_tmp', g, g, Z, tbase=tbase); a = open('ent/_tmp.1.ent').read().split('\n')   # rear plane at z = -1.05: with steep lenslet walls the interpolated surface
                                                                                          # undershoots and crossed the plane at -0.3 (invalid solid, A_shape1.0)
        i0 = next(i for i, l in enumerate(a) if 'CSGLensElementPrimitive create' in l); i1 = next(i for i, l in enumerate(a) if 'restoreRootNode' in l)
        b = '\n'.join(a[i0:i1]); hs = sorted(set(re.findall(r'-> (\$\w+_\d+)', b)), key=len, reverse=True)
        for h in hs:
            base, num = h.rsplit('_', 1); b = re.sub(re.escape(h) + r'(?!\d)', '%s_%d' % (base, 10 * k + int(num)), b)
        b = b.replace('setPosition:  { 0. 0. 0.  } ;', 'setPosition:  { %s %s 0.  } ;' % (lt(x), lt(y)), 1).replace('setName: "LensElementPrimitive_1";', 'setName: "LensElementPrimitive_%d";' % (k + 1))
        if k: b = re.sub(r'setSurfaceName: "(\w+)";', r'setSurfaceName: "\g<1>_%d";' % k, b)       # as LightTools names the faces of the further lenslets
        prim.append((b.split('\n'), '$CSGLensElementPrimitive_%d' % (10 * k))); head, tail = a[:i0], a[i1 + 1:]
    cnt = [0]
    def node(lst):                                                    # balanced binary tree of unions
        if len(lst) == 1: return lst[0]
        h = '$ORACSGUnionOperatorObj_%d' % cnt[0]; cnt[0] += 1; m = len(lst) // 2
        (bl, hl), (br, hr) = node(lst[:m]), node(lst[m:])
        return ['$ORACSGUnionOperatorObj create -> %s' % h, '{'] + bl + ['} setLeftChild: %s;' % hl] + br + ['} setRightChild: %s;' % hr], h
    body, h = node(prim); import os; os.remove('ent/_tmp.1.ent')
    open('ent/%s.1.ent' % name, 'w', newline='\n').write('\n'.join(head + body + ['} restoreRootNode: %s;' % h] + tail))
    print('%-22s %d lenslets in one element, %d unions, %.1f MB' % (name, len(items), cnt[0], os.path.getsize('ent/%s.1.ent' % name) / 1e6))

def origins(vx, vy, ext_x, ext_y):
    out = [(a * vx[0] + b * vy[0], a * vx[1] + b * vy[1]) for b in range(-60, 61) for a in range(-200, 201)]
    return np.array([(x, y) for x, y in out if -ZX + 1 <= x and x + ext_x <= ZX - 1 and -ZY + 1 <= y and y + ext_y <= ZY - 1])

gu = np.linspace(-1.2138837776006681, 1.2138837776006681, 141); XU, YU = np.meshgrid(gu, gu); RU = np.hypot(XU, YU)
def lens_grid(h, fix=False):
    """h: profile table on r (height / radius); smooth continuation outside the aperture.
    fix (shape-spread lenslets; LightTools crashed on loading A_shape1.0 built from the raw tables): (1) the profile is
    smoothed over 0.012 of the radius, so that the near-vertical walls (slope up to 58) span more than one grid cell and
    the interpolated surface does not undershoot; (2) the height is kept above 0.01 (1 - rho^2), so that the lenslet
    surface nowhere lies in the base plane (seven profiles of A_shape1.0 are zero over part of the radius)."""
    if fix:
        from scipy.ndimage import gaussian_filter1d
        e = np.concatenate([h[:0:-1], h, -h[-2::-1]]); h = gaussian_filter1d(e, 0.012 / (r[1] - r[0]), mode='nearest')[len(h) - 1:2 * len(h) - 1]   # even at the centre, odd at the rim
        h = np.maximum(h, 0.01 * (1 - r ** 2))
    sl = abs(float((h[-1] - h[-9]) / (r[-1] - r[-9]))); return np.where(RU <= 1, np.interp(np.clip(RU, 0, 1), r, h), -0.25 * np.tanh(sl * (RU - 1) / 0.25))
H00 = JOB['A_shape0.0'][0][0]
union_ent('union2_regular', [(0.0, 0.0, lens_grid(H00)), (1.0, SQ3, lens_grid(H00))], gu)                     # control 1: the form LightTools saved
model('union2_regular', origins((2.0, 0.0), (0.0, 2 * SQ3), 1.0 + 1, SQ3 + 1), *SRC)
site = [(i, j) for j in range(K) for i in range(K)]; VX, VY = (K * A, 0.0), (K * A / 2, K * A * SQ3 / 2); EXT = ((K - 1) * A + (K - 1) * A / 2 + 1, (K - 1) * A * SQ3 / 2 + 1)
for nm in ('A_shape0.0', 'A_shape0.1', 'A_shape0.2', 'A_shape0.4', 'A_shape0.7', 'A_shape1.0'):                                # control 2 (36 identical lenslets, nested unions) and the first real structure
    Hs, S = JOB[nm]
    union_ent(nm + '_union', [(i * A + j * A / 2, j * A * SQ3 / 2, lens_grid(Hs[int(S[i, j, 3])], fix=nm != 'A_shape0.0')) for i, j in site], gu)
    model(nm + '_union', origins(VX, VY, *EXT), *SRC)
