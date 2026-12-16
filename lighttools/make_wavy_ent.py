"""LightTools library element (.ent) of a wavy-surface tile, written in the text format of a LightTools 2023.03
"SurfacePairLens" with a freeform front surface (grid of x, y, z points) and a flat rear surface.
Template: template_surfacepair_freeform.ent (structure of a LightTools-saved freeform lens entity, origin + identity
orientation, SmoothResample "No"); only the point grids, the widths/heights, the element shape and the rear-surface
position are replaced.

Geometry: square tile of side L = 12 centered at the origin, bumps toward +z, flat base at z = -TBASE.
Height field: periodic Gaussian-correlated surface of multipass_reset/hftrace_gen.wave_surface (seed 0), rms slope 1.0,
shifted so that its minimum is 0; the texture parameter StretchZ then equals the rms slope.
The grid extends beyond the tile by the factor 1.2139 used by LightTools for its own freeform grids (periodic continuation).
Run from lighttools/:  python3 make_wavy_ent.py"""
import re, sys, numpy as np
sys.path.insert(0, '../multipass_reset'); import hftrace_gen as G
L, N, EXT, EXT_REAR, TBASE = 12.0, 141, 1.2138837776006681, 1.4566605331208018, 0.5
amp, gx, gy, ph, _ = G.wave_surface(1.0, seed=0)
def h_raw(x, y): return sum(a * np.cos(p * x + q * y + f) for a, p, q, f in zip(amp, gx, gy, ph))
def grid_block(z_of_xy, n, half):
    g = np.linspace(-half, half, n); out = ['0 1 %d %d 0 0 %d 0 0 0' % (n, n, n * n)]
    for y in g:                                   # x is the inner loop, as in LightTools-saved files
        for x in g:
            out.append('%.17g %.17g %.17g' % (x, y, z_of_xy(x, y)))
    out.append('0 0 4 CartesianMapper 1 0 0 0 0')
    return ' '.join(out) + ' \n'
def write(path, z_of_xy):
    t = open('template_surfacepair_freeform.ent').read()
    t = t.replace('@@FRONT_GRID@@\n', grid_block(z_of_xy, N, EXT * L / 2)).replace('@@REAR_GRID@@\n', grid_block(lambda x, y: 0.0, 5, EXT_REAR * L / 2))
    t, k1 = re.subn(r'setWidth: 2\.;', 'setWidth: %g.;' % L, t); t, k2 = re.subn(r'setHeight: 2\.;', 'setHeight: %g.;' % L, t)
    t, k3 = re.subn(r'(setApertureType: "Primitive";\s*setElementShape: )"Circular"', r'\1"Rectangular"', t)
    t, k4 = re.subn(r'(setPosition:  \{ 0\. 0\. )-0\.3(  \} ;\s*setOrientation: [^\n]*\n\s*setName: "SecondLensSurfacePrimitive")', r'\g<1>-%g\2' % TBASE, t)
    assert (k1, k2, k3, k4) == (3, 3, 1, 1), (k1, k2, k3, k4)
    open(path, 'w', newline='\n').write(t)
g = np.linspace(-EXT * L / 2, EXT * L / 2, N); X, Y = np.meshgrid(g, g); H = h_raw(X, Y); h0 = -float(H.min())
inside = (abs(X) <= L / 2) & (abs(Y) <= L / 2); hx = np.gradient(H, g, axis=1); hy = np.gradient(H, g, axis=0)
print('grid %d x %d, spacing %.4f, z range 0..%.3f, rms slope inside tile %.4f, offset h0 %.4f' % (N, N, g[1] - g[0], H.max() + h0, np.sqrt((hx**2 + hy**2)[inside].mean()), h0))
write('wavy_L12_slope1.1.ent', lambda x, y: float(h_raw(x, y) + h0))
write('flat_L12_test.1.ent', lambda x, y: 0.5)
