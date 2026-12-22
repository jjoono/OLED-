"""LightTools library elements (.ent) of the wavy surface (rms slope 1.0) that span several periods in ONE freeform
surface, for the 3D-texture model wavysurface_1.lts.  Reason: with the one-period tile (wavy_L12_slope1.1.ent) placed
at a spacing of one period, light entering the texture at more than about 48 deg leaves through the vertical side
faces between neighbouring tiles (excess transmission at the exit angle 90 - asin(n cos(theta_i)) in the traced BSDF).
A single element NP x NP periods wide has no internal side faces.

Same height field, offset convention and file structure as make_wavy_ent.py (template_surfacepair_freeform.ent);
point spacing 0.2 (bicubic slope error below 0.002 for this surface, whose shortest wavelength is 2.09).
Use in wavysurface_1.lts (Scale 0.1 kept): one element only, X/Y spacing and zone size = 0.1 * NP * 12, source
1.2 x 1.2 (one period) at the centre of the element.
Run from lighttools/:  python3 make_wavy_ent_multi.py"""
import re, sys, numpy as np
sys.path.insert(0, '../multipass_reset'); import hftrace_gen as G
L, D, MARGIN, TBASE = 12.0, 0.2, 1.2, 0.5
amp, gx, gy, ph, _ = G.wave_surface(1.0, seed=0)
def h_raw(X, Y): return sum(a * np.cos(p * X + q * Y + f) for a, p, q, f in zip(amp, gx, gy, ph))
t = np.linspace(-L / 2, L / 2, 1201); h0 = -float(h_raw(*np.meshgrid(t, t)).min())          # minimum over one period
def block(g, Z):
    out = ['0 1 %d %d 0 0 %d 0 0 0' % (len(g), len(g), len(g) ** 2)]
    for j, y in enumerate(g):                                     # x is the inner loop, as in LightTools-saved files
        out.append(' '.join('%.17g %.17g %.17g' % (x, y, z) for x, z in zip(g, Z[j])))
    out.append('0 0 4 CartesianMapper 1 0 0 0 0'); return ' '.join(out) + ' \n'
for NP in (5, 7):
    W = NP * L; half = W / 2 + MARGIN; n = int(round(2 * half / D)) + 1; g = np.linspace(-half, half, n)
    X, Y = np.meshgrid(g, g); Z = h_raw(X, Y) + h0; gr = np.linspace(-1.2 * half, 1.2 * half, 5)
    tpl = open('template_surfacepair_freeform.ent').read()
    tpl = tpl.replace('@@FRONT_GRID@@\n', block(g, Z)).replace('@@REAR_GRID@@\n', block(gr, np.zeros((5, 5))))
    tpl, k1 = re.subn(r'setWidth: 2\.;', 'setWidth: %g.;' % W, tpl); tpl, k2 = re.subn(r'setHeight: 2\.;', 'setHeight: %g.;' % W, tpl)
    tpl, k3 = re.subn(r'(setApertureType: "Primitive";\s*setElementShape: )"Circular"', r'\1"Rectangular"', tpl)
    tpl, k4 = re.subn(r'(setPosition:  \{ 0\. 0\. )-0\.3(  \} ;\s*setOrientation: [^\n]*\n\s*setName: "SecondLensSurfacePrimitive")', r'\g<1>-%g\2' % TBASE, tpl)
    assert (k1, k2, k3, k4) == (3, 3, 1, 1), (k1, k2, k3, k4)
    name = 'wavy_P%d_slope1.1.ent' % NP; open(name, 'w', newline='\n').write(tpl)
    ins = (abs(X) <= W / 2) & (abs(Y) <= W / 2)                   # analytic slope of the height field at the grid points
    sx = sum(-a * p * np.sin(p * X + q * Y + f) for a, p, q, f in zip(amp, gx, gy, ph)); sy = sum(-a * q * np.sin(p * X + q * Y + f) for a, p, q, f in zip(amp, gx, gy, ph))
    print('%s: %d x %d periods, width %g, grid %d x %d (spacing %.3f), z %.4f..%.3f, rms slope %.4f' % (name, NP, NP, W, n, n, g[1] - g[0], Z.min(), Z.max(), np.sqrt((sx**2 + sy**2)[ins].mean())))
