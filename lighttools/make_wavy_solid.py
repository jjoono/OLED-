"""Wavy-surface patch for LightTools: a periodic Gaussian-correlated height field on an L x L cell, as a closed solid
(flat bottom at z = 0, bumps toward +z, cell centered at the origin).  The height field is the one used by
multipass_reset/hftrace_gen.wave_surface (L = 12, correlation length 1, seed 0), generated here with rms slope 1.0,
so that the texture parameter StretchZ equals the rms slope (0.2, 0.4, 0.7, 1.0, 1.5).
Outputs: wavy_L12_slope1.step (B-spline solid), wavy_L12_slope1.stl (mesh), wavy_L12_slope1_height.csv (grid),
         wavy_L12_modes.csv (amplitude, gx, gy, phase of every Fourier mode, for regenerating the surface elsewhere).
Run from lighttools/:  python3 make_wavy_solid.py"""
import sys, numpy as np, cadquery as cq
sys.path.insert(0, '../multipass_reset'); import hftrace_gen as G
SLOPE, NG = 1.0, 97                       # grid points per side (spacing L/96 = 0.125; shortest wavelength is 2.09)
amp, gx, gy, ph, L = G.wave_surface(SLOPE, seed=0)
def h_raw(x, y): return sum(a * np.cos(p * x + q * y + f) for a, p, q, f in zip(amp, gx, gy, ph))
xs = np.linspace(-L / 2, L / 2, NG); X, Y = np.meshgrid(xs, xs, indexing='ij'); Hr = h_raw(X, Y)
H0 = float(-Hr.min()) + 0.5                # offset: lowest point of the surface is 0.5 above the base plane
H = Hr + H0
hx = np.gradient(H, xs, axis=0); hy = np.gradient(H, xs, axis=1)
print('modes', len(amp), 'L', L, 'rms height %.4f' % Hr.std(), 'min/max h %.3f/%.3f' % (H.min(), H.max()), 'rms slope (grid) %.4f' % np.sqrt((hx**2 + hy**2).mean()), 'h0 %.4f' % H0)
print('periodic edges: max |h(x=-L/2)-h(x=L/2)| = %.2e' % max(np.abs(H[0] - H[-1]).max(), np.abs(H[:, 0] - H[:, -1]).max()))
pts = [[cq.Vector(float(X[i, j]), float(Y[i, j]), float(H[i, j])) for j in range(NG)] for i in range(NG)]
top = cq.Face.makeSplineApprox(pts, tol=1e-4, minDeg=3, maxDeg=5)
D = float(H.max()) + 2.0
prism = cq.Solid.extrudeLinear(top, cq.Vector(0, 0, -D))
box = cq.Solid.makeBox(L, L, float(H.max()) + 1.0, pnt=cq.Vector(-L / 2, -L / 2, 0))
solid = prism.intersect(box)
print('valid', solid.isValid(), 'solids', len(solid.Solids()), 'faces', len(solid.Faces()), 'volume %.4f (grid estimate %.4f)' % (solid.Volume(), np.trapezoid(np.trapezoid(H, xs, axis=1), xs)))
bb = solid.BoundingBox(); print('bbox x %.3f..%.3f y %.3f..%.3f z %.3f..%.3f' % (bb.xmin, bb.xmax, bb.ymin, bb.ymax, bb.zmin, bb.zmax))
# deviation of the B-spline top face from the analytic height at random points
rng = np.random.default_rng(1); dev = []
from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf
from OCP.BRep import BRep_Tool
from OCP.gp import gp_Pnt
surf = BRep_Tool.Surface_s(top.wrapped)
for _ in range(400):
    x, y = rng.uniform(-L / 2 + 0.05, L / 2 - 0.05, 2); z = float(h_raw(x, y) + H0)
    pr = GeomAPI_ProjectPointOnSurf(gp_Pnt(x, y, z), surf); dev.append(pr.LowerDistance())
print('surface deviation: max %.2e, rms %.2e' % (max(dev), np.sqrt(np.mean(np.square(dev)))))
cq.exporters.export(cq.Workplane(obj=solid), 'wavy_L12_slope1.step')
cq.exporters.export(cq.Workplane(obj=solid), 'wavy_L12_slope1.stl', tolerance=1e-2, angularTolerance=0.15)
np.savetxt('wavy_L12_slope1_height.csv', np.column_stack([X.ravel(), Y.ravel(), H.ravel()]), delimiter=',', header='x,y,h  (cell -6..6, base plane z = 0, rms slope 1.0)', comments='', fmt='%.6f')
np.savetxt('wavy_L12_modes.csv', np.column_stack([amp, gx, gy, ph]), delimiter=',', header='amplitude,gx,gy,phase   h(x,y) = h0 + sum amplitude*cos(gx*x + gy*y + phase),  h0 = %.6f' % H0, comments='', fmt='%.9f')
