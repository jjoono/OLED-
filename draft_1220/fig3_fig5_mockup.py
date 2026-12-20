"""Mock-ups of the label changes needed in Fig. 3 and Fig. 5: the figures of the manuscript with the wrong or
provisional labels covered and rewritten (changed places are framed in red). Only labels change, no data.
Run from draft_1220/:  python3 fig3_fig5_mockup.py"""
import zipfile, io, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'], 'mathtext.fontset': 'custom', 'mathtext.it': 'Liberation Sans:italic', 'mathtext.rm': 'Liberation Sans'})
Z = zipfile.ZipFile('Manuscript_v4_endnote_fmt5.docx')
def base(n):
    im = Image.open(io.BytesIO(Z.read('word/media/image%d.tiff' % n))).convert('RGBA'); bg = Image.new('RGBA', im.size, 'white'); bg.alpha_composite(im); im = bg.convert('RGB')
    W, H = im.size; fig = plt.figure(figsize=(W / 220, H / 220)); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(np.asarray(im), extent=[0, W, H, 0], interpolation='lanczos'); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off'); return fig, ax
def patch(ax, x0, y0, x1, y1, text, tx=None, ty=None, rot=0, fs=9, frame=True, **kw):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc='white', ec='#e00000' if frame else 'none', lw=0.8, zorder=5))
    ax.text((x0 + x1) / 2 if tx is None else tx, (y0 + y1) / 2 if ty is None else ty, text, rotation=rot, ha=kw.pop('ha', 'center'), va='center', fontsize=fs, zorder=6, **kw)
# ---- Fig. 3
fig, ax = base(3)
patch(ax, 150, 395, 400, 428, r'$\eta_{\mathrm{sta}}$, full series', fs=8.5)
patch(ax, 22, 95, 60, 345, r'$\eta_{\mathrm{sta}}$, reduced model', rot=90, fs=7.5)
fig.savefig('Fig3_mockup_labels.png', dpi=220); plt.close(fig)
# ---- Fig. 5
fig, ax = base(5)
patch(ax, 1008, 62, 1365, 92, 'Mixing at the escape interface or none', fs=6.6, ha='left', tx=1013)
patch(ax, 758, 690, 795, 1125, 'Gain over hemisph. MLA (pp)', rot=90, fs=9)
fig.savefig('Fig5_mockup_labels.png', dpi=220); plt.close(fig)
