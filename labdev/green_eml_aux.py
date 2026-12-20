"""Green devices with the auxiliary reflector: B3PyMPM thicker than the target by a common factor in the ETL and in
the B3PyMPM half of the co-host EML (TCTA:B3PyMPM 1:1, target 25 nm), TAPC 105 nm. EML = 12.5 + 12.5 * ETL/42, dipoles
at the centre of the EML, EML optical constants unchanged. Quick layout ray tracing (no goniometer geometry) and,
with 'gonio', the goniometer-averaged run. Run from labdev/:  python3 green_eml_aux.py [gonio ETL]"""
import sys, json, numpy as np, green_joint_fit as GJ
SRC = open('green_joint_fit.py').read(); a = SRC.index('def stacks'); b = SRC.index('def run')
def make(eml):
    code = SRC[a:b].replace('def stacks(etl, htl)', 'def stacks_eml(etl, htl)').replace('eml, 25.0, Z0', 'eml, %r, %r' % (eml, eml / 2))
    assert code.count('%r, %r' % (eml, eml / 2)) == 3; ns = dict(GJ.__dict__); exec(code, ns); return ns['stacks_eml']
EML = lambda etl: 12.5 + 12.5 * etl / 42.0
if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'gonio':
    etl = float(sys.argv[2]); GJ.stacks = make(EML(etl)); sys.argv = ['gonio_az_aux.py', 'green:%g:105' % etl, 'gonio_az_aux_green%g_eml.json' % etl, '1', '0.9']
    exec(open('gonio_az_aux.py').read())
elif __name__ == '__main__':
    import green_thickness_aux as GT
    from multiprocessing import Pool
    print('ETL EML | bare rms  F(bare hemi free) | rms hemi free | [measured F 1.016 0.710 0.865]')
    for etl, eml in ((60., 25.0), (55., EML(55.)), (60., EML(60.)), (65., EML(65.))):
        GJ.stacks = make(eml); r = GT.run((etl, 105.0))
        rb = np.sqrt(np.mean((np.array(r['bare']['rel']) - GT.MB) ** 2)); rm = [np.sqrt(np.mean((np.array(r[k]['rel'][:7]) - GT.MM[k]) ** 2)) for k in GT.MM]
        print('%3.0f %4.1f | %.3f  %.3f %.3f %.3f | %.3f %.3f' % (etl, eml, rb, r['bare']['F'], r['hemisphere']['F'], r['freeform']['F'], rm[0], rm[1]), flush=True)
