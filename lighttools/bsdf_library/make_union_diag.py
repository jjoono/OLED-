"""Small test elements to find out why LightTools rejects the union of 36 lenslets with different profiles
("invalid solid FreeformEntity", A_shape0.1_union) while it accepts 36 identical lenslets. Each file is loaded by hand
as the texture element; only whether it loads matters. Run from lighttools/bsdf_library/: python3 make_union_diag.py"""
import re, numpy as np
code = open("make_list_models.py").read()
exec(code[:code.index("# control for several zones on one face")].replace("model('", "(lambda *a, **k: None)('").replace("model_zones('", "(lambda *a, **k: None)('"))
exec(code[code.index("def union_ent"):code.index("def origins")]); exec(code[code.index("gu = np.linspace"):code.index("H00 = JOB")])
H00 = JOB['A_shape0.0'][0][0]; Hs, S = JOB['A_shape0.1']; ha, hb = Hs[int(S[0, 0, 3])], Hs[int(S[1, 0, 3])]
g1 = lambda h: lens_grid(h, fix=True)
write('diagA_single_0.1', gu, gu, g1(ha), tbase=1.05)                                                    # one lenslet of A_shape0.1
union_ent('diagB_same_deep', [(0.0, 0.0, lens_grid(H00)), (2.0, 0.0, lens_grid(H00))], gu, tbase=1.05)   # identical lenslets, rear plane -1.05
union_ent('diagC_diff_deep', [(0.0, 0.0, g1(ha)), (2.0, 0.0, g1(hb))], gu, tbase=1.05)                   # different lenslets, touching, -1.05
union_ent('diagD_diff_shallow', [(0.0, 0.0, g1(ha)), (2.0, 0.0, g1(hb))], gu, tbase=0.3)                 # the same with the rear plane at -0.3
union_ent('diagE_diff_gap', [(0.0, 0.0, g1(ha)), (2.02, 0.0, g1(hb))], gu, tbase=1.05)                   # different lenslets, not touching
union_ent('diagF_diff_raw', [(0.0, 0.0, lens_grid(ha)), (2.0, 0.0, lens_grid(hb))], gu, tbase=0.3)       # different lenslets, raw profiles, -0.3
