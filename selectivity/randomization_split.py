"""Why randomizing the lenslet shape hardly changes eta_sta: split of the change into a mixing part and a B_T part.

For the random MLAs with shape spread s (A_shape series), the reduced model is evaluated (i) with B_T of the periodic
array (s = 0) and the mixing number of the randomized array ("mixing only"), and (ii) with B_T of the randomized array
and the mixing number of the periodic array ("B_T only").  Prints the changes of eta_sta in pp relative to s = 0."""
import numpy as np, sel, mixing
DV = np.load('data/devices.npz'); W1 = sel.WL.reshape(90, 2).sum(1); wn = W1 / W1.sum()
NAMES = ['A_shape0.0', 'A_shape0.1', 'A_shape0.2', 'A_shape0.4', 'A_shape0.7', 'A_shape1.0']; S = {}
for nm in NAMES:
    z = np.load(f'../multipass_reset/random_sweep/{nm}.npz'); BR = z['BR'].T; S[nm] = (z['BT'].sum(1), BR, mixing.lam2_cut(BR))
for dev, i, lam in (('Al', 75, 550), ('Ag', 75, 550), ('LL15', 75, 550), ('Al', 50, 500)):
    P = DV[f'{dev}_P'][i].reshape(90, 2).sum(1); R = DV[f'{dev}_R'][i].reshape(90, 2).mean(1); p0, BR0, l0 = S[NAMES[0]]
    full = lambda pT, BR: float(pT @ np.linalg.solve(np.eye(90) - R[:, None] * BR, P)); base = mixing.reduced(p0, W1, R, P, 1 - l0)
    print(f'{dev}, {lam} nm')
    for nm in NAMES:
        pT, BR, l = S[nm]; p = pT @ wn; pm = p - ((pT - p) ** 2 @ wn) / (1 - p)
        print(f"  {nm:11s} N_mix {1/(1-l):4.1f}  p {p:.3f}  p_mix {pm:.3f} | mixing only {100*(mixing.reduced(p0, W1, R, P, 1-l)-base):+.2f}"
              f"  B_T only {100*(mixing.reduced(pT, W1, R, P, 1-l0)-base):+.2f}  full series {100*(full(pT, BR)-full(p0, BR0)):+.2f} pp")
