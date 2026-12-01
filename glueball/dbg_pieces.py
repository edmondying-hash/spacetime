import glob
import numpy as np
import volume_ladder as V

files = sorted(glob.glob('runs25/*.bin'))
x, NT, plsum, LS = V.load_set(files, 'fine2')
n = x.shape[0]
NB = V.NB
bs = n // NB
Pb = [V.pieces(x[i * bs:(i + 1) * bs]) for i in range(NB)]
Mtot = sum(p[0] for p in Pb)
TM = NT // 2
Stot = [sum(Pb[k][1][t] for k in range(NB)) for t in range(TM + 1)]
Sdir = [np.einsum('nsi,nsj->ij', x[:, :NT - t], x[:, t:])
        + np.einsum('nsi,nsj->ij', x[:, NT - t:], x[:, :t]) for t in range(TM + 1)]
for t in (1, 2, 4):
    print('t=%d  |Stot-Sdir|/|Sdir| = %.3e   |Mtot - sum x| = %.3e'
          % (t, np.abs(Stot[t] - Sdir[t]).max() / np.abs(Sdir[t]).max(),
             np.abs(Mtot - x.sum(axis=0)).max()))
print('shapes: len(Stot)=%d len(Sdir)=%d  Mtot %s  x.sum %s'
      % (len(Stot), len(Sdir), Mtot.shape, x.sum(axis=0).shape))
m = Mtot / n
for t in (1, 2, 4):
    idx = (np.arange(NT) + t) % NT
    Cv = Stot[t] / (n * NT) - (m[idx].T @ m) / NT
    print('t=%d  diag C %s' % (t, np.array2string(np.diag(Cv), precision=6)))
