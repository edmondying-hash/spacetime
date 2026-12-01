import glob
import numpy as np
import volume_ladder as V

files = sorted(glob.glob('runs25/*.bin'))
print('files', files)
x, NT, plsum, LS = V.load_set(files, 'fine2')
n = x.shape[0]
print('n', n, 'NT', NT, 'Ls', LS, 'plaq', plsum / n)
NB = V.NB
bs = n // NB
Pb = [V.pieces(x[i * bs:(i + 1) * bs]) for i in range(NB)]
Mtot = sum(p[0] for p in Pb)
TM = NT // 2
Stot = [sum(Pb[k][1][t] for k in range(NB)) for t in range(TM + 1)]
print('len(Stot)', len(Stot), 'len(Pb[k][1])', len(Pb[0][1]))
lam, lam1 = V.lams(Mtot, Stot, n, NT, two=True)
print('lam  ', np.array2string(lam[:8], precision=4))
print('lam1 ', np.array2string(lam1[:8], precision=4))
