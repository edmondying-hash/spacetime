import glob
import numpy as np
import volume_ladder as V

files = sorted(glob.glob('runs25/*.bin'))
for nf in (1, 2, 3):
    x, NT, plsum, LS = V.load_set(files[:nf], 'fine2')
    n = x.shape[0]
    print('\nfiles[:%d] n=%d  x range [%.4f, %.4f]  any nan %s'
          % (nf, n, x.min(), x.max(), np.isnan(x).any()))
    TM = NT // 2
    M = x.sum(axis=0)
    S = [np.einsum('nsi,nsj->ij', x[:, :NT - t], x[:, t:])
         + np.einsum('nsi,nsj->ij', x[:, NT - t:], x[:, :t]) for t in range(TM + 1)]
    m = M / n
    for t in (1, 2, 4):
        idx = (np.arange(NT) + t) % NT
        C = S[t] / (n * NT) - (m[idx].T @ m) / NT
        ev = V.gevp_eig(C, (S[1] / (n * NT) - (m[(np.arange(NT) + 1) % NT].T @ m) / NT))
        print('  t=%d gevp eigs %s' % (t, np.array2string(ev, precision=5)))
