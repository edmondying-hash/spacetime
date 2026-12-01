import glob
import struct
import numpy as np


def load(fn):
    f = open(fn, 'rb')
    magic, ncfg, NT, NOPS, LS, LT, NW, NLS = struct.unpack('8i', f.read(32))
    f.read(8)
    nft = struct.unpack('i', f.read(4))[0]
    f.read(8 * nft)
    f.read(16)
    rec = 1 + NT * NOPS + NW * NW * NLS + nft
    b = f.read()
    b = b[: len(b) // 8 * 8]
    r = np.frombuffer(b, dtype=np.float64)[: (len(b) // 8) // rec * rec].reshape(-1, rec)
    return r[:, 1:1 + NT * NOPS].reshape(-1, NT, NOPS), NT


for tag, pat in [('L=12', 'runs23/*.bin'), ('L=16', 'runs20/*.bin'), ('L=24', 'runs25/*.bin')]:
    o, NT = load(sorted(glob.glob(pat))[0])
    x = np.ascontiguousarray(o[:, :, [16, 17]])
    n = x.shape[0]
    m = x.sum(axis=0) / n
    A = x.mean(axis=1)                    # per-config time average, (n,2)
    K = (A.T @ A) / n - np.outer(A.mean(axis=0), A.mean(axis=0))
    t = 2
    C = (np.einsum('nsi,nsj->ij', x[:, :NT - t], x[:, t:])
         + np.einsum('nsi,nsj->ij', x[:, NT - t:], x[:, :t])) / (n * NT)
    idx = (np.arange(NT) + t) % NT
    C = C - (m[idx].T @ m) / NT
    print('%-5s n=%-7d NT=%d  C(2) top eig %.3e   Var(A) eig %s   ratio %.2f'
          % (tag, n, NT, np.linalg.eigvalsh(0.5 * (C + C.T))[-1],
             np.array2string(np.linalg.eigvalsh(0.5 * (K + K.T)), precision=2),
             np.linalg.eigvalsh(0.5 * (K + K.T))[-1] / np.linalg.eigvalsh(0.5 * (C + C.T))[-1]))
    Cc = C - K
    print('       after subtracting Var(A): top eig %.3e   (was %.3e)'
          % (np.linalg.eigvalsh(0.5 * (Cc + Cc.T))[-1], np.linalg.eigvalsh(0.5 * (C + C.T))[-1]))
