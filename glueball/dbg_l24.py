import struct
import numpy as np

fn = 'runs25/b2.6_L24_c1.bin'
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
o = r[:, 1:1 + NT * NOPS].reshape(-1, NT, NOPS)
n = o.shape[0]
x = np.ascontiguousarray(o[:, :, [16, 17]])
print('n', n, 'NT', NT, 'ops shape', x.shape)
m = x.sum(axis=0) / n


def Cf(t):
    A = (np.einsum('nsi,nsj->ij', x[:, :NT - t], x[:, t:])
         + np.einsum('nsi,nsj->ij', x[:, NT - t:], x[:, :t]))
    idx = (np.arange(NT) + t) % NT
    return A / (n * NT) - (m[idx].T @ m) / NT


for t in [1, 2, 4, 8]:
    cc = Cf(t)
    print('t', t, 'eig', np.linalg.eigvalsh(0.5 * (cc + cc.T)))
C0 = Cf(1)
print('C0 sym cond', np.linalg.cond(0.5 * (C0 + C0.T)))
C4 = Cf(4)
w, V = np.linalg.eigh(0.5 * (C0 + C0.T))
W = (V / np.sqrt(np.maximum(w, 1e-4 * w[-1]))) @ V.T
A = W.T @ C4 @ W
print('gevp eigs t=4', np.linalg.eigvalsh(0.5 * (A + A.T)))
