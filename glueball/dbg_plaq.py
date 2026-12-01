import glob
import struct
import numpy as np


def plaq_series(fn):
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
    return r[:, 0]


for fn in sorted(glob.glob('runs25/*.bin')):
    p = plaq_series(fn)
    k = len(p)
    print('%s  n=%d  first10 %.5f  next40 %.5f  mid %.5f  last50 %.5f  all %.5f'
          % (fn.split('/')[-1], k, p[:10].mean(), p[10:50].mean(),
             p[k // 2 - 25:k // 2 + 25].mean(), p[-50:].mean(), p.mean()))
    print('   trace: ' + ' '.join('%.4f' % v for v in p[:12]))
