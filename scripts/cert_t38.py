#!/usr/bin/env python3
# 39 配（v2）：区间算术（Arb）严格符号证书
# 窗口 W_k=(g-d,g+d)，d=min(0.05, 0.4*min(gap_left,gap_right))，保证窗口不跨邻居
import json, time
import numpy as np
from flint import arb, acb

PI = arb('3.141592653589793238462643383279502884197169399375105820974944')

def Zint(t):
    T = arb(t)
    u = acb(arb('0.25'), T/2)
    theta = u.lgamma().imag - (T/2)*PI.log()
    return (acb(arb(0), theta).exp()*acb(arb('0.5'), T).zeta()).real

def sc(iv):
    mid = float(iv.mid()); rad = float(iv.rad())
    return ((1 if mid > 0 else -1) if abs(mid) > rad else 0), abs(mid), rad

ZT = np.load('/home/user/Doubao/chats/38454481539036418/zeros_rs_step005.npy')

def certify(pairs, label):
    t0 = time.time(); flip = 0; same = []; und = []
    for k, (g, gl, gr) in enumerate(pairs):
        d = min(0.05, 0.4*min(gl, gr))
        s1, m1, r1 = sc(Zint(g-d))
        s2, m2, r2 = sc(Zint(g+d))
        if s1 == 0 or s2 == 0:
            und.append(dict(gamma=g, d=d, rad=[r1, r2]))
        elif s1 != s2:
            flip += 1
        else:
            same.append(dict(gamma=g, d=d, s=[s1, s2], a=[m1, r1], b=[m2, r2]))
        if (k+1) % 4000 == 0:
            print('%s %d/%d %.0fs flip=%d' % (label, k+1, len(pairs), time.time()-t0, flip), flush=True)
    return dict(n=len(pairs), cert_flip=flip, same_sign=len(same), undecided=len(und),
                same=same[:20], und=und[:20], sec=round(time.time()-t0, 1))

i0 = int(np.searchsorted(ZT, 15600.0)); i1 = int(np.searchsorted(ZT, 25000.0))
A = ZT[i0:i1]
pA = [(float(A[k]), float(A[k]-A[k-1]), float(A[k+1]-A[k])) for k in range(1, len(A)-1)]
resA = certify(pA, 'A')

j0 = int(np.searchsorted(ZT, 25000.0)); j1 = int(np.searchsorted(ZT, 100000.0))
idx = np.linspace(j0, j1-2, 8000).astype(np.int64)
pB = [(float(ZT[int(i)]), float(ZT[int(i)]-ZT[int(i)-1]), float(ZT[int(i)+1]-ZT[int(i)])) for i in idx]
resB = certify(pB, 'B')

out = dict(A=resA, B=resB, note='Z(t)=Re(e^{iθ(t)}ζ(1/2+it)); all arb intervals; d<=0.4*min(gapL,gapR)')
json.dump(out, open('/home/user/Doubao/chats/38454481539036418/围道测试/cert_t38.json', 'w'), ensure_ascii=False, indent=1)
for k in ('A', 'B'):
    r = out[k]; print(k, {kk: vv for kk, vv in r.items() if kk not in ('same', 'und')})
for u in resA['same'] + resB['same']: print('SAME', u)
for u in resA['und'] + resB['und']: print('UND', u)
