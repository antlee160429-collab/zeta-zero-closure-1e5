import mpmath as mp, json
mp.mp.dps = 20
s0, s1 = mp.mpf('0.5001'), mp.mpf('0.9999')
T = mp.mpf('100')

def argz(s):
    v = mp.zeta(s)
    return mp.atan2(v.imag, v.real)

def walk(path, n):
    pts = [path(i/n) for i in range(n+1)]
    tot = mp.mpf(0); prev = argz(pts[0])
    for p in pts[1:]:
        a = argz(p)
        d = a - prev
        while d > mp.pi: d -= 2*mp.pi
        while d < -mp.pi: d += 2*mp.pi
        tot += d; prev = a
    return tot

N = 2000
# 下边 t=0, sigma 0.5001->0.9999
w1 = walk(lambda u: mp.mpc(s0 + (s1-s0)*u, 0), N)
# 右边 sigma=0.9999, t 0->T
w2 = walk(lambda u: mp.mpc(s1, T*u), N*4)
# 上边 t=T, sigma 0.9999->0.5001
w3 = walk(lambda u: mp.mpc(s1 - (s1-s0)*u, T), N)
# 左边 sigma=0.5001, t T->0
w4 = walk(lambda u: mp.mpc(s0, T*(1-u)), N*4)
tot = w1+w2+w3+w4
Z = tot/(2*mp.pi)
out = {'rect':[float(s0),float(s1),0.0,float(T)],'arg_sum_over_2pi':float(Z),
       'nearest_integer':int(mp.nint(Z)),'residual':float(abs(Z-mp.nint(Z)))}
print(json.dumps(out, indent=1))
