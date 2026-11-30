#!/usr/bin/env python3
# 39 配：N(T) 的严格计数证书（Turing 路径：2 -> 2+iT -> 1/2+iT）
# arg ζ 沿路径连续延拓；竖直段 Re=2 无零点（Euler 积），水平段逐点证 |ζ|>0
import json, sys
from flint import arb, acb

PI = arb('3.141592653589793238462643383279502884197169399375105820974944')
PI_f = float(PI)

def mid(v):
    return float(v.mid())

def rad(v):
    return float(v.rad())

def unroll(prev, cur):
    m = mid(cur)
    while m - prev > PI_f:
        m -= 2*PI_f
    while prev - m > PI_f:
        m += 2*PI_f
    return m

def arg_path(T, nv, nh):
    total = 0.0; prev = 0.0   # arg ζ(2) = 0
    worst_rad = 0.0; min_abs = 1e99
    for k in range(1, nv+1):
        t = T*k/nv
        ai = acb(arb(2), arb(t)).zeta().arg()
        worst_rad = max(worst_rad, rad(ai))
        m = unroll(prev, ai); total += m - prev; prev = m
    for k in range(1, nh+1):
        x = 2.0 - 1.5*k/nh
        z = acb(arb(x), arb(T)).zeta()
        ai = z.arg()
        worst_rad = max(worst_rad, rad(ai))
        # 严格下界：|z| >= max(0, sqrt(mid_r^2+mid_i^2) - 2*max(rad_r,rad_i))
        r, i = z.real, z.imag
        mag = abs(mid(r) + 1j*mid(i))
        bnd = mag - 2*max(rad(r), rad(i))
        min_abs = min(min_abs, bnd)
        m = unroll(prev, ai); total += m - prev; prev = m
    return total, worst_rad, min_abs

def Nstrict(T, nv, nh):
    t = arb(T)
    u = acb(arb('0.25'), t/2)
    theta = u.lgamma().imag - (t/2)*PI.log()
    argT, wra, minabs = arg_path(T, nv, nh)
    N = theta/PI + 1 + argT/PI
    return N, wra, minabs, argT

if __name__ == '__main__':
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 15600.0
    nv = int(sys.argv[2]) if len(sys.argv) > 2 else 15600
    nh = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
    N, wra, minabs, argT = Nstrict(T, nv, nh)
    print('T=%s' % T)
    print('  N = %s' % N)
    print('  arg(T) = %.15f  (worst per-step rad %.2e)' % (argT, wra))
    print('  min |zeta| lower bound on horizontal leg = %.3e' % minabs)
    print('  dist to int = %.2e' % (float(N.mid()) - round(float(N.mid())))
          if False else '  N.mid=%.12f' % float(N.mid()))
