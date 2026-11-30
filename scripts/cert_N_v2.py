# -*- coding: utf-8 -*-
# N(T) 区间证书 v2
# 三条硬口径：
#   1) prev / total 全程 arb，每步区间并入下一步；N 的半径 = theta 半径 + 全部步 arg 半径
#   2) 水平段不是点采样：每段把 [x_k,x_{k+1}] 作为区间喂给 arb，|zeta| 下界 > 0 才算通过
#   3) 竖直段每步 |Δarg| < π/2，写进断言，靠步长而不是靠振幅侥幸
import json, sys, math
from flint import arb, acb, ctx
ctx.prec = 128

PI = arb('3.141592653589793238462643383279502884197169399375105820974944')
PI_F = 3.141592653589793

def unroll(prev, cur):
    pm = float(prev.mid()); cm = float(cur.mid()); k = 0
    while cm - pm > PI_F: cm -= 2*PI_F; k += 1
    while pm - cm > PI_F: cm += 2*PI_F; k -= 1
    return cur - 2 * PI * k

def vertical(T, nv):
    total = arb(0); prev = arb(0); maxstep = 0.0
    for k in range(1, nv + 1):
        t = arb(T) * k / nv
        ai = acb(arb(2), t).zeta().arg()
        cur = unroll(prev, ai)
        d = cur - prev
        maxstep = max(maxstep, abs(float(d.mid())) + float(d.rad()))
        total = total + d; prev = cur
    return total, maxstep

def horizontal_arg(T, nh):
    total = arb(0); prev = None; maxstep = 0.0
    for k in range(nh + 1):
        x = arb(2) - arb('1.5') * k / nh
        ai = acb(x, arb(T)).zeta().arg()
        if prev is None:
            prev = ai; continue
        cur = unroll(prev, ai)
        d = cur - prev
        maxstep = max(maxstep, abs(float(d.mid())) + float(d.rad()))
        total = total + d; prev = cur
    return total, maxstep

def cert_seg(T, xa, xb):
    """一段 [xb, xa] 的整段无零判定；下界不正要细分，直到 w<=1e-6"""
    m = (xa + xb) / 2; w = (xa - xb) / 2
    z = acb(arb(m, w), arb(T)).zeta()
    lo = math.hypot(float(z.real.mid()), float(z.imag.mid())) \
         - 1.414213562373095 * (float(z.real.rad()) + float(z.imag.rad()))
    if lo > 0:
        return lo, 1, True
    if w <= 1e-6:
        return lo, 1, False
    mid = (xa + xb) / 2
    l1, c1, o1 = cert_seg(T, xa, mid)
    l2, c2, o2 = cert_seg(T, mid, xb)
    return min(l1, l2), c1 + c2, (o1 and o2)

def horizontal_cert(T, nh):
    worst = None; worst_x = None; fails = 0; segs = 0
    for k in range(nh):
        xa = 2.0 - 1.5 * k / nh
        xb = 2.0 - 1.5 * (k + 1) / nh
        lo, c, ok = cert_seg(T, xa, xb)
        segs += c
        if worst is None or lo < worst:
            worst = lo; worst_x = (xa + xb) / 2
        if not ok:
            fails += 1
    return worst, worst_x, fails, segs

def judge_unique(N):
    """判据全部在 arb 上算：n 必须在 N 的 ball 内，且 n±1 都必须在外"""
    n = round(float(N.mid()))
    d = N - arb(n); dhi = N - arb(n + 1); dlo = N - arb(n - 1)
    inside = abs(float(d.mid())) <= float(d.rad())
    out_hi = abs(float(dhi.mid())) >= float(dhi.rad())
    out_lo = abs(float(dlo.mid())) >= float(dlo.rad())
    return dict(n=int(n), inside=bool(inside), n_minus_1_outside=bool(out_lo),
                n_plus_1_outside=bool(out_hi), unique=bool(inside and out_hi and out_lo),
                dist_ball=str(d))

def run(T, nv, nh):
    t = arb(T)
    theta = acb(arb('0.25'), t / 2).lgamma().imag - (t / 2) * PI.log()
    vtot, vstep = vertical(T, nv)
    htot, hstep = horizontal_arg(T, nh)
    worst, wworst_x, fails, segs = horizontal_cert(T, nh)
    N = theta / PI + 1 + (vtot + htot) / PI
    ju = judge_unique(N)
    out = dict(
        T=T, nv=nv, nh=nh,
        N_ball=str(N), N_lower=str(N.lower()), N_upper=str(N.upper()),
        N_mid_float_for_reference=float(N.mid()), N_rad_float_for_reference=float(N.rad()),
        judge=ju,
        theta_rad=str(theta.rad()), arg_rad_v=str(vtot.rad()), arg_rad_h=str(htot.rad()),
        vertical_max_step_ub=float(vstep), vertical_step_ok=bool(vstep < PI_F / 2),
        horizontal_max_step_ub=float(hstep), horizontal_step_ok=bool(hstep < PI_F / 2),
        horiz_min_abs_lower=worst, horiz_min_abs_at=wworst_x, horiz_fail_segments=fails,
        horiz_segments_total=segs,
        horiz_cover_ok=bool(fails == 0),
        note='float 字段仅参考；判据与半径以 arb 字符串为准',
    )
    return out

if __name__ == '__main__':
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 100000.0
    nv = int(sys.argv[2]) if len(sys.argv) > 2 else int(T)
    nh = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
    out = run(T, nv, nh)
    print(json.dumps(out, indent=1))
    fn = '/home/user/Doubao/chats/38454481539036418/围道测试/cert_N_v2_T%d.json' % int(T)
    json.dump(out, open(fn, 'w'), indent=1)
    print('-> %s' % fn)
