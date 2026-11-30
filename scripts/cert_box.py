import json, sys, os, time, math
from multiprocessing import Pool
from flint import arb, acb, ctx
ctx.prec = 128
PI = math.pi

def argz(sig, t):
    v = acb(arb(sig), arb(t)).zeta()
    return math.atan2(float(v.imag.mid()), float(v.real.mid()))

def walk_v(job):
    """job = (tag, sig, t0, t1, step)"""
    tag, sig, t0, t1, step = job
    n = max(1, int(round(abs(t1 - t0) / step)))
    tot = 0.0; prev = argz(sig, t0)
    for i in range(1, n + 1):
        t = t0 + (t1 - t0) * i / n
        a = argz(sig, t); d = a - prev
        while d > PI: d -= 2 * PI
        while d < -PI: d += 2 * PI
        tot += d; prev = a
    return tag, tot

def walk_h(t0, s0, s1, n):
    tot = 0.0; prev = argz(s0, t0)
    for i in range(1, n + 1):
        s = s0 + (s1 - s0) * i / n
        a = argz(s, t0); d = a - prev
        while d > PI: d -= 2 * PI
        while d < -PI: d += 2 * PI
        tot += d; prev = a
    return tot

if __name__ == '__main__':
    T = float(sys.argv[1]) if len(sys.argv) > 1 else 100.0
    step = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else max(2, os.cpu_count() or 4)
    tag = sys.argv[4] if len(sys.argv) > 4 else 'T%d' % int(T)
    s0, s1 = 0.5001, 0.9999
    t0 = time.time()
    w1 = walk_h(0.0, s0, s1, 2000)
    w3 = walk_h(T, s1, s0, 2000)   # 上边：从 0.9999 走到 0.5001（逆时针）
    print('h-edges w1=%.8f w3=%.8f  %.1fs' % (w1, w3, time.time() - t0), flush=True)
    nb = max(nproc * 4, int(round(T / 500)))
    edges = [T * k / nb for k in range(nb + 1)]
    jobs = [('R', s1, edges[k], edges[k + 1], step) for k in range(nb)]
    jobs += [('L', s0, edges[nb - k], edges[nb - k - 1], step) for k in range(nb)]
    print('jobs=%d step=%.4f nproc=%d' % (len(jobs), step, nproc), flush=True)
    acc = {'R': 0.0, 'L': 0.0}
    with Pool(nproc) as p:
        for k, (tg, val) in enumerate(p.imap_unordered(walk_v, jobs)):
            acc[tg] += val
            if (k + 1) % 200 == 0:
                print('  parts %d/%d  %.0fs' % (k + 1, len(jobs), time.time() - t0), flush=True)
    w2 = acc['R']; w4 = acc['L']
    tot = w1 + w2 + w3 + w4
    Z = tot / (2 * PI)
    out = dict(T=T, step=step, rect=[s0, s1, 0.0, T], w1=w1, w2=w2, w3=w3, w4=w4,
               arg_sum=tot, N_float=Z, N=int(round(Z)), residual=abs(Z - round(Z)),
               seconds=round(time.time() - t0, 1))
    fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cert_box_%s.json' % tag)
    json.dump(out, open(fn, 'w'), indent=1)
    print('RESULT T=%g  N=%.8f  nearest=%d  residual=%.2e  %.1fs -> %s'
          % (T, Z, out['N'], out['residual'], time.time() - t0, fn), flush=True)
