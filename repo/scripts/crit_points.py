import mpmath as mp, json, itertools
mp.mp.dps = 14

def zp(s, k=1):
    return mp.zeta(s, derivative=k)

roots = []
seen = []
T = 80.0
for si in [0.52, 0.57, 0.62, 0.67, 0.72, 0.77, 0.82, 0.87, 0.92]:
    for ti in [i*1.0 for i in range(1, int(T)+1)]:
        s = mp.mpc(si, ti)
        try:
            for _ in range(12):
                d1 = zp(s,1); d2 = zp(s,2)
                if abs(d1) < 1e-10: break
                if abs(d2) < 1e-12: break
                s = s - d1/d2
                if not (0.45 < s.real < 1.05):
                    break
            else:
                pass
            if abs(zp(s,1)) < 1e-9 and 0.5 < s.real < 1.0 and abs(s.imag) < T+2:
                r = (round(float(s.real),8), round(float(s.imag),8))
                if all(abs(r[0]-a)>1e-4 or abs(r[1]-b)>1e-4 for a,b in seen):
                    seen.append(r); roots.append({'sigma':r[0],'t':r[1]})
        except Exception:
            continue
print(json.dumps({'T':T,'n_roots_in_0.5<sigma<1':len(roots),'roots':roots[:40]}, indent=1))
