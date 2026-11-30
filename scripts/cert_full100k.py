import numpy as np, json, time
from flint import arb, acb
PI=arb('3.141592653589793238462643383279502884197169399375105820974944'); L=PI.log()
def sZ(t):
    T=arb(t); u=acb(arb('0.25'),T/2); th=u.lgamma().imag-(T/2)*L
    v=(acb(arb(0),th).exp()*acb(arb('0.5'),T).zeta()).real
    m=float(v.mid()); r=float(v.rad())
    return 1 if m>r else (-1 if m<-r else 0)
ZT=np.load('/home/user/Doubao/chats/38454481539036418/zeros_rs_step005.npy')
i1=int(np.searchsorted(ZT,100000.0))
base=ZT[:i1].astype(float)  # 138047 点
miss=np.array(json.load(open('missing22.json')))
G=np.sort(np.concatenate([base,miss]))
print('windows =',len(G))
t0=time.time(); pc=0; bad=[]; und=0
for j in range(len(G)):
    gl = G[j]-G[j-1] if j>0 else 0.1
    gr = G[j+1]-G[j] if j<len(G)-1 else 0.1
    d = min(0.05, 0.4*min(gl,gr))
    a=sZ(G[j]-d); b=sZ(G[j]+d)
    if a==0 or b==0: und+=1; bad.append((float(G[j]),d,a,b))
    elif a!=b: pc+=1
    else: bad.append((float(G[j]),d,a,b))
    if (j+1)%40000==0: print(j+1,'/',len(G),'%.0fs'%(time.time()-t0),'pass=%d und=%d'%(pc,und),flush=True)
print('PASS=%d FAIL=%d UND=%d total=%d  %.1fs'%(pc,len(bad),und,len(G),time.time()-t0))
for x in bad[:20]: print('BAD',x)
json.dump(dict(n=int(len(G)),pass_=pc,bad=bad[:50],und=und),open('cert_full100k.json','w'))
