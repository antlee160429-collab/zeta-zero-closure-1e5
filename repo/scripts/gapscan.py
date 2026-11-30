import numpy as np, json, time
from flint import arb, acb
PI=arb('3.141592653589793238462643383279502884197169399375105820974944'); L=PI.log()
def sZ(t):
    T=arb(t); u=acb(arb('0.25'),T/2); th=u.lgamma().imag-(T/2)*L
    v=(acb(arb(0),th).exp()*acb(arb('0.5'),T).zeta()).real
    m=float(v.mid()); r=float(v.rad())
    return 1 if m>r else (-1 if m<-r else 0)
ZT=np.load('/home/user/Doubao/chats/38454481539036418/zeros_rs_step005.npy')
pairs=json.load(open('gap_cand.json'))
segs=[]; i=0
while i<len(pairs)-1:
    a,b=pairs[i],pairs[i+1]
    segs.append((a,b)); i+=2
res=[]; t0=time.time()
for (a,b) in segs:
    lo=a-2.0; hi=b+2.0; h=0.005; n=int((hi-lo)/h)+1
    xs=np.linspace(lo,hi,n)
    s=[]; prev=sZ(xs[0]); ch=[]
    for x in xs[1:]:
        cur=sZ(x)
        if prev!=0 and cur!=0 and cur!=prev: ch.append(x)
        if cur!=0: prev=cur
    tb=int(np.searchsorted(ZT,hi)-np.searchsorted(ZT,lo))
    res.append(dict(lo=lo,hi=hi,scan=len(ch),table=tb,changes=ch))
    print('[%.3f,%.3f] scan=%d table=%d diff=%+d'%(lo,hi,len(ch),tb,len(ch)-tb),flush=True)
print('total scan=%d table=%d  %.1fs'%(sum(r['scan'] for r in res),sum(r['table'] for r in res),time.time()-t0))
json.dump(res,open('gapscan.json','w'))
