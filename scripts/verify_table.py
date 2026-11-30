import numpy as np, time, json
from flint import arb, acb
PI=arb('3.141592653589793238462643383279502884197169399375105820974944'); L=PI.log()
def sZ(t):
    T=arb(t); u=acb(arb('0.25'),T/2); th=u.lgamma().imag-(T/2)*L
    v=(acb(arb(0),th).exp()*acb(arb('0.5'),T).zeta()).real
    m=float(v.mid()); r=float(v.rad())
    return 1 if m>r else (-1 if m<-r else 0)
ZT=np.load('/home/user/Doubao/chats/38454481539036418/zeros_rs_step005.npy')
i0=int(np.searchsorted(ZT,16000.0)); i1=int(np.searchsorted(ZT,100000.0))
A=ZT[i0:i1]
tc=0; tf=0; und=0; bad=[]; t0=time.time()
for j in range(1,len(A)-1):
    g=float(A[j]); gl=float(A[j]-A[j-1]); gr=float(A[j+1]-A[j])
    d=min(0.01, 0.3*min(gl,gr))
    a=sZ(g-d); b=sZ(g+d)
    if a==0 or b==0: und+=1
    elif a!=b: tc+=1
    else:
        tf+=1; bad.append((j,g,d,a,b))
    if (j+1)%20000==0: print(j+1,'/',len(A)-2,'%.0fs'%(time.time()-t0),'true=%d false=%d'%(tc,tf),flush=True)
print('TRUE=%d FALSE=%d UND=%d total=%d %.0fs'%(tc,tf,und,len(A)-2,time.time()-t0))
for x in bad[:30]: print('FALSE', x)
json.dump(dict(true=tc,false=tf,und=und,bad=bad[:200]),open('verify_table.json','w'))
