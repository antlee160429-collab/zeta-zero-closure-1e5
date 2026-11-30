import numpy as np, json, time, math
t0=time.time()
N=100_000_000; half=N//2
s=bytearray(b'\x01')*half; s[0]=0
for i in range(1,int(N**0.5)//2+1):
    if s[i]:
        p=2*i+1; st=(p*p)//2
        s[st::p]=bytearray(len(range(st,half,p)))
B=33
cnt=[0]*B; sm=[0.0]*B; hist=[{} for _ in range(B)]
last=3
for i in range(2,half):
    if s[i]:
        p=2*i+1; g=p-last; last=p
        if g<=0: continue
        k=int(math.log10(p)*4)
        if k>=B: k=B-1
        cnt[k]+=1; sm[k]+=g
        h=hist[k]; h[g]=h.get(g,0)+1
def quant(h,n,mean,qs):
    cum=0; out={}; keys=sorted(h)
    for g in keys:
        cum+=h[g]
        for q in qs:
            if (q not in out) and cum>=n*q: out[q]=g/mean
    return [out.get(q,float('nan')) for q in qs]
qs=[0.1,0.25,0.5,0.75,0.9,0.95,0.99]
print('=== 素数谱：按 log10(p) 分档，u=gap/该档均值 ===')
print('%-14s %8s %8s '%('p 区间','n','mean')+' '.join('q%.2f'%q for q in qs))
resP=[]
for k in range(B):
    if cnt[k]<200000: continue
    mean=sm[k]/cnt[k]; qv=quant(hist[k],cnt[k],mean,qs)
    resP.append(dict(k=k,lo=10**(k/4),hi=10**((k+1)/4),n=cnt[k],mean=mean,q=qv))
    print('%-14s %8d %8.3f '%('%.3g-%.3g'%(10**(k/4),10**((k+1)/4),),cnt[k],mean)+' '.join('%7.3f'%x for x in qv))
ZT=np.load('/home/user/Doubao/chats/38454481539036418/zeros_rs_step005.npy')[:138047]
zg=np.diff(ZT); zm=(ZT[1:]+ZT[:-1])/2
c2=[0]*B; s2=[0.0]*B; h2=[{} for _ in range(B)]
for g,t in zip(zg,zm):
    k=int((math.log10(t)-1.0)*4); k=max(0,min(32,k))
    c2[k]+=1; s2[k]+=g; h2[k][round(float(g),5)]=h2[k].get(round(float(g),5),0)+1
print('\n=== 零点谱：按 log10(t) 分档，u=gap/该档均值 ===')
print('%-14s %8s %8s '%('t 区间','n','mean')+' '.join('q%.2f'%q for q in qs))
resZ=[]
for k in range(B):
    if c2[k]<2000: continue
    mean=s2[k]/c2[k]; qv=quant(h2[k],c2[k],mean,qs)
    resZ.append(dict(k=k,lo=10**(1+k/4),hi=10**(1+(k+1)/4),n=c2[k],mean=mean,q=qv))
    print('%-14s %8d %8.4f '%('%.3g-%.3g'%(10**(1+k/4),10**(1.0+(k+1)/4)),c2[k],mean)+' '.join('%7.3f'%x for x in qv))
json.dump({'prime':resP,'zero':resZ,'qs':qs},open('deshan.json','w'))
print('\n=== 首档 -> 末档 漂移 ===')
for name,res in (('素数谱',resP),('零点谱',resZ)):
    a=res[0]['q']; b=res[-1]['q']
    print(name+'：'+'  '.join('q%.2f %+.1f%%'%(qs[i],100*(b[i]-a[i])/a[i]) for i in range(len(qs)) if a[i]==a[i] and a[i]>0))
print('总 %.1fs'%(time.time()-t0))
