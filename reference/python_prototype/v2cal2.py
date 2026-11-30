import sys; sys.path.insert(0,'.')
from v2 import *
from scipy.optimize import brentq
base=dict(kappa=15.0,k1=K1,kiso=K_ISO,k_str=0.0,k_kill=0.5,kc=1e9,n=4.0,a=0.5,b=1.75)
def refine(ts,y):
    i=int(np.argmax(y)); 
    if 0<i<len(y)-1:
        d=(y[i-1]-2*y[i]+y[i+1]); 
        if d!=0: return ts[i]+0.5*(ts[1]-ts[0])*(y[i-1]-y[i+1])/d
    return ts[i]
def opeak(b):
    p=dict(base,b=b); s=run2(p,dt=0.1); return refine(s.t,s.y[2])-60.0
b=brentq(opeak,1.0,2.5,xtol=1e-4); print("b*",b)
p=dict(base,b=b); s=run2(p,dt=0.05); O=s.y[2]; Om=O.max(); print("Omax",Om)
p['kc']=0.3*Om
# k_kill for 5 log: integral of hill
t=s.t; hill=O**p['n']/(O**p['n']+p['kc']**p['n']); I=np.trapezoid(hill,t); p['k_kill']=5*np.log(10)/I; print("k_kill",p['k_kill'],"I",I)
s=run2(p,dt=0.05); on,pk,end,lm,lam=crit2(s,p)
tt=s.t
def first(th): return tt[np.argmax(lam>th*lm)]
def last(th): return tt[len(tt)-1-np.argmax(lam[::-1]>th*lm)]
print("peak %.2f | 5%%: %.2f..%.2f | 50%%: %.2f..%.2f"%(pk,first(.05),last(.05),first(.5),last(.5)))
N,P,Oo,A,R,G,S=s.y
for q in [0,15,30,31,35,45,60,75,85,89,90,95,120]:
    i=int(round(q/0.05)); h=h_of(A[i],N[i],CK)
    print("t=%5.1f pH %.2f N %.0f P %.0f O %.3e lam %.4f S %.3e"%(q,6-np.log10(h),N[i],P[i],Oo[i],lam[i],S[i]))
# ledger
k=p['kappa']; i=-1; led=N[i]+Oo[i]+A[i]+R[i]+G[i]; print("ledger",led,k*(QN0+QA0)*120, led/(k*(QN0+QA0)*120)-1)
import json; json.dump(dict(p=p,b=b,Omax=Om),open('cal.json','w'))
