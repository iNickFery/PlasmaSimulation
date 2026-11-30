import sys,json; sys.path.insert(0,'.')
import numpy as np
from v2 import *
c=json.load(open('cal.json')); p0=c['p']
t=np.arange(0,120.0001,0.02)
k=p0['kappa']
def Oq(a,b,tt=t):
    A=k*QA0*tt; N=k*QN0*tt; P=k*QP0*tt
    h=np.maximum(0.5*((A-KA_N)+np.sqrt((A-KA_N)**2+4*KA_N*(A+N))),H0)
    fN=h/(h+KA_N); fO=h/(h+KA_O)
    u=np.clip((tt-30)/60,0,1); um=a/(a+b)
    e=np.where((tt>30)&(tt<90),(u**a*(1-u)**b)/(um**a*(1-um)**b),0)
    return p0['k1']*h*N*(1-fN)*P*e/(p0['kiso']*fO)
def solve_b(a):
    lo,hi=0.05,10
    for _ in range(60):
        m=0.5*(lo+hi); pk=t[np.argmax(Oq(a,m))]
        if pk>60: lo=m
        else: hi=m
    return 0.5*(lo+hi)
def metrics(a,n,f):
    b=solve_b(a); O=Oq(a,b); Om=O.max(); kc=f*Om
    hill=O**n/(O**n+kc**n); I=np.trapezoid(hill,t); kk=5*np.log(10)/I; lam=kk*hill; lm=lam.max()
    fi=lambda th:t[np.argmax(lam>th*lm)]; la=lambda th:t[len(t)-1-np.argmax(lam[::-1]>th*lm)]
    i=lambda x:int(round(x/0.02))
    ratio=min(lam[i(60)]/lam[i(45)],lam[i(60)]/lam[i(75)])   # >1 means real peak
    rise=fi(.5)-fi(.05); fall=la(.05)-la(.5)
    return dict(a=a,b=b,n=n,f=f,on1=fi(.01),on50=fi(.5),end50=la(.5),end1=la(.01),pk=t[np.argmax(lam)],ratio=ratio,rise=rise,fall=fall,kk=kk)
print("a    b     n  f     on1   on50  pk    end50 end1  peak/side rise(5-50%) fall")
for a in [0.5,0.3,0.15,0.08]:
  for n in [1,2,4]:
    for f in [1.0,0.3,0.1,0.03]:
      m=metrics(a,n,f)
      print("%.2f %.3f %d %.2f  %5.2f %5.2f %5.2f %5.2f %5.2f  %6.2f  %5.2f %5.2f"%(a,m['b'],n,f,m['on1'],m['on50'],m['pk'],m['end50'],m['end1'],m['ratio'],m['rise'],m['fall']))
