import sys,json; sys.path.insert(0,'.')
import numpy as np
import v2
from v2 import *
from scipy.optimize import brentq
c=json.load(open('cal.json')); base=dict(c['p']); base.update(a=0.5,b=0.5,n=1.0,kc=1e9)
S=dict(m=2.4,toff=86.7)
def env4(t,a,b):
    ton,toff=30.0,S['toff']
    if t<=ton or t>=toff: return 0.0
    u=(t-ton)/(toff-ton); um=a/(a+b)
    return (u**a*(1-u)**b)/(um**a*(1-um)**b)*(t/60.0)**(-S['m'])
v2.env=env4
def peak(m,dt=0.1):
    S['m']=m; s=run2(base,dt=dt); O=s.y[2]; i=int(np.argmax(O)); d=O[i-1]-2*O[i]+O[i+1]; return s.t[i]+0.5*dt*(O[i-1]-O[i+1])/d
for it in range(5):
    m=brentq(lambda x:peak(x)-60.0,1.0,4.0,xtol=1e-6); S['m']=m
    s=run2(base,dt=0.05); O=s.y[2]; Om=O.max(); kc=Om
    hill=O/(O+kc); hm=hill.max(); t=s.t
    end1=t[len(t)-1-np.argmax(hill[::-1]>0.01*hm)]; on1=t[np.argmax(hill>0.01*hm)]
    print("iter",it,"toff %.4f m %.5f  end1 %.3f on1 %.3f"%(S['toff'],m,end1,on1))
    if abs(end1-90)<0.005: break
    S['toff']-= (end1-90.0)
p=dict(base,kc=kc,n=1.0); p['k_kill']=5*np.log(10)/np.trapezoid(hill,t)
s=run2(p,dt=0.05); N,P,Oo,A,R,G,Sv=s.y; t=s.t
lam=p['k_kill']*Oo/(Oo+kc); lm=lam.max()
fi=lambda th:t[np.argmax(lam>th*lm)]; la=lambda th:t[len(t)-1-np.argmax(lam[::-1]>th*lm)]
print("RESULT m=%.5f t_off=%.4f Omax=%.4e kc=%.4e k_kill=%.4f lam_max=%.4f"%(S['m'],S['toff'],Om,kc,p['k_kill'],lm))
print("argmax %.2f | onset 1/10/50%%: %.2f %.2f %.2f | end 50/10/1%%: %.2f %.2f %.2f"%(t[np.argmax(lam)],fi(.01),fi(.1),fi(.5),la(.5),la(.1),la(.01)))
i=lambda x:int(round(x/0.05))
print("lam(45)/max %.3f lam(75)/max %.3f"%(lam[i(45)]/lm,lam[i(75)]/lm))
for q in [20,29.9,30.1,31,35,45,60,75,85,88,90,92,100,120]:
    j=i(q); h=h_of(A[j],N[j],CK); print("t=%6.1f pH %.3f ONOOH %.3e lam %.4f S %.3e logred %.3f"%(q,6-np.log10(h),Oo[j],lam[j],Sv[j],-np.log10(Sv[j])))
# level-2 formula (free-running reagents, exact convolution)
k=p['kappa']; dtf=0.005; tf=np.arange(0,120+dtf/2,dtf)
A_=k*QA0*tf; N_=k*QN0*tf; P_=k*QP0*tf
h_=np.maximum(0.5*((A_-KA_N)+np.sqrt((A_-KA_N)**2+4*KA_N*(A_+N_))),H0)
fN=h_/(h_+KA_N); fO=h_/(h_+KA_O)
e_=np.array([env4(x,0.5,0.5) for x in tf]); r_=p['k1']*h_*N_*(1-fN)*P_*e_
lamf=p['kiso']*fO; Of=np.zeros_like(tf)
for j in range(len(tf)-1):
    l=0.5*(lamf[j]+lamf[j+1]); E=np.exp(-l*dtf); Of[j+1]=Of[j]*E+(1-E)/l*0.5*(r_[j]+r_[j+1])
Os=Of[::10]; tt=tf[::10]  # 0.05 grid
rel=np.abs(Os-Oo)/Om
print("Level2: max |O-O_ode|/Omax = %.4f ; at 60: %.4e vs %.4e"%(rel.max(),Os[i(60)],Oo[i(60)]))
hl=p['k_kill']*Os/(Os+kc); Sf=np.exp(-np.cumsum(hl)*0.05); print("logred formula %.3f vs ODE %.3f"%(-np.log10(Sf[-1]),-np.log10(Sv[-1])))
json.dump(dict(p=p,m=S['m'],toff=S['toff']),open('cal4.json','w'))
