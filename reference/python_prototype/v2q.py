import sys,json; sys.path.insert(0,'.')
from v2 import *
c=json.load(open('cal.json')); p0=c['p']; Om=c['Omax']
f,n=0.03,4.0
s0=run2(dict(p0,kc=1e9),dt=0.05); O0=s0.y[2]; t=s0.t
p=dict(p0,kc=f*Om,n=n); hill=O0**n/(O0**n+p['kc']**n); p['k_kill']=5*np.log(10)/np.trapezoid(hill,t)
s=run2(p,dt=0.05); N,P,O,A,R,G,S=s.y
k=p['kappa']
def qss(tt):
    a=k*QA0*tt; nn=k*QN0*tt; pp=k*QP0*tt
    # first-order corrections: none (pure closed form)
    h=0.5*((a-KA_N)+np.sqrt((a-KA_N)**2+4*KA_N*(a+nn+0*CK))) 
    h=np.maximum(h,H0)
    fN=h/(h+KA_N); fO=h/(h+KA_O)
    e=np.array([env(x,p['a'],p['b']) for x in np.atleast_1d(tt)])
    return p['k1']*h*nn*(1-fN)*pp*e/(p['kiso']*fO), h
Oq,hq=qss(t)
mask=(t>31)&(t<88)
rel=np.abs(Oq-O)/np.maximum(O,1e-30)
print("rel err (31<t<88): max %.3f mean %.3f ; at 60: ODE %.4e formula %.4e"%(rel[mask].max(),rel[mask].mean(),O[int(60/0.05)],Oq[int(60/0.05)]))
# pH formula vs ODE
hO=np.array([h_of(A[i],N[i],CK) for i in range(0,len(t),20)]); 
print("pH(90) ODE %.3f formula %.3f"%(6-np.log10(h_of(A[1800],N[1800],CK)),6-np.log10(hq[1800])))
# analytic survival with formula
lam=p['k_kill']*Oq**n/(Oq**n+p['kc']**n); Sq=np.exp(-np.cumsum(lam)*0.05)
print("S(120): ODE %.3e formula %.3e"%(S[-1],Sq[-1]), "log10 red ODE %.3f formula %.3f"%(-np.log10(S[-1]),-np.log10(Sq[-1])))
# level-1: lag-corrected  O = tau*r - tau^2 r'
def rq(tt):
    a=k*QA0*tt; nn=k*QN0*tt; pp=k*QP0*tt
    h=0.5*((a-KA_N)+np.sqrt((a-KA_N)**2+4*KA_N*(a+nn))); h=np.maximum(h,H0)
    fN=h/(h+KA_N); e=np.array([env(x,p['a'],p['b']) for x in np.atleast_1d(tt)])
    return p['k1']*h*nn*(1-fN)*pp*e, h
r,h=rq(t); fO=h/(h+KA_O); tau=1/(p['kiso']*fO)
dr=np.gradient(r,t)
O1=tau*r-tau**2*dr
rel1=np.abs(O1-O)/np.maximum(O,1e-30)
m2=(t>33)&(t<87)
print("L1 rel err 33<t<87: max %.3f mean %.4f ; at 60 %.4e"%(rel1[m2].max(),rel1[m2].mean(),O1[int(60/0.05)]))
O1=np.maximum(O1,0)
lam1=p['k_kill']*O1**n/(O1**n+p['kc']**n); S1=np.exp(-np.cumsum(lam1)*0.05); print("L1 log red %.3f"%(-np.log10(S1[-1])))
