import sys; sys.path.insert(0,'.')
from model import *
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
T_ON,T_OFF=30.0,90.0
def env(t,a,b):
    if t<=T_ON or t>=T_OFF: return 0.0
    u=(t-T_ON)/(T_OFF-T_ON); um=a/(a+b)
    return (u**a*(1-u)**b)/(um**a*(1-um)**b)
def rhs2(t,y,p):
    N,P,O,A,R,G,S=y; N=max(N,0);P=max(P,0);O=max(O,0)
    h=h_of(A,N,CK); fN=h/(h+KA_N); fO=h/(h+KA_O)
    r1=p['k1']*h*N*(1-fN)*P*env(t,p['a'],p['b'])
    riso=p['kiso']*fO*O; rdis=K_DIS*(fN*N)**2; rstr=p['k_str']*fN*N; k=p['kappa']
    lam=p['k_kill']*O**p['n']/(O**p['n']+p['kc']**p['n'])
    return [k*QN0-r1-2*rdis-rstr, k*QP0-r1-K_P*P, r1-riso, k*QA0+0.7*riso+2/3*rdis, 0.3*riso, rstr+4/3*rdis, -lam*S]
def run2(p,dt=0.05):
    ts=np.arange(0,120+1e-9,dt)
    s=solve_ivp(rhs2,(0,120),[0,0,0,0,0,0,1.0],t_eval=ts,args=(p,),method='Radau',rtol=1e-10,atol=1e-18,max_step=0.1)
    return s
def crit2(s,p):
    O=s.y[2]; lam=p['k_kill']*O**p['n']/(O**p['n']+p['kc']**p['n']); t=s.t
    i=np.argmax(lam); lm=lam[i]
    return t[np.argmax(lam>0.5*lm)], t[i], t[len(t)-1-np.argmax(lam[::-1]>0.5*lm)], lm, lam
if __name__=="__main__":
    base=dict(kappa=15.0,k1=K1,kiso=K_ISO,k_str=0.0,k_kill=0.5,kc=0.05,n=3.0,a=2.0,b=2.0)
    # peak of O vs b  (kill peak = O peak when unsaturated)
    for b in [0.5,1,2,3]:
        p=dict(base,b=b); s=run2(p); O=s.y[2]; print("b",b,"O peak t=%.2f  Omax=%.3g"%(s.t[np.argmax(O)],O.max()))
