import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# units: uM, s
KA_N = 446.7      # HNO2 pKa 3.35
KA_O = 0.158      # ONOOH pKa 6.8
K1   = 1.1e-9     # uM^-2 s^-1 (Lukes 2014)
K_ISO= 1.1        # s^-1
K_DIS= 1.34e-5    # uM^-1 s^-1
K_P  = 1e-3
KW   = 1e-8 *1e0  # placeholder (negligible)
C0   = None

# literature ratios (per unit kappa): uM/s
QA0, QN0, QP0 = 0.19, 0.41, 0.61

_hc=[3.0]
def h_of(no3, n, ck):
    # cubic h^3+(Ka-A)h^2-(A Ka+N Ka+CK)h-CK Ka=0, unique positive root; Newton from above
    a2=KA_N-no3; a1=-(no3*KA_N+n*KA_N+ck); a0=-ck*KA_N
    h=max(_hc[0],1e-3)
    # make sure start is right of root: f(h)>0 and f'>0
    f=lambda x:((x+a2)*x+a1)*x+a0
    while f(h)<0: h*=2.0
    for _ in range(80):
        fv=((h+a2)*h+a1)*h+a0
        d=(3*h+2*a2)*h+a1
        hn=h-fv/d
        if hn<=0: hn=h*0.5
        if abs(hn-h)<=1e-13*h: h=hn;break
        h=hn
    _hc[0]=h
    return h
def h_of_old(no3, n, c_hco3_k):
    # electroneutrality: h = no3 + n*Ka/(Ka+h) + Kc/h   (Kc = h0*c0 carbonate term)
    f = lambda h: h - no3 - n*KA_N/(KA_N+h) - c_hco3_k/h
    lo, hi = 1e-3, 1e6
    return brentq(f, lo, hi, xtol=1e-14, rtol=1e-13)

H0 = 2.5  # pH 5.6
CK = H0*H0  # h*HCO3 = H0^2 (CO2 equilibrium, fixed pCO2)

def rhs(t, y, p):
    N,P,O,A,S = y
    N=max(N,0);P=max(P,0);O=max(O,0)
    h = h_of(A,N,CK)
    fN = h/(h+KA_N); fO = h/(h+KA_O)
    Nm = N*(1-fN)
    r1 = K1*h*Nm*P
    riso = K_ISO*fO*O
    rdis = K_DIS*(fN*N)**2
    rstr = p['k_str']*fN*N
    k = p['kappa']
    dN = k*QN0 - r1 - 2*rdis - rstr
    dP = k*QP0 - r1 - K_P*P
    dO = r1 - riso
    dA = k*QA0 + 0.7*riso + (2.0/3.0)*rdis    # strong acid anions (nitrate)
    lam = p['k_kill']*O**p['n']/(O**p['n']+p['kc']**p['n'])
    dS = -lam*S
    return [dN,dP,dO,dA,dS]

def run(p, tend=120.0, dt=0.05):
    ts = np.arange(0,tend+1e-9,dt)
    y0 = [0,0,0,0,1.0]
    sol = solve_ivp(rhs,(0,tend),y0,t_eval=ts,args=(p,),method='Radau',rtol=1e-9,atol=1e-16)
    return sol
def crit(sol,p):
    N,P,O,A,S = sol.y
    lam = p['k_kill']*O**p['n']/(O**p['n']+p['kc']**p['n'])
    t = sol.t; lm = lam.max()
    on = t[np.argmax(lam>0.5*lm)]
    pk = t[np.argmax(lam)]
    end = t[len(t)-1-np.argmax(lam[::-1]>0.5*lm)]
    return on,pk,end,lm,lam
