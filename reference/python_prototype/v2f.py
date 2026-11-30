import sys,json; sys.path.insert(0,'.')
from v2 import *
c=json.load(open('cal.json')); p0=c['p']; Om=c['Omax']
s0=run2(dict(p0,kc=1e9),dt=0.05); O=s0.y[2]; t=s0.t
for f in [0.02,0.05,0.1,0.3]:
  for n in [4,6]:
    p=dict(p0,kc=f*Om,n=float(n)); hill=O**n/(O**n+p['kc']**n); I=np.trapezoid(hill,t); p['k_kill']=5*np.log(10)/I
    lam=p['k_kill']*hill; lm=lam.max()
    fi=lambda th: t[np.argmax(lam>th*lm)]; la=lambda th: t[len(t)-1-np.argmax(lam[::-1]>th*lm)]
    print("f=%.2f n=%d kk=%.3f 5%%:%.1f..%.1f 50%%:%.1f..%.1f 95%%:%.1f..%.1f  argmax %.1f"%(f,n,p['k_kill'],fi(.05),la(.05),fi(.5),la(.5),fi(.95),la(.95),t[np.argmax(lam)]))
