"""Corollary 3 (logistic shocks, constant returns): interval verification that N(h,m) is positive definite for all alpha in (0,abar].
python3 -I certify_cor3.py     W, nu, tau are fixed decimals found by optimisation, then rounded; W is rounded DOWN."""
import sys
import numpy as np
from math import floor
from scipy.optimize import minimize
from mpmath import mp,iv,mpf
iv.dps=25;mp.dps=25
def need(ok,what):                      # explicit check, active also under python -O
    if not ok: raise SystemExit('CHECK FAILED: '+what)
def best(ab,R,b):
    a=np.linspace(1e-6,ab,400);h=1-a;m=-np.log1p(-a)/a
    def inv(p):
        n,t=p;A=n-m/4;B=R*h;C=-(R-.5+n*h)/2;d=A*B-C*C
        if (A<=0).any() or (d<=0).any() or (b-1)*n+t<=0: return 1e9
        x=-t/2;y=(t*h-.5)/2;return max((((B*x*x-2*C*x*y+A*y*y)/d-m/4)/m).max()*2*R/(b*((b-1)*n+t)),1e-9)
    s=min((minimize(inv,[n0,t0],method='Nelder-Mead',options=dict(xatol=1e-10,fatol=1e-13,maxiter=4000)) for n0 in np.linspace(.5,4,8) for t0 in (0,.1,.3)),key=lambda s:s.fun)
    return 1/s.fun,s.x
def M(a): # m=-ln(1-a)/a is increasing with m(0)=1
    f=lambda x:iv.mpf(1) if x==0 else -iv.log(1-iv.mpf(x))/x
    return iv.mpf([f(a.a).a,f(a.b).b])
def pd(a,n,t,W,R,b):
    h=1-a;m=M(a);A=n-m/4;B=R*h;C=-(R-iv.mpf('.5')+n*h)/2;E=m/4+m*b*((b-1)*n+t)/(2*R*W);x=-t/2;y=(t*h-iv.mpf('.5'))/2
    d=A*B-C*C
    return A.a>0 and d.a>0 and (E*d-(B*x*x-2*C*x*y+A*y*y)).a>0
def cert(ab,R,b,sh=mpf('.999')):
    W,(n,t)=best(float(ab),float(R if isinstance(R,str) else mpf(R.mid)),float(mpf(iv.mpf(b).mid)));n,t='%.5f'%n,'%.5f'%t;W='%.2f'%(floor(W*float(sh)*100)/100)
    ivs=[iv.mpf(x) for x in (n,t,W)]+[R if hasattr(R,'mid') else iv.mpf(R)]+[b if hasattr(b,'a') else iv.mpf(b)]
    need(((ivs[4]-1)*ivs[0]+ivs[1]).a>=0,'(beta-1)nu+tau>=0')
    st=[(mpf(0),iv.mpf(ab).b)];k=0
    while st:
        lo,hi=st.pop();k+=1
        if pd(iv.mpf([lo,hi]),*ivs): continue
        if hi-lo<mpf(10)**-9: return None
        c=(lo+hi)/2;st+=[(lo,c),(c,hi)]
    W2=iv.mpf(W);th=(W2*iv.exp(W2/2)*(1-iv.mpf(ab))/iv.mpf(ab)).a
    return W,n,t,k,th
if __name__=='__main__':
    print('r/delta  beta   abar   W/s(verified)  nu  tau  boxes  meetings per 1/(r+delta) (equal masses, lower bound)')
    good=True
    for R,b,bn in (('1','2','2'),('1.2','2','2')):
        for ab in ('.5','.6','.7','.8','.85'):
            r=cert(ab,R,b);good&=r is not None
            print('  %-6s %-5s %-5s'%(R+'-1',bn,ab),'FAILED' if r is None else '%8s  %s  %s  %d  %s  VERIFIED'%(r[0],r[1],r[2],r[3],mp.nstr(mpf(r[4].a if hasattr(r[4],"a") else r[4]),5)))
    print('ALL VERIFIED' if good else 'NOT ALL VERIFIED');sys.exit(0 if good else 1)
