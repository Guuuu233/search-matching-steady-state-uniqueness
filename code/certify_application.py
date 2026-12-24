"""Interval certificate for the marriage-market illustration.   python3 -I certify_application.py [pool amax r/delta_low r/delta_high]   (no arguments: all claims)
Statement verified (Proposition 5, a_max<=.30, and the remark on .40): for BOTH pools of singles, for EVERY r/delta in the stated interval and EVERY amax in (0,A], the calibrated economy
(gamma=1/2, logistic shocks, meetings sigma*sqrt(UV)) has exactly one steady state.
Only one value amax=A has to be checked: w, max f, sigma*exp(max f) are increasing in amax (Lemma 1 in the paper).
After dividing by delta the economy depends on (r,delta) only through varrho=1+r/delta.  All arithmetic below is interval arithmetic (mpmath iv);
nu, tau, W*, R and the two Lambert values are fixed decimals whose defining inequalities are verified."""
import os,sys
import numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from scipy.special import lambertw
from scipy.optimize import minimize
from mpmath import iv,mpf,mp
import certify_cor3 as cc
iv.dps=25;mp.dps=25
N=[[28799,8273],[6446,19673]]                                # couples, thousands: rows husband (no BA, BA), columns wife (no BA, BA)
POOL={'incl. widowed':((30562,12512),(33164,16089)),'excl. widowed':((27740,11630),(24165,13610))}
f64=lambda x: float(mpf(x.b))
def cell(pool,A,Rv):
    ux,uy=POOL[pool];U,V=sum(ux),sum(uy);X=[[iv.mpf(N[i][j])/(ux[i]*uy[j]) for j in (0,1)] for i in (0,1)]
    M=max(X[i][j].b for i in (0,1) for j in (0,1));mx=[X[i][j] for i in (0,1) for j in (0,1) if X[i][j].b==M][0]
    A=iv.mpf(A);rho=mx/A                                        # rho/delta
    al=[[X[i][j]/rho for j in (0,1)] for i in (0,1)];S=[[-iv.log(1-al[i][j]) for j in (0,1)] for i in (0,1)]
    wx=[rho/(2*Rv)*(S[i][0]*uy[0]+S[i][1]*uy[1]) for i in (0,1)];wy=[rho/(2*Rv)*(S[0][j]*ux[0]+S[1][j]*ux[1]) for j in (0,1)]
    ef=max((iv.exp(wx[i]+wy[j])*al[i][j]/(1-al[i][j])).b for i in (0,1) for j in (0,1));ef=iv.mpf(ef)
    sg=rho*iv.sqrt(iv.mpf(U)*V);a,b=sorted((U,V));LS=a+sum(map(sum,N));D=iv.mpf(b-a)/LS;ab=(ef/(1+ef)).b
    R=1.;                                                       # R bounds (long side unmatched)/(short side unmatched) at any steady state
    for _ in range(400): R=1+f64(D)*(1+f64(sg*ef)*R**.5)
    R=iv.mpf('%.6f'%(R*1.00001+1e-6));cc.need((1+D*(1+sg*ef*iv.sqrt(R))).b<=R.a,'R bound')
    K=sg*ef/(2*Rv);L=[]
    for z in (K*iv.sqrt(R),K):
        l=iv.mpf('%.6f'%(lambertw(f64(z)).real+1e-5));cc.need((l*iv.exp(l)).a>=z.b,'Lambert bound');L.append(l)
    return ab,(L[0]+L[1]).b,sg
def opt(ab,R,x0,pen=0.):
    """float search for (nu,tau) maximising the admissible W (beta'=2); returns W,(nu,tau)"""
    a=np.linspace(1e-6,ab,160);h=1-a;m=-np.log1p(-a)/a
    def inv(p):
        n,t=p;A=n-m/4;B=R*h;C=-(R-.5+n*h)/2;d=A*B-C*C
        if (A<=0).any() or (d<=0).any() or n+t<=0: return 1e9
        x=-t/2;y=(t*h-.5)/2;return max((((B*x*x-2*C*x*y+A*y*y)/d-m/4)/m).max()*R/(n+t),1e-9)+pen/d.min()
    b=None
    for z in x0:
        s=minimize(inv,z,method='Nelder-Mead',options=dict(xatol=1e-7,fatol=1e-10,maxiter=300))
        if b is None or s.fun<b.fun: b=s
    pen=0.;return 1/inv(b.x),b.x
def verify(pool,A,lo,hi):
    Rv=iv.mpf([lo,hi]);ab,Wb,sg=cell(pool,A,Rv);abf=float(ab)+1e-9;R=float((lo+hi)/2)
    if abf>.97: return None
    W,(n,t)=opt(abf,R,[(R+.5+.9*R**.5,.8),(R+.3,.5)],.004)
    if not W>float(Wb): return None
    Wc='%.4f'%(float(Wb)*1.0002+1e-4)                              # N is decreasing in W: enough to verify at an upper bound of W
    iv_=[iv.mpf('%.6f'%n),iv.mpf('%.6f'%t),iv.mpf(Wc),Rv,iv.mpf(2)];st=[(mpf(0),iv.mpf('%.9f'%(abf+1e-9)).b)]
    if (iv_[0]+iv_[1]).a<0: return None
    if not iv_[2].a>=Wb: return None                               # the W used in the matrix is at least the rigorous upper bound Wb
    if not st[0][1]>=ab: return None                               # the range of alpha contains (0,abar]
    while st:
        x,y=st.pop()
        if cc.pd(iv.mpf([x,y]),*iv_): continue
        if y-x<mpf(10)**-3: return None
        c=(x+y)/2;st+=[(x,c),(c,y)]
    return float(ab),Wc
def run(pool,A,q0,q1):
    st=[(1+mpf(q0)+(mpf(q1)-q0)*i/8,1+mpf(q0)+(mpf(q1)-q0)*(i+1)/8) for i in range(8)];k=0;worst=0
    while st:
        lo,hi=st.pop();r=verify(pool,A,lo,hi)
        if r is None:
            if hi-lo<mpf('.0005'): return None,lo
            c=(lo+hi)/2;st+=[(lo,c),(c,hi)]
        else: k+=1;worst=max(worst,r[0])
    return k,worst
if __name__=='__main__':
    J=[('incl. widowed','.30','0','2'),('excl. widowed','.30','0','2'),('incl. widowed','.40','1.29','2'),('excl. widowed','.40','1.29','2')]
    if len(sys.argv)>1: J=[tuple(sys.argv[1:5])]
    allok=True
    for p,A,a,b in J:
        k,w=run(p,A,mpf(a),mpf(b));allok&=bool(k)
        print('%s: every amax<=%s and every r/delta in [%s,%s]: %s'%(p,A,a,b,'VERIFIED (%d subintervals; static acceptance <= %.4f)'%(k,w) if k else 'NOT verified near varrho=%s'%mp.nstr(w,6)),flush=True)
    print('ALL VERIFIED' if allok else 'NOT ALL VERIFIED');sys.exit(0 if allok else 1)
