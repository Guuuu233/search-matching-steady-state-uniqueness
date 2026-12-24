"""Interval (Krawczyk) existence certificates for the multiplicity examples.  python3 -I certify_examples.py
Needs numpy, scipy (float starting points only) and mpmath (interval arithmetic).
K(X) in int X  =>  exactly one zero of the full steady-state system in the box X."""
import json,os,sys
import numpy as np
from scipy.optimize import root
from mpmath import mp,iv,mpf,matrix,lu_solve
mp.dps=60;iv.dps=60
class D:                                   # forward-mode derivative on intervals
    __slots__=('v','g')
    def __init__(s,v,g): s.v=v;s.g=g
    def __add__(s,o): return D(s.v+o.v,[a+b for a,b in zip(s.g,o.g)]) if isinstance(o,D) else D(s.v+o,s.g)
    __radd__=__add__
    def __neg__(s): return D(-s.v,[-a for a in s.g])
    def __sub__(s,o): return s+(-o)
    def __mul__(s,o): return D(s.v*o.v,[a*o.v+s.v*b for a,b in zip(s.g,o.g)]) if isinstance(o,D) else D(s.v*o,[a*o for a in s.g])
    __rmul__=__mul__
def ex(a): e=iv.exp(a.v);return D(e,[e*b for b in a.g])
def ln(a): return D(iv.log(a.v),[b/a.v for b in a.g])
def ev(sys_,X):
    n=len(X);Z=[D(iv.mpf(x),[iv.mpf(int(i==j)) for j in range(n)]) for i,x in enumerate(X)]
    F=sys_(Z);return [f.v for f in F],[f.g for f in F]
mid=lambda x: mpf(x.mid) if hasattr(x,'mid') else mpf(x)
def krawczyk(sys_,x0,rad=mpf(10)**-25):
    x=[mpf(float(t)) for t in x0];n=len(x)
    for _ in range(12):
        F,J=ev(sys_,x);J=matrix([[mpf(a.mid) for a in r] for r in J]);s=lu_solve(J,matrix([-mpf(f.mid) for f in F]))
        x=[a+b for a,b in zip(x,s)]
    F,J0=ev(sys_,x);Y=matrix([[mpf(a.mid) for a in r] for r in J0])**-1
    X=[iv.mpf([a-rad,a+rad]) for a in x];_,J=ev(sys_,X);ok=True;w=0
    for i in range(n):
        k=iv.mpf(x[i])-sum((iv.mpf(Y[i,j])*F[j] for j in range(n)),iv.mpf(0))
        for j in range(n):
            r=iv.mpf(int(i==j))-sum((iv.mpf(Y[i,l])*J[l][j] for l in range(n)),iv.mpf(0));k+=r*(X[j]-iv.mpf(x[j]))
        ok&=(k.a>X[i].a) and (k.b<X[i].b);w=max(w,mpf((k.b-k.a).b) if hasattr(k.b-k.a,'b') else k.b-k.a)
    return ok,X,w
q=lambda s: iv.mpf(str(s))
OK=True
def need(ok,what):                         # explicit check, active also under python -O
    if not ok: raise SystemExit('CHECK FAILED: '+what)
def rep(name,ok):
    global OK;OK&=bool(ok);print('  %-78s %s'%(name,'VERIFIED' if ok else 'FAILED'))
# ---------- 1. four types, constant returns (Proposition 4)
print('1. constant-returns example, one population of 4 types, gamma=1/2, r=0, delta=1')
f=[[None]*4 for _ in range(4)];g=iv.mpf(10)/49;F0=[[g,'.5','1','.5'],['.5','.5',g,g],['1',g,'.5','.5'],['.5',g,'.5','.5']]
f=[[a if not isinstance(a,str) else q(a) for a in r] for r in F0]
C=[['462','-30','87.6','-30'],['-30','-30','244.1','51.8'],['87.6','244.1','-30','-30'],['-30','51.8','-30','-30']];l=[1400,761,1343,306]
def crs(Z):
    y,z,s=Z[:4],Z[4:8],Z[8];w=[ex(a) for a in z];out=[]
    A=[[ex(-((w[i]+w[j])*(1/f[i][j]))+q(C[i][j])+y[j]+s) for j in range(4)] for i in range(4)]
    for i in range(4): out.append(y[i]+ln(D(iv.mpf(1),[iv.mpf(0)]*9)+A[i][0]+A[i][1]+A[i][2]+A[i][3])+(-iv.log(iv.mpf(l[i]))))
    for i in range(4): out.append(z[i]-ln((A[i][0]*f[i][0]+A[i][1]*f[i][1]+A[i][2]*f[i][2]+A[i][3]*f[i][3])*q('.5')))
    out.append(s+ln(ex(y[0])+ex(y[1])+ex(y[2])+ex(y[3]))+(-q('5.0011')));return out
ff=np.array([[mpf(a.mid) for a in r] for r in f],float);cc=np.array(C,float);L=np.array(l,float)
def G(x):
    w=np.exp(x[4:8]);A=np.exp(np.clip(cc-(w[:,None]+w)/ff+x[:4]+x[8],-700,300))
    return np.r_[x[:4]+np.log1p(A.sum(1))-np.log(L),x[4:8]-np.log(.5*(A*ff).sum(1)),x[8]+np.log(np.exp(x[:4]).sum())-5.0011]
boxes=[]
for u4,w,rho in ((.7189,[46.86,11.017,38.245,.040],.6037),(.4425,[46.93,10.778,38.615,.129],.9107),(.2393,[46.999,10.494,39.031,.324],1.4539)):
    u=np.array([.0067,.0094,.0084,u4])*L;s=root(G,np.r_[np.log(u),np.log(w),np.log(rho)],tol=1e-13)
    ok,X,wd=krawczyk(crs,s.x);boxes.append(X)
    U=sum((iv.exp(X[i]) for i in range(4)),iv.mpf(0));sh=[mp.nstr(mpf((100*iv.exp(X[i])/l[i]).mid),8) for i in range(4)]
    rep('steady state: rho=%s, unmatched %s%%, by type %s'%(mp.nstr(mpf(iv.exp(X[8]).mid),8),mp.nstr(mpf((100*U/sum(l)).mid),7),sh),ok)
rep('the three boxes are disjoint',all(max(1 if (a.b<b.a or b.b<a.a) else 0 for a,b in zip(boxes[i],boxes[j])) for i in range(3) for j in range(i)))
mx=[]
for X in boxes:
    w=[iv.exp(X[4+i]) for i in range(4)];mx.append(max((q(C[i][j])-(w[i]+w[j])/f[i][j]).b for i in range(4) for j in range(4)))
    rep('all thresholds positive; largest ln A at this steady state = %s < ln 16 = 2.7725887'%mp.nstr(mpf(mx[-1]),8),mx[-1]<iv.log(iv.mpf(16)).a)
print('  (a) scale by e^-462: every A_ij(T)<=1 for T>=0; ln(sigma)=467.0011.  (b) scale by 1/16 and cap at 1: sigma=16e^5.0011=%s'%mp.nstr(mpf((16*iv.exp(q('5.0011'))).mid),7))
hz=[1/f[i][j] for i in range(4) for j in range(4)];rep('hazard ratio %s < 5 < (25+4 sqrt 34)/9: (a) has a unique steady state for every rho under quadratic meetings (Theorem 3)'%mp.nstr(mpf((max(hz,key=lambda t:t.a)/min(hz,key=lambda t:t.a)).b),6),max(hz,key=lambda t:t.a).b<(5*min(hz,key=lambda t:t.a)).a)
E=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'example_crs.json')));rep('parameters agree with example_crs.json',E['mass']==l and all(E['traded_pairs'][k]['ln_c']==float(C[int(k[0])-1][int(k[2])-1]) for k in E['traded_pairs']))
# ---------- 2. symmetric example, hazard in {1,7} (Proposition 2), quadratic meetings, r/delta=.2
print('2. 21 symmetric types, hazard 1 below 200 and 7 above, F=3, r/delta=.2, probabilities scaled by e^-4 and capped at 1 (T<=196)')
sc=iv.exp(iv.mpf(-4))
def AS(t):
    if t.b<=200: a=iv.exp(200-t);return sc*a,sc*(a-1+iv.mpf(1)/7)
    need(t.a>=200,'threshold straddles the kink');a=iv.exp(-7*(t-200));return sc*a,sc*a/7
def kk(w):
    w=q(w);need((2*w-3).a>196,'threshold below the cap');a1,s1=AS(2*w-3);a2,s2=AS(2*w);A=a1+20*a2;S=s1+20*s2;return w/S+q('2.4')*w*w*A/S**2
pts=['99.9','100.01','100.05','100.2'];v=[kk(p) for p in pts]
lo=max(v[0].b,v[2].b);hi=min(v[1].a,v[3].a)
rep('k(%s),k(%s) < k(%s),k(%s): three steady states for rho*l/2.4 in (%s,%s)'%(pts[0],pts[2],pts[1],pts[3],mp.nstr(mpf(lo),8),mp.nstr(mpf(hi),8)),lo<hi)
# ---------- 3. Pareto shocks (Section 4): theta=22, gamma=.95, r=0, two types a side, quadratic meetings
print('3. Pareto shocks A=min(1,c T^-22), gamma=.95, r=0, delta=1, two types on each side, quadratic meetings')
P=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'example_pareto.json')))
gam=[q('.95')]*2+[q('.05')]*2;lp=[q(a) for a in P['mass']];lc=[[q(a) for a in r] for r in P['ln_rho_c']]
def par(Z):
    y,z=Z[:4],Z[4:];w=[ex(a) for a in z];one=D(iv.mpf(1),[iv.mpf(0)]*8);R=[one]*4;V=[None]*4
    for i in range(2):
        for j in range(2):
            T=w[i]+w[2+j];A=ex(ln(T)*iv.mpf(-22)+lc[i][j]);S=A*T*(iv.mpf(1)/21)
            for a,b in ((i,2+j),(2+j,i)):
                R[a]=R[a]+A*ex(y[b]);t=S*ex(y[b]);V[a]=t if V[a] is None else V[a]+t
    return [y[i]+ln(R[i])+(-iv.log(lp[i])) for i in range(4)]+[z[i]-ln(V[i]*gam[i]) for i in range(4)]
pb=[]
for x0 in P['start']:
    ok,X,wd=krawczyk(par,x0);pb.append(X);rep('steady state: unmatched %s %%'%[mp.nstr(mpf((100*iv.exp(X[i])/lp[i]).mid),7) for i in range(4)],ok)
    m=max((lc[i][j]-22*iv.log(iv.exp(X[4+i])+iv.exp(X[6+j]))).b for i in range(2) for j in range(2));rep('with rho=870 every acceptance probability here is below one: max rho*A = %s'%mp.nstr(mp.exp(mpf(m)),7),iv.exp(iv.mpf(m)).b<870)
    print('     meetings per match life: X %s, Y %s'%tuple(mp.nstr(870*mpf((iv.exp(X[a])+iv.exp(X[a+1])).mid),4) for a in (2,0)))
rep('the three boxes are disjoint',all(max(1 if (a.b<b.a or b.b<a.a) else 0 for a,b in zip(pb[i],pb[j])) for i in range(3) for j in range(i)))
print('ALL VERIFIED' if OK else 'SOME CHECK FAILED');sys.exit(0 if OK else 1)
