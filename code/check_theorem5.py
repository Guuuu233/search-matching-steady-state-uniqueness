"""Theorem 5 for any bargaining weight and general (c,h,m): multiplier identity and sign of dlnG/dlnrho on random linearised economies; table of Cor.2 for gamma != 1/2.  An optional argument sets a smaller number of draws"""
import sys
import numpy as np
from scipy.optimize import brentq,minimize
rng=np.random.default_rng(1)
# identity general gamma,c ; dlnrho=1
def lin(M,h,m,c,ux,uy,C,ga,R):
    nx,ny=M.shape;n=nx+ny;B=lambda X:np.block([[np.zeros((nx,nx)),X],[X.T,np.zeros((ny,ny))]]);u=np.r_[ux,uy];g=np.r_[np.full(nx,ga),np.full(ny,1-ga)]
    Mf,Mm,Mh,Mc=B(M),B(M*m),B(M*h),B(M*c);D=np.diag
    A=np.block([[Mm,-Mc-D(Mc.sum(1)+C*u/g)],[D(C*u/R+Mf.sum(1))+Mf,-Mh-D(Mh.sum(1))]])
    s=np.linalg.solve(A,-np.r_[Mm.sum(1),Mf.sum(1)]);return s[:n],s[n:]
e=0;viol=0;npd=0
GRID=np.array([[(nu,ta)[k] for nu in np.linspace(.5,3.5,13) for ta in np.linspace(-.5,1.5,9)] for k in (0,1)])[:,:,None,None]
for t in range(int(sys.argv[1]) if len(sys.argv)>1 else 20000):
    nx,ny=rng.integers(1,5,2);R=1+rng.exponential()*.5;ga=rng.uniform(.1,.9);G=2*ga-1;g=lambda *s:np.exp(rng.normal(size=s))
    M=g(nx,ny)**2;h=g(nx,ny)**.3;m=g(nx,ny)**.3/h*.9;c=np.exp(rng.uniform(-.7,0,(nx,ny))) if t%2 else np.ones((nx,ny));ux,uy=g(nx),g(ny);C=np.exp(rng.normal()-1)
    # flow consistency of D on both sides holds automatically
    v,p=lin(M,h,m,c,ux,uy,C,ga,R);vx,vy,px,py=v[:nx],v[nx:],p[:nx],p[nx:];D=ux@vx
    if t<300:
        nu,ta=rng.normal(size=2);X,Y=vx+.5,vy+.5;Q=X[:,None]+Y;P=px[:,None]+py;q=X[:,None]-Y
        T=(nu-m/4)*Q**2-(R-c/2+nu*h)*P*Q+R*h*P**2+m*q**2/4+G*q*(c*P-m)/2+m/4-c*P/2-ta*(Q-h*P)
        val=(M*T).sum()+nu*C/R*(ux@X**2+uy@Y**2-(ux@X+uy@Y)/2)-ta*C/R*D;e=max(e,abs(val)/(abs(M*T).sum()+1),abs(D-uy@vy)/(1+abs(D)))
    U,V=ux.sum(),uy.sum();a=rng.uniform(0,1);Jp=1/(a/U+(1-a)/V) # (1-eps_U)=a
    J=1/(1/U+1/V);I=(M*m).sum();Wp=I/(C*Jp);b=Jp/J
    nu,ta=GRID[:,(b-1)*GRID[0,:,0,0]+GRID[1,:,0,0]>=0]          # all pairs (nu,tau) of the grid at once
    a11=nu-m/4;a22=R*h-c*c*G*G/(4*m);a12=-(R-c/2+nu*h)/2;a33=(1-G*G)*m/4+m*((b-1)*nu+ta)/(R*Wp);a13=-ta/2;a23=(ta*h-c*(1-G*G)/2)/2
    d=a11*a22-a12**2;d3=a11*(a22*a33-a23**2)-a12*(a12*a33-a13*a23)+a13*(a12*a23-a22*a13)
    if ((a11>0)&(d>0)&(d3>0)).all((1,2)).any():
        npd+=1
        if 1+D/Jp<=0: viol+=1
print('identity error below 1e-9:',bool(e<1e-9),'| economies satisfying N>0:',npd,'violations of dlnG>0:',viol);print('identity error',e,file=sys.stderr)
def ab(R,G):
    n=R+(1-G*G)/2+np.sqrt((1-G*G)*(R-G*G/4));phi=lambda a:R*(4*n*(1-a)+(1-a)*np.log1p(-a)/a)+G*G/4-n*G*G*a/-np.log1p(-a)-(R-.5+n*(1-a))**2
    return brentq(phi,.3,1-1e-9),phi(1e-6)
for R in (1,1.2,2): print(R,[(ga,round(ab(R,2*ga-1)[0],4),'%.0e'%ab(R,2*ga-1)[1]) for ga in (.5,.4,.3,.2,.1)])
ok=e<1e-9 and viol==0 and npd>0;print('ALL AS EXPECTED' if ok else 'PROBLEM');sys.exit(0 if ok else 1)
