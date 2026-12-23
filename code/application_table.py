"""Table of Section 6 (illustration).   python3 -W ignore -I application_table.py [search]
Points of the calibration; the statement for whole intervals of amax and r/delta is certify_application.py.
With the argument 'search' each economy is also solved from 25 random starting values (about 1 minute)."""
import os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import root,brentq
import certify_application as ca
from mpmath import iv,mpf
N=np.array(ca.N,float)
def abar(R):
    n=R+.5+R**.5;return brentq(lambda a:R*(4*n*(1-a)+(1-a)*np.log1p(-a)/a)-(R-.5+n*(1-a))**2,.3,1-1e-9)
def invert(ux,uy,R,am):                       # units delta=1
    X=N/(ux[:,None]*uy);rho=X.max()/am;al=X/rho;S=-np.log1p(-al);wx=rho/2/R*S@uy;wy=rho/2/R*S.T@ux
    f=wx[:,None]+wy+np.log(al/(1-al));return al,f,rho*np.sqrt(ux.sum()*uy.sum()),ux@wx/ux.sum()+uy@wy/uy.sum()
def steady(f,lx,ly,sig,R,starts=25):
    rng=np.random.default_rng(0);nx=len(lx);n=nx+len(ly);out=[];cv=0
    def E(z):
        z=np.clip(z,-60,60);ux=lx/(1+np.exp(-z[:nx]));uy=ly/(1+np.exp(-z[nx:n]));wx,wy=np.exp(z[n:n+nx]),np.exp(z[n+nx:]);T=wx[:,None]+wy-f
        al=1/(1+np.exp(np.clip(T,-600,600)));S=np.logaddexp(0,-T);rho=sig/np.sqrt(ux.sum()*uy.sum())
        return np.r_[z[:nx]+np.log(rho*al@uy),z[nx:n]+np.log(rho*al.T@ux),np.log(wx)-np.log(rho/2/R*S@uy),np.log(wy)-np.log(rho/2/R*S.T@ux)]
    for q in range(starts):
        s=root(E,np.r_[rng.normal(size=n)*3,rng.uniform(-4,3,n)])
        if abs(s.fun).max()<1e-9:
            cv+=1
            if not any(abs(s.x-y).max()<1e-5 for y in out): out.append(s.x)
    return len(out),cv
de=2322.727/N.sum()
if __name__=='__main__':
    print('delta = marriages / stock of couples = %.4f a year'%de)
    for r in (.05,.02):
        R=1+r/de
        for p,(ux,uy) in ca.POOL.items():
            ux,uy=np.array(ux,float),np.array(uy,float);print('r=%.2f (r/delta=%.2f), singles %s'%(r,r/de,p));print('  amax  women met per man-year  max static prob.  W here  bound on W anywhere  Cor.2 (quadratic)  Cor.3 (sqrt(UV))  steady states found')
            for am in (.02,.05,.1,.2,.3,.4,.5,.6):
                al,f,sig,W=invert(ux,uy,R,am);Ri='%.8f'%R;ab,Wb,_=ca.cell(p,str(am),iv.mpf(Ri));ok=ca.verify(p,str(am),mpf(Ri),mpf(Ri))
                a0=1/(1+np.exp(-f.max()));se='%d (%d/25 converged)'%steady(f,ux+N.sum(1),uy+N.sum(0),sig,R) if len(sys.argv)>1 else '-'
                print('  %.2f  %6.2f  %.3f  %.2f  %.2f  %-3s  %-3s  %s'%(am,sig*de*np.sqrt(uy.sum()/ux.sum()),a0,W,float(Wb),'yes' if a0<abar(R) else 'no','yes' if ok else 'no',se))
