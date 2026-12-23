"""Appendix C: largest acceptance probability a such that (U) holds for all realised probabilities in (0,a]; logistic shocks redrawn at rate delta, gamma=1/2 (floating point, grid .001, rounded down)."""
import numpy as np
def ok(ab,q):                              # q=r/delta; units delta=1, scale s=1
    a=np.r_[np.geomspace(1e-7,.05,200),np.linspace(.05,ab,1200)];S0=-np.log1p(-a);S=S0/(1+q);m=S*(1-a)/a;c=(1-a)/(q+1-a);h=(1-a)*(1+q)/((1-a)*(1+q-a));k=h*m
    # (1-c/2+z)^2<=4z-k, z=nu*h : z in [lo,hi]
    b=2+c;d=b*b-4*((1-c/2)**2+k)
    if (d<0).any(): return False
    return ((b-np.sqrt(d))/2/h).max()<=((b+np.sqrt(d))/2/h).min()
for q in (0,.05,.1,.2,.5,1,2): print('r/delta',q,'a <=',max(x for x in np.arange(.3,.99,.001).round(3) if ok(x,q)))
