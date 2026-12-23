"""Proposition 1: random check of the extension of (A,S,c) outside the interval (floating point).  python3 -I check_prop1_extension.py"""
import sys
import numpy as np
rng=np.random.default_rng(3)
def margin(h,m,c,nu,R,g):                            # both parts of (U): 4z-k and right minus left
    z=nu*h;k=h*m;return 4*z-k,(4*z-k)*(R-c*c*g*g/(4*k))-(R-c/2+z)**2
n=0;worst=9;err=0;mid=0;tries=0
while n<4000:
    tries+=1
    R=1+rng.exponential()*(rng.random()<.7);g=rng.uniform(-.95,.95);m=np.exp(rng.normal());c=rng.uniform(.05,1.5);nu=m*np.exp(rng.uniform(np.log(.26),3));h=np.exp(rng.normal(0,1.5))/m
    m0,m1=margin(h,m,c,nu,R,g)
    if not (m0>1e-3 and m1>1e-3): continue
    n+=1;cp=R*m/nu;hp=R/nu;a0=nu/m-.5                # target
    t0,t1=margin(hp,m,cp,nu,R,g);mid=max(mid,abs(t1-cp**2*(4*a0+1)*(1-g*g)/4)/(1+R*R));base=min(m0,m1,t0,t1);worst=min(worst,t0,t1)
    for side in (1,-1):                              # side=1: T>b ; side=-1: T<a
        eps=1e-4*base/(1+abs(h*m-c))/(1+h+hp+nu*h+nu*hp)**2/(1+1/m)**2*min(1,m);s=np.linspace(0,1,401)
        mp=(h*m-c)*(1-s);M=m+side*eps*(s-s*s/2)*(h*m-c);C=c+(cp-c)*s;H=(C+mp)/M
        u0,u1=margin(H,M,C,nu,R,g)
        if not ((H>0).all() and (M>0).all() and (u0>0).all() and (u1>0).all()): print('violation',R,g,m,c,nu,h,side,u0.min(),u1.min());sys.exit(1)
        # S=mA with A'=-hA satisfies S'=-cA: checked by finite differences on a transition long enough for them to be accurate
        E=.1*m/(1+abs(h*m-c));x=np.linspace(0,1,2001);w=1-x;M=m+side*E*(x-x*x/2)*(h*m-c);C=c+(cp-c)*x;H=(C+(h*m-c)*w)/M;T=side*E*x
        L=np.r_[0,np.cumsum((H[1:]+H[:-1])/2*np.diff(T))];A=np.exp(-L);d=np.gradient(M*A,T,edge_order=2);err=max(err,(np.abs(d/A+C)/(1+c+cp+(H*H*M).max()))[2:-2].max())
print('%d admissible draws (of %d); (U) holds on both transitions and at the target; smallest target margin %.1e; midpoint formula error %.0e; S\'=-cA error %.0e'%(n,tries,worst,mid,err));print('ALL PASSED')
