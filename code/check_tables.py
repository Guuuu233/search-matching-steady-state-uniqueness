"""Entries of the paper that follow from closed forms: H*, Table 1 (Corollary 2), Table 2, magnitudes in Section 4, discount rates in Section 6.
Floating point.  python3 -I check_tables.py"""
import json,math,os
import numpy as np
from scipy.optimize import brentq,root
L=math.log
print('hazard ratios with equal multipliers:',*['r/d=%s %.4f'%(a,(2*(1+a)+1+2*math.sqrt(1+a))/(2*(1+a)+1-2*math.sqrt(1+a))) for a in (0,.2,.5,1,2)])
qq=lambda v:2*math.sqrt(2*v)/(1+2*v)
print('H*(rho_), Theorem 3:                 ',*['r/d=%s %.4f'%(a,(qq(1+a)+math.sqrt(1+qq(1+a)**2))**2) for a in (0,.2,.5,1,2)])
# Table 1. Logistic shocks, s=1: h=1-a, m=-ln(1-a)/a. (U) holds up to abar for some nu.
def abar(vr,g2,N=4001):
    a=np.linspace(1e-9,.97,N);h=1-a;m=-np.log(1-a)/a;k=h*m
    def ok(nu):   # largest a such that (U) holds on [0,a]:  4 nu h>k  and  (vr-1/2+nu h)^2 <= 4(nu-m/4)(vr h-g2/(4m))
        good=(4*nu>m)&((vr-.5+nu*h)**2<=4*(nu-m/4)*(vr*h-g2/(4*m)));i=np.argmin(good)
        if good.all(): return a[-1]
        if i==0: return 0.
        f=lambda x:(lambda H,M:4*(nu-M/4)*(vr*H-g2/(4*M))-(vr-.5+nu*H)**2)(1-x,-L(1-x)/x)
        return brentq(f,a[i-1],a[i]) if f(a[i-1])>0>f(a[i]) else a[i-1]
    c=max(np.linspace(.3,6,1500),key=ok);return max(ok(n) for n in np.linspace(c-.006,c+.006,601))
print('Table 1, thresholds of Corollary 2 (gamma=.5 and .3)');floor=lambda x,n:math.floor(x*10**n)/10**n
for r in (0,.2,.5,1,2):
    x,y=abar(1+r,0),abar(1+r,.16);print('  r/d=%-4s abar(.5)=%.5f -> %.3f   f/s=%.4f -> %.2f   abar(.3)=%.5f -> %.3f'%(r,x,floor(x,3),L(x/(1-x)),floor(L(x/(1-x)),2),y,floor(y,3)))
# Table 2
E=json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'example_crs.json')))
l=np.array(E['mass'],float);C=np.full((4,4),float(E['other_pairs']['ln_c']));F=np.full((4,4),float(E['other_pairs']['f']))
for k,v in E['traded_pairs'].items():
    i,j=int(k[0])-1,int(k[2])-1;C[i,j]=C[j,i]=v['ln_c'];F[i,j]=F[j,i]=v['f']
def sys_(x):
    w=np.exp(x[4:8]);A=np.exp(np.clip(C-(w[:,None]+w)/F+x[:4]+x[8],-700,300))
    return np.r_[x[:4]+np.log1p(A.sum(1))-np.log(l),x[4:8]-np.log(.5*(A*F).sum(1)),x[8]+np.log(np.exp(x[:4]).sum())-E['ln_sigma']]
print('Table 2')
for n,u4,w,rho in (('I',.7189,[46.86,11.017,38.245,.040],.6037),('II',.4425,[46.93,10.778,38.615,.129],.9107),('III',.2393,[46.999,10.494,39.031,.324],1.4539)):
    s=root(sys_,np.r_[np.log(np.array([.0067,.0094,.0084,u4])*l),np.log(w),np.log(rho)],tol=1e-13);u=np.exp(s.x[:4])
    print('  %-3s converged=%s single: all %.2f%%, type 4 %.1f%%; type 4 in pool %.1f%%; w_2=%.2f w_3=%.2f'%(n,abs(s.fun).max()<1e-8,100*u.sum()/l.sum(),100*u[3]/l[3],100*u[3]/u.sum(),*np.exp(s.x[5:7])))
# Section 4, H=7 economy at rho*l/2.4=106300 (delta=1, r=.2, 21 types)
def AS(t): return (math.exp(196-t),math.exp(196-t)-math.exp(-4)*6/7) if t<=200 else (math.exp(-4-7*(t-200)),math.exp(-4-7*(t-200))/7)
def tot(w): (a,s),(b,q)=AS(2*w-3),AS(2*w);return a+20*b,s+20*q
G0=lambda w:(lambda A,S:w/S+2.4*w*w*A/S**2)(*tot(w))
print('H=7 economy')
for a,b in ((99.5,100),(100,100.06),(100.07,100.3)):
    w=brentq(lambda w:G0(w)-106300,a,b);ru=2.4*w/tot(w)[1];print('  w=%.4f single %.3f%%, meetings per match duration %.0f'%(w,100*ru/(2.4*106300),21*ru))
