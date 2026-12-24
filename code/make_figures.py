"""Figures of the paper (floating point; illustrations only).  python3 -I make_figures.py OUTDIR"""
import os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import root
out=sys.argv[1] if len(sys.argv)>1 else '.'
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.use14corefonts':False})
meta={'CreationDate':None,'Producer':None,'Creator':None}
# ---------- Figure 2
fig,ax=plt.subplots(1,2,figsize=(6.5,2.7))
def AS(t):
    a=np.where(t<=200,np.exp(196-t),np.exp(-4-7*(t-200)));s=np.where(t<=200,np.exp(196-t)-np.exp(-4)*(1-1/7),np.exp(-4-7*(t-200))/7);return a,s
w=np.linspace(99.8,100.25,2000);a1,s1=AS(2*w-3);a2,s2=AS(2*w);A=a1+20*a2;S=s1+20*s2;g=w/S+2.4*w*w*A/S**2
ax[0].plot(w,g/1e5,'k',lw=1.2);ax[0].axhspan(1.0531223,1.0721201,color='.85',lw=0);ax[0].set_xlabel('$w$');ax[0].set_ylabel(r'$G_0(w)\times10^{-5}$');ax[0].set_title('(a) hazard ratio 7, quadratic meetings',fontsize=9)
ax[0].set_ylim(.95,1.2)
F=np.array([[1/4.9,.5,1,.5],[.5,.5,1/4.9,1/4.9],[1,1/4.9,.5,.5],[.5,1/4.9,.5,.5]]);C=np.array([[462,-30,87.6,-30],[-30,-30,244.1,51.8],[87.6,244.1,-30,-30],[-30,51.8,-30,-30]]);L=np.array([1400,761,1343,306.])
def E(x,lr):
    w=np.exp(x[4:]);A=np.exp(np.clip(C-(w[:,None]+w)/F+x[:4]+lr,-700,300));return np.r_[x[:4]+np.log1p(A.sum(1))-np.log(L),x[4:]-np.log(.5*(A*F).sum(1))]
x=np.r_[np.log(np.array([.0067,.0094,.0084,.7189])*L),np.log([46.86,11.017,38.245,.040])];lr0=np.log(.60381734)
def path(x,lrs):
    r=[]
    for lr in lrs:
        s=root(E,x,args=(lr,),tol=1e-12);x=s.x;assert np.abs(E(x,lr)).max()<1e-8;r.append(lr+np.log(np.exp(x[:4]).sum()))
    return np.array(r)
dn=np.linspace(lr0,-1.0,250);up=np.linspace(lr0,.8,600);lr=np.r_[dn[::-1],up[1:]];G=np.r_[path(x,dn)[::-1],path(x,up)[1:]]
ax[1].plot(np.exp(lr),np.exp(G),'k',lw=1.2);sg=np.exp(5.0011);ax[1].axhline(sg,color='.5',lw=.8,ls='--');ax[1].text(.40,sg+.25,r'$\sigma$',color='.3')
i=np.nonzero(np.diff(np.sign(G-5.0011)))[0];ax[1].plot(np.exp(lr[i]),[sg]*len(i),'ko',ms=3.5)
for k,n in zip(i,('I','II','III')): ax[1].annotate(n,(np.exp(lr[k]),sg),textcoords='offset points',xytext=(4,-10))
ax[1].set_xlabel(r'$\rho$');ax[1].set_ylabel(r'$G(\rho)$');ax[1].set_title(r'(b) hazard ratio 4.9, meetings $\sigma\sqrt{UV}$',fontsize=9)
fig.tight_layout();fig.savefig(os.path.join(out,'fig2_multiplicity.pdf'),metadata=meta)
print('crossings at rho =',np.round(np.exp(lr[i]),3))
# ---------- Figure 1: what is known about the critical hazard ratio
def bound(v):
    q=2*np.sqrt(2*v)/(1+2*v);return (q+np.sqrt(1+q*q))**2
def equal(v): return (2*v+1+2*np.sqrt(v))/(2*v+1-2*np.sqrt(v))
x=np.linspace(0,4,401);top=3+2*np.sqrt(2)
fig,ax=plt.subplots(figsize=(4.9,3.0));ax.fill_between(x,1,bound(1+x),color='.80',lw=0);ax.fill_between(x,top,7,color='.93',lw=0)
ax.plot(x,bound(1+x),'k',lw=1.3);ax.plot(x,equal(1+x),'k--',lw=.9);ax.axhline(top,color='k',lw=1.3)
ax.text(1.5,2.0,'unique steady state in every economy',fontsize=8,ha='center');ax.text(2,6.3,'some economies have several (Proposition 2)',fontsize=8,ha='center')
ax.text(2.55,4.7,'open; some economies just below\nthe line have several (Theorem 4)',fontsize=8,ha='center');ax.annotate('$H^*$',(.62,bound(1.62)),textcoords='offset points',xytext=(5,5),fontsize=9)
ax.set_xlim(0,4);ax.set_ylim(1,7);ax.set_yticks([1,2,3,4,5,top]);ax.set_yticklabels(['1','2','3','4','5','$3+2\\sqrt{2}$']);ax.set_xlabel('$r/\\delta$');ax.set_ylabel('ratio of hazard rates');fig.tight_layout();fig.savefig(os.path.join(out,'fig1_ratio.pdf'),metadata=meta)
# ---------- Figure 3: marriage market
import certify_logistic as cl
N=np.array([[28799,8273],[6446,19673]])/1e5;POOL=((30562,12512),(33164,16089)),((27740,11630),(24165,13610))
def static(pool,a,v):                          # largest static acceptance probability of the calibrated economy
    ux,uy=[np.array(z)/1e5 for z in POOL[pool]];X=N/np.outer(ux,uy);rho=X.max()/a;al=X/rho;S=-np.log(1-al)
    f=(rho/(2*v)*S@uy)[:,None]+rho/(2*v)*S.T@ux+np.log(al/(1-al));return 1/(1+np.exp(-f.max()))
def limit(pool,v,ab):
    lo,hi=.05,.95
    for _ in range(40):
        a=(lo+hi)/2;lo,hi=(a,hi) if static(pool,a,v)<ab else (lo,a)
    return lo
rows=[];cells=cl.read_cells();fig,axs=plt.subplots(1,2,figsize=(6.5,2.8),sharey=True)
for k,(A,ti,topa) in enumerate(zip(axs,('(a) singles including the widowed','(b) singles without the widowed'),(.62,.57))):
    A.add_patch(plt.Rectangle((0,0),2,topa,fc='.86',ec='k',lw=1.1));A.add_patch(plt.Rectangle((0,0),2,.30,fc='.68',ec='k',lw=1.1))
    qs=[(a+b)/2 for a,b,_,_ in cells];y=[limit(k,1+q,float(ab)) for q,(_,_,ab,_) in zip(qs,cells)];A.plot(qs,y,'k--',lw=.9);rows+=['%d %.3f %.3f'%(k,q,z) for q,z in zip(qs,y)]
    A.axvline(1.36,color='.35',lw=.7,ls=':');A.text(1.38,.03,'$r=.05$',fontsize=8,color='.2');A.set_title(ti,fontsize=9);A.set_xlim(0,2);A.set_ylim(0,.8);A.set_xlabel('$r/\\delta$')
    A.text(.62,.13,'every distribution of types',fontsize=7.5,ha='center');A.text(.62,.44,'this calibration',fontsize=7.5,ha='center')
axs[0].set_ylabel('$a_{\\max}$');fig.tight_layout();fig.savefig(os.path.join(out,'fig3_region.pdf'),metadata=meta)
open(os.path.join(out,'fig3_region.txt'),'w').write('# pool (0 with the widowed), r/delta, largest a_max covered by Corollary 1\n'+'\n'.join(rows)+'\n')
