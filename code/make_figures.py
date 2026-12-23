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
# ---------- Figure 1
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
fig.tight_layout();fig.savefig(os.path.join(out,'fig1_multiplicity.pdf'),metadata=meta)
print('crossings at rho =',np.round(np.exp(lr[i]),3))
# ---------- Figure 2
import certify_application as ca,application_table as at
from mpmath import mpf
am=np.linspace(.02,.7,69);rd=np.linspace(0,2,21);Z=np.zeros((len(rd),len(am)))
for a,q in enumerate(rd):
    ab0=at.abar(1+q)
    for b,A in enumerate(am):
        ab,Wb,_=ca.cell('incl. widowed','%.4f'%A,ca.iv.mpf('%.4f'%(1+q)));ab=float(ab);k=0
        if ab<ab0: k=1
        if k and ca.opt(ab,1+q,[(q+1.5+.9*(1+q)**.5,.8),(q+1.3,.5)])[0]>float(Wb): k=2
        Z[a,b]=k
fig,ax=plt.subplots(figsize=(4.6,2.9));ax.contourf(am,rd,Z,levels=[-.5,.5,1.5,2.5],colors=['1','.86','.68'])
ax.plot([.02,.3,.3],[2,2,0],'k',lw=1.3);ax.plot([.3,.4,.4,.3],[2,2,1.3,1.3],'k',lw=1.3);ax.axhline(1.36,color='.35',lw=.7,ls=':');ax.text(.685,1.39,'$r=.05$',ha='right',fontsize=8,color='.2')
ax.text(.12,.9,'both',fontsize=8);ax.text(.50,.2,'quadratic\nonly',fontsize=8,ha='center');ax.text(.625,.6,'not covered',fontsize=8,ha='center')
ax.set_xlim(.02,.7);ax.set_ylim(0,2);ax.set_xlabel('$a_{\\max}$');ax.set_ylabel('$r/\\delta$');fig.tight_layout();fig.savefig(os.path.join(out,'fig2_region.pdf'),metadata=meta)
np.savetxt(os.path.join(out,'fig2_region.txt'),Z[::-1],fmt='%d',header='rows r/delta=2,...,0; columns amax=.02,.03,...,.70; 0 not covered, 1 quadratic meetings, 2 both')
