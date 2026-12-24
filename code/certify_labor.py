"""Section 7: U=V, gamma=1/2, logistic shocks, job-finding rate .45, separation .034, discount .004 a month.
Theorem 5 applies at any steady state in which no realised acceptance probability exceeds .66 (interval arithmetic)."""
import os,sys
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from mpmath import iv,mpf,mp
import certify_cor3 as cc
a='.66';R=iv.mpf('.038')/iv.mpf('.034');W=cc.cert(a,R,'2',mpf('.99'));cc.need(W is not None,'positive definiteness')
lo=iv.mpf('.45')/iv.mpf('.038');up=lo*cc.M(iv.mpf([iv.mpf(a).a,iv.mpf(a).b]))      # W=phi/(r+delta) E[m], 1<=m(alpha)<=m(.66)
print('W/s between',mp.nstr(mpf(lo.a),5),'and',mp.nstr(mpf(up.b),5),'; matrix N positive definite up to W/s =',W[0])
ok=up.b<iv.mpf(W[0]).a;print('VERIFIED' if ok else 'FAILED');sys.exit(0 if ok else 1)
