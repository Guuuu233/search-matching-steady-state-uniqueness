"""Checks that each certificate exits with 0 when it verifies and with a non-zero code when a claim is false.
Works on copies in a temporary directory, in which one constant is changed so that the statement is wrong.  python3 -I test_failure_modes.py"""
import os,shutil,subprocess,sys,tempfile
here=os.path.dirname(os.path.abspath(__file__))
STUB="import sys\nprint('%s a_max in [%s,%s], r/delta in [%s,%s]: VERIFIED | stub'%tuple(sys.argv[1:6]));sys.exit(sys.argv[2:5]==['0.44','0.62','1.2'])\n"
def run(f,args=(),old=None,new=None,py=(),stub=None):
    d=tempfile.mkdtemp();args=[os.path.join(d,'out') if a=='OUT' else a for a in args]
    for x in os.listdir(here):
        if x.endswith(('.py','.json','.txt')): shutil.copy(os.path.join(here,x),d)
    if old is not None:
        p=os.path.join(d,f);t=open(p).read()
        for a,b in (zip(old,new) if isinstance(old,tuple) else ((old,new),)):
            if t.count(a)<1: raise SystemExit('pattern not found: '+a)
            t=t.replace(a,b)
        open(p,'w').write(t)
    if stub: open(os.path.join(d,'certify_marriage.py'),'w').write(stub)
    r=subprocess.run([sys.executable,'-I',*py,os.path.join(d,f),*args],capture_output=True,text=True);shutil.rmtree(d)
    o,e=[(x.strip().splitlines() or [''])[-1] for x in (r.stdout,r.stderr)]
    return r.returncode,(e.split(':')[0] if e.startswith('NOT CERTIFIED') else o or e)[:70]
T=[('certify_labor, as is',0,run,('certify_labor.py',)),
('certify_labor, cap .66 replaced by .72',1,run,('certify_labor.py',(),"a='.66'","a='.72'")),
('certify_application, amax .50 (not certifiable)',1,run,('certify_application.py',('incl. widowed','.50','1.3','1.4'))),
('certify_application, W used below its bound',1,run,('certify_application.py',('incl. widowed','.30','1.3','1.4'),'float(Wb)*1.0002+1e-4','float(Wb)*.999')),
('certify_application, false R bound, python -O',1,run,('certify_application.py',('incl. widowed','.30','1.3','1.4'),'R*1.00001+1e-6','R*.99',('-O',))),
('certify_cor3, W* raised by 1 percent',1,run,('certify_cor3.py',(),"mpf('.999')","mpf('1.01')")),
('certify_examples, sigma moved outside the range',1,run,('certify_examples.py',(),"q('5.0011')","q('5.05')")),
('certify_examples, wrong ordering of G0 values',1,run,('certify_examples.py',(),"'100.01','100.05'","'100.05','100.01'")),
('certify_logistic, abar .970 replaced by .975',1,run,('certify_logistic.py',(),"'.970'","'.975'")),
('certify_logistic, output bound 3.47 replaced by 3.48',1,run,('certify_logistic.py',(),"'3.47'","'3.48'")),
('certify_marriage, one small block',0,run,('certify_marriage.py',('incl','.40','.405','1.0','1.05'))),
('certify_marriage, a_max .68 (beyond the thresholds)',1,run,('certify_marriage.py',('incl','.68','.681','1.0','1.01'))),
('certify_marriage, slope test made false',1,run,('certify_marriage.py',('incl','.40','.4001','1.0','1.001'),('slope = 1 + (','depth >= 14'),('slope = -1 + (','depth >= 3'))),
('certify_three_states, H above 3+2 sqrt 2',1,run,('certify_three_states.py',(),"H = fmpq(*d['H'])","H = fmpq(*d['H']) + fmpq(1, 10)")),
('certify_three_states, flows changed after state 1 was found',1,run,('certify_three_states.py',(),"m / e['h'][k]\n    return [c","m / e['h'][k] * (1 + arb(2) ** -30)\n    return [c")),
('run_marriage, a block that is not verified',1,run,('run_marriage.py',('OUT','2'),None,None,(),STUB))]
bad=0
for n,want,f,a in T:
    c,l=f(*a);ok=(c==0)==(want==0) and (': VERIFIED' in l or l=='VERIFIED' if want==0 else any(w in l for w in ('FAILED','NOT ALL VERIFIED','NOT VERIFIED','NOT CERTIFIED','not converge','is not below')));bad+=not ok;print('%-60s exit %d  %s  | %s'%(n,c,'as expected' if ok else 'UNEXPECTED',l),flush=True)
print('ALL AS EXPECTED' if not bad else 'PROBLEM');sys.exit(1 if bad else 0)
