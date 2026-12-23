"""Checks that each certificate exits with 0 when it verifies and with a non-zero code when a claim is false.
Works on copies in a temporary directory, in which one constant is changed so that the statement is wrong.  python3 -I test_failure_modes.py"""
import os,shutil,subprocess,sys,tempfile
here=os.path.dirname(os.path.abspath(__file__))
def run(f,args=(),old=None,new=None,py=()):
    d=tempfile.mkdtemp()
    for x in os.listdir(here):
        if x.endswith(('.py','.json')): shutil.copy(os.path.join(here,x),d)
    if old is not None:
        p=os.path.join(d,f);t=open(p).read()
        if t.count(old)<1: raise SystemExit('pattern not found: '+old)
        open(p,'w').write(t.replace(old,new))
    r=subprocess.run([sys.executable,'-I',*py,os.path.join(d,f),*args],capture_output=True,text=True);shutil.rmtree(d)
    return r.returncode,((r.stdout+r.stderr).strip().splitlines() or [''])[-1][:70]
T=[('certify_labor, as is',0,run,('certify_labor.py',)),
('certify_labor, cap .66 replaced by .72',1,run,('certify_labor.py',(),"a='.66'","a='.72'")),
('certify_application, amax .50 (not certifiable)',1,run,('certify_application.py',('incl. widowed','.50','1.3','1.4'))),
('certify_application, W used below its bound',1,run,('certify_application.py',('incl. widowed','.30','1.3','1.4'),'float(Wb)*1.0002+1e-4','float(Wb)*.999')),
('certify_application, false R bound, python -O',1,run,('certify_application.py',('incl. widowed','.30','1.3','1.4'),'R*1.00001+1e-6','R*.99',('-O',))),
('certify_cor3, W* raised by 1 percent',1,run,('certify_cor3.py',(),"mpf('.999')","mpf('1.01')")),
('certify_examples, sigma moved outside the range',1,run,('certify_examples.py',(),"q('5.0011')","q('5.05')")),
('certify_examples, wrong ordering of G0 values',1,run,('certify_examples.py',(),"'100.01','100.05'","'100.05','100.01'"))]
bad=0
for n,want,f,a in T:
    c,l=f(*a);ok=(c==0)==(want==0) and (l=='VERIFIED' if want==0 else l in ('FAILED','NOT ALL VERIFIED','SOME CHECK FAILED') or l.startswith('CHECK FAILED'));bad+=not ok;print('%-50s exit %d  %s  | %s'%(n,c,'as expected' if ok else 'UNEXPECTED',l),flush=True)
print('ALL AS EXPECTED' if not bad else 'PROBLEM');sys.exit(1 if bad else 0)
