"""Recomputes the calibration inputs from the original tables (needs xlrd, openpyxl).  python3 -I check_census_inputs.py DIR
Download into DIR from www2.census.gov/programs-surveys/ :
 demo/tables/families/2022/cps-2022/tabfg3-all.xls
 demo/tables/educational-attainment/2022/cps-detailed-tables/table-2-2.xlsx (female), table-2-3.xlsx (male)
 acs/summary_file/2022/table-based-SF/data/1YRData/acsdt1y2022-b12501.dat"""
import sys,os,xlrd,openpyxl
d=sys.argv[1];s=xlrd.open_workbook(os.path.join(d,'tabfg3-all.xls')).sheets()[0];sec=None;v={}
for i in range(s.nrows):
    t=str(s.cell_value(i,0)).strip()
    if 'EDUCATION' in t: sec=t.strip('. ')
    elif t.startswith('.') and not t.startswith('..'): sec=None
    if sec and ("Bachelor's degree or more" in t or 'bachelor' in t.lower()): v[sec,t.strip('. ')]=s.cell_value(i,1)
hb=v['EDUCATION OF HUSBAND',"Bachelor's degree or more"];wb=v['EDUCATION OF WIFE',"Bachelor's degree or more"];both=v['EDUCATION DIFFERENCE',"Both have bachelor's degree or more"];nei=v['EDUCATION DIFFERENCE',"Neither has bachelor's degree"]
print('couples (husband,wife): none,none %d; none,BA %d; BA,none %d; BA,BA %d; reported one-only total %d'%(nei,wb-both,hb-both,both,v['EDUCATION DIFFERENCE',"One has bachelor's degree, other has less"]))
for sex,fn in (('men','table-2-3.xlsx'),('women','table-2-2.xlsx')):
    r=[x for x in openpyxl.load_workbook(os.path.join(d,fn)).active.iter_rows(values_only=True)];g={}
    for x in r[:16]:
        t=str(x[0] or '').strip()
        if t in ('Widowed','Divorced','Never married') and t not in g: g[t]=[float(y) for y in x[1:11]]
    for lab,k in (('incl. widowed',('Widowed','Divorced','Never married')),('excl. widowed',('Divorced','Never married'))): print(sex,lab,'no BA %d, BA %d'%(sum(sum(g[j][1:6]) for j in k),sum(sum(g[j][6:]) for j in k)),'(total column %d)'%sum(g[j][0] for j in k))
for l in open(os.path.join(d,'acsdt1y2022-b12501.dat')):
    if l.startswith('0100000US|'): print('women married in the last year:',l.split('|')[1+2*9])
