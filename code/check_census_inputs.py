"""Recomputes the calibration inputs of Section 6 from the original tables (needs xlrd, openpyxl) and compares them with the numbers used
in certify_application.py and certify_marriage.py.   python3 -I check_census_inputs.py DIR
Download into DIR from www2.census.gov/programs-surveys/ :
 demo/tables/families/2022/cps-2022/tabfg3-all.xls
 demo/tables/educational-attainment/2022/cps-detailed-tables/table-2-2.xlsx (female), table-2-3.xlsx (male)
 acs/summary_file/2022/table-based-SF/data/1YRData/acsdt1y2022-b12501.dat
Definitions as in DATA.md: people without a degree are the published total minus those with a bachelor's degree or more; couples with one
graduate are obtained by subtraction.  Exit code 0 only if every number agrees with both programs."""
import ast, os, sys
import openpyxl, xlrd

HERE = os.path.dirname(os.path.abspath(__file__))
DIR = sys.argv[1]


def constants(program, *names):
    """literal constants of a program, read without running it"""
    found = {}
    for node in ast.parse(open(os.path.join(HERE, program)).read()).body:
        if isinstance(node, ast.Assign) and node.targets[0].__class__ is ast.Name and node.targets[0].id in names:
            found[node.targets[0].id] = ast.literal_eval(node.value)
    return [found[n] for n in names]


def couples():
    """Table FG3, thousands: rows husband (no BA, BA), columns wife (no BA, BA)"""
    s = xlrd.open_workbook(os.path.join(DIR, 'tabfg3-all.xls')).sheets()[0]
    section, v = None, {}
    for i in range(s.nrows):
        t = str(s.cell_value(i, 0)).strip()
        if 'EDUCATION' in t:
            section = t.strip('. ')
        elif t.startswith('.') and not t.startswith('..'):
            section = None
        if section and 'bachelor' in t.lower():
            v[section, t.strip('. ')] = int(s.cell_value(i, 1))
    husbands = v['EDUCATION OF HUSBAND', "Bachelor's degree or more"]
    wives = v['EDUCATION OF WIFE', "Bachelor's degree or more"]
    both = v['EDUCATION DIFFERENCE', "Both have bachelor's degree or more"]
    neither = v['EDUCATION DIFFERENCE', "Neither has bachelor's degree"]
    one = v['EDUCATION DIFFERENCE', "One has bachelor's degree, other has less"]
    return [[neither, wives - both], [husbands - both, both]], one


def singles(name):
    """Tables 2-2 and 2-3, all races, 25 years and over, thousands: {status: (total, five lower categories, BA or more)}"""
    rows = list(openpyxl.load_workbook(os.path.join(DIR, name)).active.iter_rows(values_only=True))
    g = {}
    for x in rows[:16]:
        t = str(x[0] or '').strip()
        if t in ('Widowed', 'Divorced', 'Never married') and t not in g:
            c = [int(y) for y in x[1:11]]
            g[t] = (c[0], sum(c[1:6]), sum(c[6:]))
    return g


N, one = couples()
total = sum(map(sum, N))
print('couples, thousands: neither %d, wife only %d, husband only %d, both %d; sum %d' % (*N[0], *N[1], total))
print('  published number with exactly one graduate: %d (by subtraction %d)' % (one, N[0][1] + N[1][0]))
tables = [singles('table-2-3.xlsx'), singles('table-2-2.xlsx')]                       # men, women
pool = {}
for label, status in (('incl', ('Widowed', 'Divorced', 'Never married')), ('excl', ('Divorced', 'Never married'))):
    pool[label] = ()
    for sex, g in zip(('men', 'women'), tables):
        t, low, high = (sum(g[k][i] for k in status) for i in range(3))
        pool[label] += ((t - high, high),)
        print('%-5s %s. widowed, thousands: total %d, BA or more %d, no BA = total minus BA %d   (sum of the lower categories %d)'
              % (sex, label, t, high, t - high, low))
for line in open(os.path.join(DIR, 'acsdt1y2022-b12501.dat')):
    if line.startswith('0100000US|'):
        married = int(line.split('|')[1 + 2 * 9])
print('women married in the last year: %d; separation rate %.6f a year' % (married, married / 1000 / total))

checks = []
used, P = constants('certify_application.py', 'N', 'POOL')
checks.append(('certify_application.py', used == N and all(P[k + '. widowed'] == pool[k] for k in pool)))
used, P = constants('certify_marriage.py', 'COUPLES', 'POOL')
checks.append(('certify_marriage.py', [list(r) for r in used] == N and all(tuple(map(tuple, P[k])) == pool[k] for k in pool)))
checks.append(('application_table.py (marriages)', 'de=%.3f/N.sum()' % (married / 1000) in open(os.path.join(HERE, 'application_table.py')).read()))
for name, ok in checks:
    print('same numbers as in %s: %s' % (name, ok))
ok = all(ok for _, ok in checks)
print('ALL INPUTS AGREE' if ok else 'INPUTS DIFFER')
sys.exit(0 if ok else 1)
