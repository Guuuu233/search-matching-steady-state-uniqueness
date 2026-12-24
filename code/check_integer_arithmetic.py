"""Test of the integer matrix arithmetic of certify_three_states.py against exact integers of Python on random sparse matrices, with
entries up to the largest sizes that the program admits.   python3 -I check_integer_arithmetic.py [number of cases, default 200]
For each case the row-sum bound of |I-YJ| must be at least the exact value and exceed it by less than n 2^-47, and the bound of |Y|v must be
at least the exact value.  The largest admissible entries of the table of widths in docs/ERROR_BOUNDS.md are tested in the same way, and
inputs just beyond each limit must be refused."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import numpy as np
from flint import arb
import certify_three_states as C
rng = np.random.default_rng(5)
cases, bad, done = int(sys.argv[1]) if len(sys.argv) > 1 else 200, 0, 0


def exact(x):
    """an exact ball as a fraction"""
    m, e = x.mid().man_exp()
    return Fr(int(m)) * Fr(2) ** int(e)


def compare(Yf, J, v):
    """True if both bounds are correct for Y, the integer Jacobian {(i,j): entry} and v"""
    n = len(Yf)
    Y = C.Inverse(Yf)
    rows, cols = [np.array(x) for x in zip(*sorted(J))]
    got = exact(Y.defect(rows, cols, [J[k] for k in sorted(J)], n))
    Yi = [[int(x) for x in r] for r in Y.Y]
    true = max(sum(abs((1 << 90) * (i == j) - sum(Yi[i][k] * J.get((k, j), 0) for k in range(n))) for j in range(n)) for i in range(n))
    true = Fr(true, 1 << 90)
    return true <= got <= true + Fr(n, 1 << 47) and bound_ok(Y, Yi, v)


def bound_ok(Y, Yi, v):
    x = [exact(b) for b in v]
    vb = max(sum(abs(y) * b for y, b in zip(row, x)) for row in Yi) / (1 << 30)
    slack = max(sum(abs(y) for y in row) for row in Yi) * max(x) / (1 << 30) / (1 << 16)
    return vb <= exact(Y.bound(v)) <= vb + slack


for t in range(cases):
    n = int(rng.integers(2, 13))
    J = {(i, i): int(rng.choice([-1, 1])) * int(rng.integers(1 << 58, C.J_INT + 1)) for i in range(n)}
    for _ in range(int(rng.integers(0, 2 * n))):
        i, j = (int(k) for k in rng.integers(0, n, 2))
        if i != j:
            J[i, j] = int(rng.choice([-1, 1])) * int(rng.integers(0, 1 << int(rng.integers(1, 61))))
    dense = np.array([[J.get((i, j), 0) / 2. ** 60 for j in range(n)] for i in range(n)])
    if abs(np.linalg.det(dense)) < 1e-6:
        continue
    Yf = np.linalg.inv(dense) * (1 + rng.normal(size=(n, n)) * 10. ** -rng.uniform(1, 9))
    if t % 4 == 0:                                                # rounding of large entries
        Yf = Yf + float(1 << int(rng.integers(1, 20))) * rng.integers(-1, 2, (n, n)) * 2. ** -20
    try:
        done += 1
        bad += not compare(Yf, J, [arb(float(x)) for x in rng.uniform(0, 1, n) * 10. ** rng.uniform(-60, 3)])
    except SystemExit as e:
        done -= 1
        bad += 'too poor' not in str(e)

# limits: |Y| = 2^30, |J| = 2^60 + 1, leading part P_4 = +-255, many terms in a row of (B1)
big, one = 1 << 60, C.Y_REAL
limits = [compare(np.array([[s * one, -s * one], [0., 1.]]), {(0, 0): s * C.J_INT, (1, 0): s * (C.J_INT - (1 << 30)), (0, 1): s * big, (1, 1): s * big},
                  [arb(1), arb(2) ** -30]) for s in (1, -1)]
limits += [compare(np.array([[1.]]), {(0, 0): s * C.J_INT}, [arb(3)]) for s in (1, -1)]
limits += [compare(np.array([[y]]), {(0, 0): big}, [arb(3)]) for y in (5 - 2. ** -6, -3 + 2. ** -6)]
wide = C.Inverse(np.full((512, 512), -one))
limits += [bound_ok(wide, [[-C.Y_INT] * 512], [arb(1 - 2. ** -53)] * 512)]
two = [np.array([0, 1])] * 2
beyond = [lambda: C.Inverse(np.array([[np.nextafter(one, np.inf)]])), lambda: C.Inverse(np.array([[-np.nextafter(one, np.inf)]])),
          lambda: C.Inverse(np.array([[np.nan]])), lambda: C.Inverse(np.array([[np.inf]])),
          lambda: C.Inverse(np.zeros((C.N_MAX + 1, C.N_MAX + 1))),
          lambda: C.Inverse(np.eye(2)).defect(*two, [C.J_INT + 1, 1], 2), lambda: C.Inverse(np.eye(2)).defect(*two, [1, -C.J_INT - 1], 2),
          lambda: C.Inverse(np.eye(2)).defect(np.array([0, 0]), np.array([0, 0]), [1, 1], 2),
          lambda: C.Inverse(np.eye(2)).defect(np.array([0, 2]), np.array([0, 1]), [1, 1], 2),
          lambda: C.Inverse(np.array([[5.]])).defect(np.array([0]), np.array([0]), [big], 1),
          lambda: C.Inverse(np.array([[-3.5]])).defect(np.array([0]), np.array([0]), [big], 1),
          lambda: C.Inverse(np.eye(2)).bound([arb(1)])]
refused = 0
for make in beyond:
    try:
        make()
    except SystemExit:
        refused += 1
print('random cases with a wrong bound: %d' % bad)
print('cases at the limits of the table of widths with correct bounds: %d of %d' % (sum(limits), len(limits)))
print('inputs beyond a limit refused: %d of %d' % (refused, len(beyond)))
ok = not bad and done > cases // 2 and all(limits) and refused == len(beyond)
print('ALL AS EXPECTED' if ok else 'PROBLEM')
sys.exit(0 if ok else 1)
