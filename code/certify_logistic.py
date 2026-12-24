"""Corollary 1 (logistic shocks, gamma=1/2): ball-arithmetic proof of the thresholds abar.

With A(T)=alpha, a logistic shock of scale 1 has h=1-alpha and m=-ln(1-alpha)/alpha.  For constants (a, b+, b-, theta) the
program checks conditions 1-3 of Theorem 2 for all alpha in (0,abar] and all t=2(1+r/delta) in a cell, by bisection in alpha.

  python3 -I certify_logistic.py            verify Table 1 and the 40 cells covering r/delta in [0,2]
  python3 -I certify_logistic.py search q   floating-point search for abar and constants at r/delta=q (not part of the proof)
"""
import sys, os, math
from flint import arb, ctx
ctx.prec = 80
HERE = os.path.dirname(os.path.abspath(__file__))

# r/delta, abar, (a, b+, b-, theta), bound on f/s (rounded down)
TABLE = [
    (0.0, '.970', ('1.15563', '0.80054', '1.04652', '0.3593'), '3.47'),
    (0.2, '.953', ('1.24528', '0.86153', '1.00981', '0.37316'), '3.00'),
    (0.5, '.927', ('1.11595', '0.83894', '0.93275', '0.37531'), '2.54'),
    (1.0, '.888', ('1.5307', '0.84017', '0.72243', '0.32134'), '2.07'),
    (2.0, '.822', ('1.24504', '0.99344', '0.83642', '0.42227'), '1.52'),
]


PAD = arb(0, 2. ** -50)                                           # more than the distance of a decimal in [0,8] to its double


def hull(lo, hi):
    """a ball containing [lo,hi], endpoints given as doubles"""
    return arb(lo).union(arb(hi))


def pair_conditions(alpha_lo, alpha_hi, t, constants):
    """conditions 1-3 of Theorem 2 on a whole interval of alpha; True only if proved"""
    a_plus, b_plus, b_minus, theta = constants
    a_minus = 1 / t
    al = hull(alpha_lo, alpha_hi)
    if alpha_hi <= .02:                                  # m = 1 + alpha/2 + r, |r| <= alpha^2/(3(1-alpha))
        m = 1 + al / 2 + arb(0, 1) * al * al / (3 * (1 - al))
    else:                                                # m is increasing in alpha
        lo, hi = arb(alpha_lo), arb(alpha_hi)
        m = (-(1 - lo).log() / lo).union(-(1 - hi).log() / hi)
    g, n = (1 - al) / theta, theta * m
    c_plus, c_minus = 1 - a_plus + g * b_plus, 1 - a_minus + g * b_minus
    D_plus, D_minus = 4 * g * b_plus - c_plus * c_plus, 4 * g * b_minus - c_minus * c_minus
    kappa = b_plus + b_minus - n * (a_plus + a_minus)
    K = 2 * g * kappa - c_plus * c_minus
    if not (a_plus > a_minus and D_plus > 0 and D_minus > 0 and c_minus > 0 and b_minus - n * a_minus / 2 > 0
            and D_plus - 2 * g * n * a_plus > 0):
        return False
    s = (D_plus * D_minus).sqrt()
    if not K + s > 0:
        return False
    return bool(s - K > 0) or (bool(D_plus * c_minus - 2 * K * c_plus > 0) and bool(2 * (b_plus * b_minus).sqrt() - kappa > 0))


def certify(q_lo, q_hi, abar, constants):
    """True if the conditions hold for all alpha in (0,abar] and all r/delta in [q_lo,q_hi]"""
    z = [arb(x) for x in constants]
    if not (all(x > 0 for x in z) and q_lo <= q_hi):
        return False, 0
    t = 2 * (1 + hull(q_lo, q_hi) + PAD)
    ab = math.nextafter(float(abar), 1)
    if not arb(ab) >= arb(abar):
        return False, 0
    todo = [(0., .02)] + [(.02 + (ab - .02) * i / 40, .02 + (ab - .02) * (i + 1) / 40) for i in range(39)] \
        + [(.02 + (ab - .02) * 39 / 40, ab)]
    boxes = 0
    while todo:
        a, b = todo.pop()
        boxes += 1
        if pair_conditions(a, b, t, z):
            continue
        if b - a < 1e-7:
            return False, boxes
        todo += [(a, (a + b) / 2), ((a + b) / 2, b)]
    return True, boxes


def read_cells():
    """rows (q_lo, q_hi, abar, constants) of logistic_cells.txt; checks that they cover [0,2] without gaps"""
    rows = []
    with open(os.path.join(HERE, 'logistic_cells.txt')) as f:
        for line in f:
            x = line.split()
            if x and x[0] != '#':
                rows.append((float(x[0]), float(x[1]), x[2], tuple(x[3:7])))
    if rows[0][0] != 0 or rows[-1][1] < 2 or any(rows[i][1] < rows[i + 1][0] for i in range(len(rows) - 1)):
        raise SystemExit('logistic_cells.txt does not cover [0,2]')
    return rows


def main():
    bad = 0
    print('Table 1: thresholds for the static acceptance probability, gamma=1/2')
    for q, abar, z, fs in TABLE:
        ok, boxes = certify(q, q, abar, z)
        x = arb(abar)
        ok = ok and bool((x / (1 - x)).log() > arb(fs)) and bool((x / (1 - x)).log() < arb(fs) + arb('0.01'))
        bad += not ok
        print('  r/delta=%.1f  abar=%s  sup f/s < %s  %s' % (q, abar, fs, 'VERIFIED' if ok else 'FAILED'))
    print('Cells covering r/delta in [0,2]')
    rows = read_cells()
    for q0, q1, abar, z in rows:
        ok, boxes = certify(q0, q1, abar, z)
        bad += not ok
        print('  [%.4f,%.4f]  abar=%s  %s' % (q0, q1, abar, 'VERIFIED' if ok else 'FAILED'))
    print('%d thresholds and %d cells: %s' % (len(TABLE), len(rows), 'ALL VERIFIED' if not bad else '%d FAILED' % bad))
    return 1 if bad else 0


def search(q):
    """bisection for the largest abar at which Nelder-Mead finds constants with positive margins"""
    import numpy as np
    from scipy.optimize import minimize
    t = 2 * (1 + q)

    def margin(z, ab, N=80):
        if min(z) <= 0:
            return -9
        ap, bp, bm, th = z
        am = 1 / t
        al = np.r_[1e-9, np.linspace(ab / N, ab, N)]
        g, n = (1 - al) / th, -th * np.log1p(-al) / al
        cp, cm = 1 - ap + g * bp, 1 - am + g * bm
        Dp, Dm = 4 * g * bp - cp ** 2, 4 * g * bm - cm ** 2
        kappa = bp + bm - n * (ap + am)
        K = 2 * g * kappa - cp * cm
        s = np.sqrt(np.maximum(Dp, 0) * np.maximum(Dm, 0))
        third = np.maximum(s - K, np.minimum(Dp * cm - 2 * K * cp, 2 * np.sqrt(bp * bm) - kappa))
        return min(bm - n.max() * am / 2, (Dp - 2 * g * n * ap).min(), Dp.min(), Dm.min(), cm.min(), ap - am,
                   (K + s).min(), third.min())
    starts = [np.r_[a, b, th] for a in (.8, 1., 1.16) for b in ((1.45, 1.1), (1., .7), (.7, .93), (2., 1.5)) for th in (.3, .45, .6)]

    def best(ab, warm):
        for s in ([warm] if warm is not None else []) + starts:
            r = minimize(lambda z: -margin(z, ab), s, method='Nelder-Mead', options=dict(maxiter=1000, xatol=1e-7, fatol=1e-10))
            if -r.fun > 1e-4:
                return r.x
    lo, hi, x = .5, .985, None
    for _ in range(12):
        ab = (lo + hi) / 2
        y = best(ab, x)
        lo, hi, x = (lo, ab, x) if y is None else (ab, hi, y)
    print('r/delta=%g: abar about %.4f with constants' % (q, lo), np.round(x, 5))
    return 0


if __name__ == '__main__':
    sys.exit(search(float(sys.argv[2])) if sys.argv[1:2] == ['search'] else main())
