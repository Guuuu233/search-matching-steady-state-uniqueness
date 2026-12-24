"""Cross-check of certify_marriage.py: on very small boxes the interval bound of d ln G/d ln rho must agree with a separate
floating-point computation (SciPy, original equations, finite differences in rho).   python3 -I check_marriage_slopes.py"""
import sys, os, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flint import arb
from scipy.optimize import fsolve
import certify_marriage as D
N = np.array(D.COUPLES) / 1e5


def calibrate(pool, a, R):
    ux, uy = [np.array(z) / 1e5 for z in D.POOL[pool]]
    X = N / np.outer(ux, uy)
    rho = X.max() / a
    al = X / rho
    S = -np.log(1 - al)
    wx, wy = rho / (2 * R) * S @ uy, rho / (2 * R) * S.T @ ux
    return wx[:, None] + wy + np.log(al / (1 - al)), ux + N.sum(1), uy + N.sum(0), rho, np.r_[np.log(ux), np.log(uy), wx, wy]


def F(z, f, lx, ly, rho, R):
    ux, uy, wx, wy = np.exp(z[:2]), np.exp(z[2:4]), z[4:6], z[6:8]
    T = wx[:, None] + wy
    A, S = 1 / (1 + np.exp(T - f)), np.logaddexp(0, f - T)
    return np.r_[ux - lx + rho * ux * (A @ uy), uy - ly + rho * uy * (A.T @ ux), R * wx - rho / 2 * S @ uy, R * wy - rho / 2 * S.T @ ux]


def ln_G(z, rho):
    u = np.exp(z[:4])
    return math.log(rho) + .5 * math.log(u[:2].sum() * u[2:].sum())


bad = 0
for pool, a, q in (('incl', .6, .1), ('incl', .45, 1.35), ('excl', .5, .02), ('excl', .56, 1.)):
    S = D.prepare(pool, a, a + 1e-9, q, q + 1e-9)
    f, lx, ly, rho0, z0 = calibrate(pool, a, 1 + q)
    for k in (-.6, 0., 1.):
        rho = rho0 * math.exp(k)

        def solve(r, z):
            return fsolve(F, z, args=(f, lx, ly, r, 1 + q), xtol=1e-12)
        z, e = solve(rho, z0), 1e-4
        slope = (ln_G(solve(rho * math.exp(e), z), rho * math.exp(e)) - ln_G(solve(rho * math.exp(-e), z), rho * math.exp(-e))) / (2 * e)
        p, m = S['par'], S['par_mid']
        t = arb(rho).log() + arb(0, 1e-7)
        ok, s, _ = D.box((*p[:3], t.exp(), p[3]), (*m[:3], arb(rho), m[3]), z, S['dfa'], S['dfR'],
                         (arb(0, 1e-7), S['da'], S['dR']))
        good = ok and abs(s - slope) < 2e-4 and S['x0'] < math.log(rho) < S['x1']
        bad += not good
        print('%s a_max=%.2f r/delta=%.2f ln(rho/rho0)=%4.1f  slope %.3f  %s' % (pool, a, q, k, slope, 'agrees' if good else 'DIFFERS %.6f' % s))
sys.exit(1 if bad else 0)
