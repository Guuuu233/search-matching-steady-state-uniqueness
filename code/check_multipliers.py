"""Floating-point cross-checks of the analytic proofs in Appendix A (nothing here is part of a proof).
  python3 -I check_multipliers.py [N]       N random points per case, default 1000000
1. Theorem 3: the pairwise form E is nonnegative at the bound H* and takes negative values 2 percent above it.
2. The identity (A8) behind Theorem 4.
3. The inequality (A13) for one choice of the grid."""
import sys
import numpy as np
rng = np.random.default_rng(1)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1000000
bad = 0


def Hstar(t):
    q = 2 * np.sqrt(t) / (1 + t)
    return (q + np.sqrt(1 + q * q)) ** 2


def E(v, p, a, b, g, n):
    chi, psi, P, Q = a * v, b * v - p, p.sum(0), v.sum(0)
    return chi.sum(0) * P - n * (chi[0] * v[1] + chi[1] * v[0]) + psi.sum(0) * (Q - g * P)


print('1. smallest E/(v^2+P^2) over %d points, at H* and at 1.02 H*' % N)
for t in (2., 2.4, 3., 4., 6., 20.):
    res = []
    for factor in (1., 1.02):
        H = Hstar(t) * factor
        R, S = np.sqrt(H), 2 * np.sqrt(H) / (1 + H)
        v = rng.normal(size=(2, N)) * 10 ** rng.uniform(-2, 2, (2, N))
        P = rng.normal(size=N) * 10 ** rng.uniform(-2, 2, N)
        half = N // 2
        v[1, :half] = v[0, :half] * np.exp(rng.normal(size=half) * .5)
        P[:half] = v[0, :half] * rng.uniform(.8, 3, half)
        d = rng.normal(size=N) * 10 ** rng.uniform(-3, 4, N)
        p = np.array([P / 2 + d, P / 2 - d])
        plus = p * v > 0
        a, b = np.where(plus, 1, 1 / t), np.where(plus, 2 * S, (1 + 1 / t) * S)
        res.append(min((E(v, p, a, b, g, n) / (v[0] ** 2 + v[1] ** 2 + P ** 2)).min() for g, n in ((R, 1 / R), (1 / R, R), (1 / R, 1 / R))))
    ok = res[0] > -1e-9 and res[1] < -1e-5
    bad += not ok
    print('  t=%-4g H*=%.4f  %s' % (t, Hstar(t), 'as expected' if ok else 'UNEXPECTED %s' % res))

R0 = 1 + np.sqrt(2)
v, w, f, phi = rng.normal(size=(4, 2, 1000))
p, psi = (v + w) / np.sqrt(2), phi / np.sqrt(2)
V, om, al = v.sum(0), w.sum(0), f - phi
Y, La, De = al.sum(0), phi.sum(0), (f[0] - f[1]) * (v[0] - v[1])


def form(g, n):
    return f.sum(0) * p.sum(0) - n * (f[0] * v[1] + f[1] * v[0]) + psi.sum(0) * (V - g * p.sum(0))


r2 = np.sqrt(2)
e = max(abs(2 * form(R0, 1 / R0) - (Y * V + (r2 - 1) * De + om * (r2 * Y - La))).max(),
        abs(2 * form(1 / R0, R0) - (-Y * V + (r2 + 1) * De + om * (r2 * Y + La))).max())
bad += not e < 1e-11
print('2. identities before (A8): largest error below 1e-11: %s' % (e < 1e-11))

t, L, eps, kap, lam = 2., 30., .05, .01, 2e-4
tau = lam * eps / ((1 + r2) * (2 * L + 3))
e1 = eps + tau
left = (1 - lam) * (2 * L - 6) / (2 * L + 3)
right = 2 * lam / kap + 2 * e1 / (2 * eps - kap / 2) / (t * (1 - kap) - (t + 1) * e1)
bad += not left > right
print('3. (A13) with t=2, L=30, eps=.05, kappa=.01, lambda=2e-4: %.3f <= %.3f is false' % (left, right))
print('ALL AS EXPECTED' if not bad else 'PROBLEM')
sys.exit(1 if bad else 0)
