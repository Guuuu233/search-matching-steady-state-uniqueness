"""Proposition 3, second verification with binary64 matrix products and a priori rounding bounds (docs/ERROR_BOUNDS.md, part 2).
  python3 -I certify_three_states_fp.py [example_threestates.json]
Same data and equations as certify_three_states.py.  Residuals in 160-bit ball arithmetic; the bound of I-YDJ uses doubles.
Standard output contains only verified statements; the bounds themselves, which depend on the BLAS library, go to standard error.
"""
import sys, os, json
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from flint import arb, ctx, fmpq
ctx.prec = 160
EPS = 2. ** -53
TINY = 2. ** -240
ETA_MAX, Q_MAX, GAP = 1e-25, 1e-4, .0036                          # bounds that are verified and printed


def need(condition, text):
    if not condition:
        raise SystemExit('NOT CERTIFIED: ' + text)


def load(name):
    d = json.load(open(name))

    def F(a):
        return np.array([float.fromhex(x) for x in a])
    I, J = np.array(d['pairs']).T
    e = dict(u=F(d['u']), I=I, J=J, M=np.array([F(d['M1']), F(d['M2'])]), Hq=fmpq(*d['H']))
    e['h'] = np.array([d['H'][0] / d['H'][1], 1.])
    s, o = np.zeros(len(e['u'])), I != J
    m = (e['M'] / e['h'][:, None]).sum(0)
    np.add.at(s, I, m)
    np.add.at(s, J[o], m[o])
    e['w0'] = s / (2 * e['u'])
    return e, [(F(x['y']), F(x['w'])) for x in d['states']]


def residual(e, y, w, yl, wl):
    """f and g of the listed flows at the centre (y+yl, w+wl), as balls"""
    N = len(y)
    h = [arb(e['Hq']), arb(1)]
    u = [arb(float(x)) for x in e['u']]
    y = [arb(float(a)) + arb(float(b)) for a, b in zip(y, yl)]
    w = [arb(float(a)) + arb(float(b)) for a, b in zip(w, wl)]
    l, w0 = list(u), [arb(0)] * N
    f, g = [x * z.exp() for x, z in zip(u, y)], [arb(0)] * N
    for q, (i, j) in enumerate(zip(e['I'].tolist(), e['J'].tolist())):
        for k in (0, 1):
            if e['M'][k, q] == 0:
                continue
            m0 = arb(float(e['M'][k, q]))
            m = m0 * (y[i] + y[j] - h[k] * (w[i] + w[j])).exp()
            for x in ((i,) if i == j else (i, j)):
                l[x] += m0
                w0[x] += m0 / h[k]
                f[x] += m
                g[x] -= m / h[k]
    return [a - b for a, b in zip(f, l)], [y[i].exp() * (w0[i] + 2 * u[i] * w[i]) + g[i] for i in range(N)]


def jacobian(e, y, w, sizes=False):
    """sparse Jacobian in doubles; with sizes=True the sums of the sizes of the summands of each entry"""
    I, J, h = e['I'], e['J'], e['h'][:, None]
    N, off, s = len(y), e['I'] != e['J'], 1. if sizes else -1.
    Mk = e['M'] * np.exp(y[I] + y[J] - h * (w[I] + w[J]))
    m, n, k = Mk.sum(0), (Mk / h).sum(0), (Mk * h).sum(0)
    ue, b = e['u'] * np.exp(y), np.arange(N)
    W = e['w0'] + w
    if sizes:
        W = abs(W) + 1
    r, c, x = [2 * b, 2 * b + 1, 2 * b + 1], [2 * b, 2 * b + 1, 2 * b], [ue, 2 * ue, 2 * ue * W]
    for X, Y, q in ((I, J, np.ones(len(I), bool)), (J, I, off)):
        X, Y = X[q], Y[q]
        for Z in (X, Y):
            r += [2 * X, 2 * X, 2 * X + 1, 2 * X + 1]
            c += [2 * Z, 2 * Z + 1, 2 * Z, 2 * Z + 1]
            x += [m[q], s * k[q], s * n[q], m[q]]
    return sp.csc_matrix((np.concatenate(x), (np.concatenate(r), np.concatenate(c))), shape=(2 * N, 2 * N))


def certify(e, y, w):
    N = len(y)
    n = 2 * N
    yl, wl = np.zeros(N), np.zeros(N)                             # the centre is y+yl, w+wl
    for it in range(8):
        if it < 3:
            J = jacobian(e, y, w)
            d = 1 / np.asarray(abs(J).max(1).todense()).ravel()
            Y = la.inv((sp.diags(d) @ J).toarray())
        f, g = residual(e, y, w, yl, wl)
        r = np.array([float(x.mid()) for p in zip(f, g) for x in p])
        rr = np.array([float(x.rad()) for p in zip(f, g) for x in p])
        s = -(Y @ (d * r))
        if it >= 3 and abs(s).max() < 1e-20:
            break
        need(it < 7, 'refinement did not converge')
        a, b = y + yl + s[::2], w + wl + s[1::2]
        if it < 3:
            yl, wl, y, w = np.zeros(N), np.zeros(N), a, b
        else:
            yl, wl = yl + s[::2], wl + s[1::2]
    need(2 * abs(y).max() + 12 * abs(w).max() < .5 and e['h'].max() < 6 and n < 5000, 'ranges')
    Js = (sp.diags(d) @ jacobian(e, y, w)).tocsc()
    S = sp.diags(d) @ jacobian(e, y, w, True)
    aY, col = abs(Y), int(np.diff(Js.indptr).max())
    Yd = (aY @ d).max() * 1.001
    # (C1) residual
    eta = (abs(s) + (2 * n + 10) * EPS * 1.01 * (aY @ (d * abs(r))) + aY @ (d * rr) * 1.01).max() * 1.001 + Yd * n * TINY * 8
    # (C2)-(C4) defect of the approximate inverse
    P = (Js.T @ Y.T).T
    K = ((S.T @ aY.T).T).sum(1).max() * 1.001
    rel = (400 + 4 * col) * EPS + 2 * abs(yl).max() + 14 * abs(wl).max()
    A = abs(np.eye(n) - P).sum(1).max() * 1.001 + K * rel + Yd * n * TINY * 160
    for rho in (4 * eta, 1e-20, 1e-16, 1e-14, 1e-13, 1e-12):
        q = A + K * (np.expm1(14 * rho) + rho) * 1.001
        if q < Q_MAX and eta < ETA_MAX and eta <= rho * (1 - q):
            print('  eta < %g, contraction factor < %g: exactly one steady state in the ball' % (ETA_MAX, Q_MAX), flush=True)
            print('  |Y D F| <= %.2e, |I - Y D J| <= %.2e, | |Y| D S | <= %.2e, radius <= %.2e, contraction factor <= %.2e, col %d'
                  % (eta, A, K, rho, q, col), file=sys.stderr, flush=True)
            return y, w, rho + abs(yl).max() + abs(wl).max()
    need(False, 'eta %.2e, A %.2e, K %.2e' % (eta, A, K))


def main(name):
    e, states = load(name)
    N, H = len(e['u']), e['Hq']
    need((H - 3) ** 2 < 8 and H > 3 and (e['u'] > 0).all() and (e['M'] >= 0).all(), 'data')
    print('types %d, listed pairs %d, hazard rates 1 and H = %s < 3+2 sqrt 2, r = 0' % (N, len(e['I']), H))
    out = [(np.zeros(N), np.zeros(N), 0.)] + [certify(e, y, w) for y, w in states]
    for i in range(len(out)):
        for j in range(i):
            D = abs(out[i][0] - out[j][0]).max() - out[i][2] - out[j][2]
            need(D > GAP, 'states %d and %d not separated' % (j, i))
            print('states %d and %d: ln u differs by more than %g for some type' % (j, i, GAP))
    need(len(out) == 3, '%d steady states' % len(out))
    print('CERTIFIED: %d distinct steady states' % len(out))


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'example_threestates.json'))
