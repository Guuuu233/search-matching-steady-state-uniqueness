"""Section 6: with meetings sigma*sqrt(UV) the calibrated marriage market has exactly one steady state, for every a_max in
[a0,a1] and every r/delta in [q0,q1].

  python3 -I certify_marriage.py POOL a0 a1 q0 q1 [wa wq]     POOL = incl (with the widowed) or excl (without)

The set of all (a_max, r/delta, ln rho) that matter is covered by boxes.  For a parameter cell:
 (1) the largest static acceptance A_xy(0) is below a certified threshold, so steady states with quadratic meetings are unique
     for every rho (Corollary 1, thresholds re-verified here; or Corollary 2, formula phi);
 (2) every steady state has rho = sigma/sqrt(UV) between sigma/sqrt(lX lY) and sigma/sqrt(Umin Vmin), where Umin bounds the
     unmatched mass from below by flow balance;
 (3) on that range of rho the steady state is enclosed by the interval Newton (Krawczyk) method, and implicit differentiation
     gives d ln G/d ln rho > 0, G(rho)=rho*sqrt(UV).  So G(rho)=sigma has one solution.
A cell that fails at some ln rho is halved, and only the part of the range not yet covered is passed on.

Doubles are used only to propose centres, approximate inverses, radii and step sizes, and as endpoints of the boxes, where they stand
for exact binary numbers.  Every inequality on which the claim rests is a comparison of Arb balls (python-flint), which is true only if
it holds for all points of the balls.  docs/ERROR_BOUNDS.md, part 3, lists these comparisons as (M1)-(M7).
Exit code 0 only if the whole block is verified.  Masses are in units of 100 million.
"""
import sys, os, math, time
import numpy as np
from flint import arb, ctx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_logistic as CL
ctx.prec = 80
I = (0, 1)
ZERO = arb(0)
COUPLES = [[28799, 8273], [6446, 19673]]                          # husband i, wife j; 0 = no degree, 1 = graduate (thousands)
POOL = {'incl': ((30562, 12512), (33164, 16089)), 'excl': ((27740, 11630), (24165, 13610))}


PAD = CL.PAD
hull = CL.hull
UNIT = arb(0, 1)


def mid(x):
    return float(x.mid())


def up(x):
    """approximate upper bound of |x|, used for proposals only"""
    return float(abs(x).upper())


def floor_float(x):
    """a double that is certainly <= x"""
    f = float(x.lower())
    if not math.isfinite(f):
        raise ArithmeticError('no lower bound')
    while not arb(f) <= x:
        f = math.nextafter(f, -math.inf)
    return f


def ceil_float(x):
    """a double that is certainly >= x"""
    return -floor_float(-x)


# ---- calibration -------------------------------------------------------------------------------------------------------------
def calibrate(pool, a, R, derivatives=False):
    """net outputs f, masses, rho and sigma from couples and singles, for a_max=a and varrho=R (or df/da, df/dR)"""
    ux, uy = [[arb(z) / 100000 for z in s] for s in POOL[pool]]
    n = [[arb(z) / 100000 for z in r] for r in COUPLES]
    X = [[n[i][j] / (ux[i] * uy[j]) for j in I] for i in I]
    X0 = max((X[i][j] for i in I for j in I), key=mid)
    if sum(bool(x < X0) for r in X for x in r) != 3:              # (M1) X0 is the largest of the four
        raise ArithmeticError('largest acceptance probability not identified')
    rho = X0 / a
    al = [[X[i][j] / X0 * a for j in I] for i in I]
    S = [[-(1 - al[i][j]).log() for j in I] for i in I]
    wx = [rho / (2 * R) * (S[i][0] * uy[0] + S[i][1] * uy[1]) for i in I]
    wy = [rho / (2 * R) * (S[0][j] * ux[0] + S[1][j] * ux[1]) for j in I]
    if derivatives:
        dS = [[-S[i][j] / a + X[i][j] / X0 / (1 - al[i][j]) for j in I] for i in I]
        c = rho / (2 * R)
        ax = [c * (dS[i][0] * uy[0] + dS[i][1] * uy[1]) for i in I]
        ay = [c * (dS[0][j] * ux[0] + dS[1][j] * ux[1]) for j in I]
        return ([[ax[i] + ay[j] + 1 / (a * (1 - al[i][j])) for j in I] for i in I],
                [[-(wx[i] + wy[j]) / R for j in I] for i in I])
    f = [[wx[i] + wy[j] + (al[i][j] / (1 - al[i][j])).log() for j in I] for i in I]
    lx = [ux[i] + n[i][0] + n[i][1] for i in I]
    ly = [uy[j] + n[0][j] + n[1][j] for j in I]
    return f, lx, ly, rho, rho * ((ux[0] + ux[1]) * (uy[0] + uy[1])).sqrt()


def calibrated_values(pool, a, R):
    rho = calibrate(pool, a, R)[3]
    ux, uy = [[arb(z) / 100000 for z in s] for s in POOL[pool]]
    X = [[arb(COUPLES[i][j]) / 100000 / (ux[i] * uy[j]) for j in I] for i in I]
    S = [[-(1 - X[i][j] / rho).log() for j in I] for i in I]
    return [rho / (2 * R) * (S[i][0] * uy[0] + S[i][1] * uy[1]) for i in I] \
        + [rho / (2 * R) * (S[0][j] * ux[0] + S[1][j] * ux[1]) for j in I]


# ---- thresholds for quadratic meetings ---------------------------------------------------------------------------------------
def corollary2(alpha, R):
    """phi(alpha)>0 with gamma=1/2, hence phi>0 on (0,alpha]"""
    n0 = R + arb('0.5') + R.sqrt()
    log = (1 - alpha).log()
    phi = R * (4 * n0 * (1 - alpha) + (1 - alpha) * log / alpha) - (R - arb('0.5') + n0 * (1 - alpha)) ** 2
    return phi > 0


CELLS = CL.read_cells()
CELL_OK = {}


def corollary1(alpha, q0, q1):
    """alpha is below the certified threshold of every cell that meets [q0,q1]; the cells used are certified again"""
    if not (CELLS[0][0] <= q0 and q1 <= CELLS[-1][1]):
        return False
    for i, (a, b, abar, z) in enumerate(CELLS):
        if a <= q1 and b >= q0:
            if i not in CELL_OK:
                CELL_OK[i] = CL.certify(a, b, abar, z)[0]
            if not (CELL_OK[i] and alpha < arb(abar)):
                return False
    return True


# ---- the steady state with quadratic meetings --------------------------------------------------------------------------------
def system(z, f, lx, ly, rho, R):
    """residual, Jacobian and derivative in ln rho; unknowns z=(ln uX, ln uY, wX, wY), equations divided by rho (e=1/rho):
       flows  e(u-l)+u sum_y A v = 0,  values  R e w - (1/2) sum_y S v = 0"""
    e = 1 / rho
    u, v = [z[0].exp(), z[1].exp()], [z[2].exp(), z[3].exp()]
    w, y = z[4:6], z[6:8]
    E = [[(w[i] + y[j] - f[i][j]).exp() for j in I] for i in I]
    A = [[1 / (1 + E[i][j]) for j in I] for i in I]
    S = [[(1 + 1 / E[i][j]).log() for j in I] for i in I]
    h = [[1 - A[i][j] for j in I] for i in I]
    M = [[u[i] * v[j] * A[i][j] for j in I] for i in I]
    Mh = [[M[i][j] * h[i][j] for j in I] for i in I]
    F = [e * (u[i] - lx[i]) + M[i][0] + M[i][1] for i in I] + [e * (v[j] - ly[j]) + M[0][j] + M[1][j] for j in I]
    F += [R * e * w[i] - (S[i][0] * v[0] + S[i][1] * v[1]) / 2 for i in I]
    F += [R * e * y[j] - (S[0][j] * u[0] + S[1][j] * u[1]) / 2 for j in I]
    J = [[ZERO] * 8 for _ in range(8)]
    for i in I:
        J[i][i] = e * u[i] + M[i][0] + M[i][1]
        J[2 + i][2 + i] = e * v[i] + M[0][i] + M[1][i]
        J[i][4 + i] = -(Mh[i][0] + Mh[i][1])
        J[2 + i][6 + i] = -(Mh[0][i] + Mh[1][i])
        J[4 + i][4 + i] = R * e + (A[i][0] * v[0] + A[i][1] * v[1]) / 2
        J[6 + i][6 + i] = R * e + (A[0][i] * u[0] + A[1][i] * u[1]) / 2
        for j in I:
            J[i][2 + j] = M[i][j]
            J[2 + j][i] = M[i][j]
            J[i][6 + j] = -Mh[i][j]
            J[2 + j][4 + i] = -Mh[i][j]
            J[4 + i][2 + j] = -S[i][j] * v[j] / 2
            J[6 + j][i] = -S[i][j] * u[i] / 2
            J[4 + i][6 + j] = A[i][j] * v[j] / 2
            J[6 + j][4 + i] = A[i][j] * u[i] / 2
    dr = [e * (lx[i] - u[i]) for i in I] + [e * (ly[j] - v[j]) for j in I] + [-R * e * w[i] for i in I] + [-R * e * y[j] for j in I]
    return F, J, dr, (Mh, A, u, v, e, w, y)


def newton(z, par):
    """floating-point centre and approximate inverse of the Jacobian"""
    for _ in range(60):
        F, J = system([arb(x) for x in z], *par)[:2]
        F = np.array([mid(x) for x in F])
        J = np.array([[mid(x) for x in r] for r in J])
        s = np.linalg.solve(J, -F)
        m = abs(s).max()
        z = z + s * min(1, 1 / m if m > 1 else 1)
        if m < 1e-13:
            break
    return z, np.linalg.inv(J)


def box(par, par_mid, z0, dfa, dfR, deltas):
    """one box: encloses the steady state for all parameters in the box and bounds the slope of ln G in ln rho from below.
       par: parameters (balls), par_mid: at the centre, deltas: balls containing (ln rho, a_max, varrho) minus their centre values.
       Returns (ok, lower bound of the slope, centre)."""
    z, Y = newton(z0, par_mid)
    if not (np.isfinite(z).all() and np.isfinite(Y).all()):
        return False, 0, z
    Ym = [[arb(x) for x in r] for r in Y]
    zc = [arb(x) for x in z]
    F = system(zc, *par_mid)[0]
    _, _, dr, (Mh, A, u, v, e, w, y) = system(zc, *par)

    def column(df, dR):                                           # derivative of the system in a parameter that moves f by df
        return [sum((Mh[i][j] * df[i][j] for j in I), ZERO) for i in I] \
            + [sum((Mh[i][j] * df[i][j] for i in I), ZERO) for j in I] \
            + [-sum((A[i][j] * df[i][j] * v[j] for j in I), ZERO) / 2 + dR * e * w[i] for i in I] \
            + [-sum((A[i][j] * df[i][j] * u[i] for i in I), ZERO) / 2 + dR * e * y[j] for j in I]

    def apply(c):
        return [sum((Ym[i][k] * c[k] for k in range(8)), ZERO) for i in range(8)]
    r0 = apply(F)                                                 # Y F(centre, parameters), mean-value form in the parameters
    for c, delta in ((dr, deltas[0]), (column(dfa, 0), deltas[1]), (column(dfR, 1), deltas[2])):
        r0 = [r + q * delta for r, q in zip(r0, apply(c))]
    r0 = [abs(x) for x in r0]
    r0f = np.array([up(x) for x in r0])
    rad = r0f * 1.3 + 1e-12
    for _ in range(5):
        _, J, dr, (_, _, u, v, _, _, _) = system([arb(z[i], rad[i]) for i in range(8)], *par)
        B = [[abs((arb(1) if i == j else ZERO) - sum((Ym[i][k] * J[k][j] for k in range(8)), ZERO)) for j in range(8)]
             for i in range(8)]                                   # |I - Y J| on the box
        Bf = np.array([[up(x) for x in r] for r in B])
        new = r0f + Bf @ rad
        if not np.isfinite(new).all() or new.max() > 2:
            return False, 0, z
        if (new < rad).all():
            break
        rad = new * 1.2 + 1e-12
    else:
        return False, 0, z
    # (M5) the Krawczyk image lies in the interior of the box: exactly one zero for each parameter value, and |I-YJ| rad < rad
    if not all(r0[i] + sum((B[i][j] * arb(rad[j]) for j in range(8)), ZERO) < arb(rad[i]) for i in range(8)):
        return False, 0, z
    g = [-x for x in apply(dr)]                                   # dz/d ln rho = g + (I-YJ) dz
    q = np.linalg.solve(np.eye(8) - Bf, np.array([up(x) for x in g])) * (1 + 1e-6) + 1e-15
    # (M6) |g| + |I-YJ| q < q, hence |dz/d ln rho| < q
    if not np.isfinite(q).all() or not (q > 0).all():
        return False, 0, z
    Bq = [sum((B[i][j] * arb(q[j]) for j in range(8)), ZERO) for i in range(8)]
    if not all(abs(g[i]) + Bq[i] < arb(q[i]) for i in range(8)):
        return False, 0, z
    d = [g[i] + UNIT * Bq[i] for i in range(4)]
    slope = 1 + ((u[0] * d[0] + u[1] * d[1]) * (1 / (u[0] + u[1]) + 1 / (v[0] + v[1]))) / 2     # dU=dV
    if not slope > 0:                                             # (M7)
        return False, 0, z
    return True, floor_float(slope), z


# ---- covering ----------------------------------------------------------------------------------------------------------------
def prepare(pool, a0, a1, q0, q1):
    """steps (1) and (2) for the cell [a0,a1] x [q0,q1], enlarged by 2^-50 on every side; a string if they fail"""
    a, R = hull(a0, a1) + PAD, 1 + hull(q0, q1) + PAD
    f, lx, ly, _, sg = calibrate(pool, a, R)
    A0 = arb(0)
    for i in I:
        for j in I:
            A0 = A0.union(1 / (1 + (-f[i][j]).exp()))
    A0 = arb(ceil_float(A0))                                      # (M2) at least every static acceptance probability of the cell
    if not (corollary2(A0, R) or corollary1(A0, q0, q1)):         # (M3)
        return 'threshold'
    LX, LY = lx[0] + lx[1], ly[0] + ly[1]
    s, l = (LX, LY) if mid(LX) < mid(LY) else (LY, LX)
    D = l - s
    if not D > 0:
        return 'sides'
    k = sg * A0
    um = mid(s) / (1 + mid(k) * 1.3)
    for _ in range(400):                                          # (M4) s-u <= k sqrt(u(u+D)) at a steady state; it fails for u <= um
        x = arb(um)
        if s - x > k * (x * (x + D)).sqrt():
            break
        um *= .97
    else:
        return 'range'
    for _ in range(6):
        x = arb(um * 1.005)
        if s - x > k * (x * (x + D)).sqrt():
            um *= 1.005
    x0 = floor_float((sg / (LX * LY).sqrt()).log())
    x1 = ceil_float((sg / (arb(um) * (arb(um) + D)).sqrt()).log())
    ac, qc = (a0 + a1) / 2, (q0 + q1) / 2
    am, Rm = arb(ac), 1 + arb(qc)
    fm, lxm, lym, rem, _ = calibrate(pool, am, Rm)
    dfa, dfR = calibrate(pool, a, R, True)
    z0 = np.r_[np.log(np.array(POOL[pool][0] + POOL[pool][1]) / 1e5), [mid(x) for x in calibrated_values(pool, am, Rm)]]
    return dict(par=(f, lx, ly, R), par_mid=(fm, lxm, lym, Rm), dfa=dfa, dfR=dfR, da=a - am, dR=R - Rm, x0=x0, x1=x1, z0=z0,
                x_cal=min(max(math.log(mid(rem)), x0), x1))


def march(P, sign, x, z, step, smallest, stat):
    """cover ln rho from x to the end of the range; None if done, else where it stopped"""
    f, lx, ly, R = P['par']
    fm, lxm, lym, Rm = P['par_mid']
    end = P['x1'] if sign > 0 else P['x0']
    while (end - x) * sign > 0:
        step = min(step * 1.4, .3)
        while True:
            y = x + sign * step
            y = min(y, end) if sign > 0 else max(y, end)
            c = (x + y) / 2
            t = hull(min(x, y), max(x, y))                       # consecutive boxes share the double x, so there are no gaps
            ok, s, zn = box((f, lx, ly, t.exp(), R), (fm, lxm, lym, arb(c).exp(), Rm), z, P['dfa'], P['dfR'],
                            (t - arb(c), P['da'], P['dR']))
            stat[0] += 1
            if ok:
                stat[1] = min(stat[1], s)
                x, z = y, zn
                break
            step *= .6
            if step < smallest:
                return x, z, step
    return None


def run(pool, a0, a1, q0, q1, wa=.005, wq=.05, log=None):
    na, nq = max(1, math.ceil((a1 - a0) / wa - 1e-9)), max(1, math.ceil((q1 - q0) / wq - 1e-9))
    ga = [a0 + (a1 - a0) * i / na for i in range(na)] + [a1]      # neighbouring cells share an endpoint
    gq = [q0 + (q1 - q0) * j / nq for j in range(nq)] + [q1]
    todo = [(ga[i], ga[i + 1], gq[j], gq[j + 1], 0, None) for i in range(na) for j in range(nq)]
    stat, cells, bad, clock = [0, 9.], 0, [], time.time()
    while todo:
        A, B, Q, P, depth, job = todo.pop()
        S = prepare(pool, A, B, Q, P)
        left = []
        if isinstance(S, str):
            left = 'all' if job is None else job
        else:
            jobs = [(1, S['x_cal'], S['z0'], .12), (-1, S['x_cal'], S['z0'], .12)] if job is None else job
            for sign, x, z, h in jobs:
                r = march(S, sign, x, z, h, .012 if depth < 12 else .003, stat)
                if r is not None:
                    left.append((sign, r[0], r[1], r[2] * 2))
        if len(left) == 0:
            cells += 1
            continue
        if depth >= 14:
            bad.append((A, B, Q, P, S if isinstance(S, str) else 'box'))
            continue
        job = None if left == 'all' else left
        m, n = (A + B) / 2, (Q + P) / 2
        if not (A < m < B and Q < n < P):
            raise ArithmeticError('cell too small to be halved')
        if (B - A) * 10 >= (P - Q):
            todo += [(A, m, Q, P, depth + 1, job), (m, B, Q, P, depth + 1, job)]
        else:
            todo += [(A, B, Q, n, depth + 1, job), (A, B, n, P, depth + 1, job)]
        if log and time.time() - clock > 60:
            clock = time.time()
            print('   cells to do', len(todo), 'done', cells, 'boxes', stat[0], file=log, flush=True)
    return cells, stat, bad


def floor_sci(x):
    """x>0 in scientific notation, rounded down to four significant digits"""
    if not x > 0:
        return repr(x)
    x = math.nextafter(x, 0)
    e = math.floor(math.log10(x))
    m = math.floor(x / 10. ** e * 1000)
    s = '%.3fe%+03d' % (m / 1000, e)
    while float(s) > x:
        m -= 1
        s = '%.3fe%+03d' % (m / 1000, e)
    return s


if __name__ == '__main__':
    pool = sys.argv[1]
    a0, a1, q0, q1 = map(float, sys.argv[2:6])
    widths = [float(x) for x in sys.argv[6:8]] or [.005, .05]
    t = time.time()
    cells, stat, bad = run(pool, a0, a1, q0, q1, *widths, log=sys.stderr)
    ok = not bad and cells > 0 and stat[1] > 0
    print('%s a_max in [%g,%g], r/delta in [%g,%g]: %s | parameter cells %d | boxes %d | slope of ln G at least %s'
          % (pool, a0, a1, q0, q1, 'VERIFIED' if ok else 'NOT VERIFIED (%d cells, e.g. %s)' % (len(bad), bad[:2]), cells, stat[0],
             floor_sci(stat[1])), flush=True)
    print('%.0f s' % (time.time() - t), file=sys.stderr)
    sys.exit(0 if ok else 1)
