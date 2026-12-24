"""Proposition 3: three steady states of an economy with exponential shocks of hazard rates 1 and H = 5.8284 < 3 + 2 sqrt 2,
quadratic meetings, r = 0, gamma = 1/2.   python3 -I certify_three_states.py [example_threestates.json]

Floating point is used only to propose a centre and an approximate inverse.  Every bound is computed in Arb balls or in exact
64-bit integer arithmetic whose ranges are checked, so no assumption about rounding in matrix products is needed.  The bounds are
derived in docs/ERROR_BOUNDS.md; labels such as (B2) refer to it.
Standard output contains only statements that were verified, so it does not depend on the BLAS library or the number of threads.  The
bounds themselves do; they are written to standard error.  Exit code 0 only if all three steady states are verified.

Data: singles u_x and match flows M1_xy (hazard H), M2_xy (hazard 1) at steady state 0, read as exact binary numbers; delta = 1.
One population stands for two identical sides; a type with flows of both kinds to the same partner is split into two halves.
Unknowns z = (y, w): singles u_x e^{y_x}, outside options w0_x + w_x.  Equations, for every type x,
  f_x = u_x e^{y_x} - l_x + sum M^k e^{E} = 0,          l_x = u_x + sum M^k,       E = y_x + y_z - h_k (w_x + w_z),
  g_x = 2 u_x e^{y_x} (w0_x + w_x) - sum M^k e^{E}/h_k = 0,       2 u_x w0_x = sum M^k/h_k.
Pairs and kinds that are not listed (or listed with flow 0) have the flow 2^-240.
"""
import sys, os, json
import numpy as np
import scipy.linalg
import scipy.sparse as sp
from flint import arb, ctx, fmpq
ctx.prec = 256
TINY = arb(2) ** -240
Y_MAX, W_MAX = arb(2) ** -3, arb(2) ** -5                         # bounds of |y| and |w| at the centres; 2 Y_MAX + 12 W_MAX = 5/8 < 1
ETA_MAX, Q_MAX, GAP = '1e-35', '1e-5', '.0036'                    # bounds stated in the paper, verified below
# Integer formats.  The constants are those of the table of widths in docs/ERROR_BOUNDS.md, part 1.
LIMB = 21                                                         # bits per limb, three limbs per entry
SJ, SY = 60, 30                                                   # binary digits kept of the scaled Jacobian and of Y
N_MAX = 1 << 12                                                   # largest order of the matrices
Y_REAL, Y_INT = 2. ** 30, 1 << 60                                 # largest entry of Y and of Y 2^SY
J_INT = (1 << SJ) + 1                                             # largest entry of the integer Jacobian
V_INT = 1 << 19                                                   # largest n_k in (B1)
P4_MAX = (1 << 8) - 1                                             # largest leading part in (B2)


def widths():
    """the intermediate results that follow from these constants, in exact integers; all must be representable in 64 bits"""
    part = 1 << LIMB
    third = max(J_INT, Y_INT) + part ** 2 >> 2 * LIMB             # third part of an entry, rounded away from zero
    product = part * part
    total = 3 * N_MAX * product + (1 << SJ + SY - 4 * LIMB)       # an entry of P_k with the identity
    entry = (P4_MAX << 2 * LIMB) + product                        # |t| and |t+1|
    return dict(third=third, product=product, total=total, carried=total + (2 * total >> LIMB) + 1, entry=entry, row=N_MAX * entry,
                bound=N_MAX * V_INT * (Y_INT >> 30))


W = widths()
if not (W['third'] <= 1 << LIMB and max(W.values()) < 1 << 63 and Y_INT == int(Y_REAL) << SY):
    raise SystemExit('formats')


def load(name):
    d = json.load(open(name))

    def exact(v):
        return [arb(float.fromhex(x)) for x in v]
    H = fmpq(*d['H'])
    if not ((H - 3) ** 2 < 8 and H > 3):
        raise SystemExit('H is not below 3+2 sqrt 2')
    e = dict(H=H, h=(arb(H), arb(1)), u=exact(d['u']), pairs=[tuple(p) for p in d['pairs']], M=(exact(d['M1']), exact(d['M2'])))
    N = len(e['u'])
    seen = set()
    for i, j in e['pairs']:
        if not (0 <= i < N and 0 <= j < N) or (min(i, j), max(i, j)) in seen:
            raise SystemExit('bad list of pairs')
        seen.add((min(i, j), max(i, j)))
    if not all(x > 0 for x in e['u']) or not all(x >= 0 for m in e['M'] for x in m):
        raise SystemExit('masses must be positive and flows nonnegative')
    e['flows'] = [(i, j, k, e['M'][k][q]) for q, (i, j) in enumerate(e['pairs']) for k in (0, 1) if e['M'][k][q] > 0]
    out, value = [arb(0)] * N, [arb(0)] * N                       # sums over listed flows
    for i, j, k, m in e['flows']:
        for x in {i, j}:
            out[x] += m
            value[x] += m / e['h'][k]
    e['out'], e['w0'] = out, [value[x] / (2 * e['u'][x]) for x in range(N)]
    return e, [(exact(s['y']), exact(s['w'])) for s in d['states']]


def flows_at(e, y, w):
    return [(i, j, k, m, m * (y[i] + y[j] - e['h'][k] * (w[i] + w[j])).exp()) for i, j, k, m in e['flows']]


def residual(e, y, w):
    """F = (f_0, g_0, f_1, g_1, ...) of the listed flows"""
    N = len(y)
    f = [e['u'][x] * (y[x].exp() - 1) - e['out'][x] for x in range(N)]
    g = [2 * e['u'][x] * y[x].exp() * (e['w0'][x] + w[x]) for x in range(N)]
    for i, j, k, _, m in flows_at(e, y, w):
        for x in {i, j}:
            f[x] += m
            g[x] -= m / e['h'][k]
    return [c for p in zip(f, g) for c in p]


def jacobian(e, y, w):
    """entries {(row, column): ball} of the listed flows and, for every row, a bound of the sum of the sizes of all summands"""
    N, J, S = len(y), {}, [arb(0)] * (2 * len(y))

    def add(r, c, v, size=None):
        J[r, c] = J.get((r, c), arb(0)) + v
        S[r] += abs(v) if size is None else size
    for x in range(N):
        ue = e['u'][x] * y[x].exp()
        W = e['w0'][x] + w[x]
        add(2 * x, 2 * x, ue)
        add(2 * x + 1, 2 * x + 1, 2 * ue)
        add(2 * x + 1, 2 * x, 2 * ue * W, 2 * ue * (abs(W) + 1))
    for i, j, k, _, m in flows_at(e, y, w):
        h = e['h'][k]
        for x, z in ({(i, j), (j, i)}):
            for c in (x, z):
                add(2 * x, 2 * c, m)
                add(2 * x, 2 * c + 1, -m * h)
                add(2 * x + 1, 2 * c, -m / h)
                add(2 * x + 1, 2 * c + 1, m)
    return J, S


def to_int(x):
    """an integer within one unit of every point of the ball x (checked)"""
    n = int(x.mid().floor().unique_fmpz())
    if not abs(x - n) < 1 + arb(2) ** -20:
        raise SystemExit('ball too wide')
    return n


def limbs(A):
    """A = A0 + A1 2^21 + A2 2^42 with 0 <= A0, A1 < 2^21"""
    mask = (1 << LIMB) - 1
    return [A & mask, (A >> LIMB) & mask, A >> 2 * LIMB]


class Inverse:
    """approximate inverse, an exact integer matrix times 2^-SY, and upper bounds of its products"""

    def __init__(self, Y):
        if len(Y) > N_MAX or not np.isfinite(Y).all() or abs(Y).max() > Y_REAL:
            raise SystemExit('inverse out of range')
        self.Y = np.rint(Y * 2. ** SY).astype(np.int64)
        a = abs(self.Y)
        self.hi, self.lo = a >> 30, a & ((1 << 30) - 1)

    def bound(self, v):
        """(B1): upper bound of max_i sum_k |Y_ik| v_k for balls v_k >= 0"""
        s = 18 - int(np.frexp(max(float(x.upper()) for x in v))[1])     # a proposal; the range of n is checked
        n = [int((x * arb(2) ** s).upper().ceil().unique_fmpz()) for x in v]
        if min(n) < 0 or max(n) > V_INT or len(n) != len(self.Y):
            raise SystemExit('range')
        n = np.array(n, dtype=np.int64)                           # sums at most 2^30 2^19 2^12 = 2^61
        hi, lo = self.hi @ n, self.lo @ n
        return arb(max(int(p) * (1 << 30) + int(q) for p, q in zip(hi, lo))) * arb(2) ** (-SY - s)

    def defect(self, rows, cols, vals, n):
        """(B2): upper bound of max_i sum_j |I - Y J|_ij for the integer matrix J 2^SJ given by its entries"""
        if n != len(self.Y) or max(abs(x) for x in vals) > J_INT or not (0 <= min(rows) and max(rows) < n and 0 <= min(cols) and max(cols) < n):
            raise SystemExit('range')
        if len(set(zip(rows.tolist(), cols.tolist()))) != len(vals):         # so a column has at most n entries
            raise SystemExit('entry given twice')
        J = [sp.csr_matrix((p, (cols, rows)), shape=(n, n), dtype=np.int64) for p in limbs(np.array(vals, dtype=np.int64))]
        Y = [np.ascontiguousarray(p.T) for p in limbs(self.Y)]
        P = [np.zeros((n, n), dtype=np.int64) for _ in range(5)]  # Y J = sum_k P_k 2^(21 k), transposed
        for a in range(3):
            for b in range(3):
                P[a + b] -= J[a] @ Y[b]                           # at most 3 n products of size 2^42
        P[4][np.arange(n), np.arange(n)] += 1 << (SJ + SY - 4 * LIMB)       # now I - Y J
        for k in range(4):
            P[k + 1] += P[k] >> LIMB
            P[k] &= (1 << LIMB) - 1
        if abs(P[4]).max() > P4_MAX:
            raise SystemExit('approximate inverse too poor')
        top = (P[4] << 2 * LIMB) + (P[3] << LIMB) + P[2]          # entry in [top, top+1) 2^42
        size = np.maximum(abs(top), abs(top + 1)).sum(0)          # at most 2^50 2^12
        return arb(int(size.max())) * arb(2) ** (2 * LIMB - SJ - SY)


def certify(e, y, w):
    N = len(y)
    n = 2 * N
    # centre and approximate inverse (floating point; nothing is claimed here)
    for step in range(7):
        F = residual(e, y, w)
        if step == 0 or step == 1:
            J, S = jacobian(e, y, w)
            big = [0.] * n
            for (r, c), v in J.items():
                big[r] = max(big[r], abs(float(v.mid())))
            d = [-int(np.frexp(b)[1]) for b in big]               # row scaling by powers of two
            dense = np.zeros((n, n))
            for (r, c), v in J.items():
                dense[r, c] = float((v * arb(2) ** d[r]).mid())
            Yf = scipy.linalg.inv(dense)
        s = Yf @ np.array([float((x * arb(2) ** d[r]).mid()) for r, x in enumerate(F)])
        if abs(s).max() < 1e-40:
            break
        y = [(a - arb(float(b))).mid() for a, b in zip(y, s[0::2])]
        w = [(a - arb(float(b))).mid() for a, b in zip(w, s[1::2])]
    Y = Inverse(Yf)
    scale = [arb(2) ** k for k in d]
    # (B3) flows that are not listed: at most 2N summands per row
    if not (all(abs(x) < Y_MAX for x in y) and all(abs(x) < W_MAX for x in w) and 2 * Y_MAX + 12 * W_MAX < 1 and e['h'][0] < 6):
        raise SystemExit('exponents too large')
    F, (J, S) = residual(e, y, w), jacobian(e, y, w)
    eta = Y.bound([(abs(x) + 6 * n * TINY) * q for x, q in zip(F, scale)])
    # (B2) defect of the approximate inverse at the centre
    keys = sorted(J)
    ints = [to_int(J[r, c] * scale[r] * arb(2) ** SJ) for r, c in keys]
    rows, cols = [np.array(x) for x in zip(*keys)]
    entries = np.bincount(rows, minlength=n)
    A = Y.defect(rows, cols, ints, n)
    A += Y.bound([arb(int(m)) * (1 + arb(2) ** -20) * arb(2) ** -SJ + 40 * n * TINY * q for m, q in zip(entries, scale)])
    K = Y.bound([(x + 40 * n * TINY) * q for x, q in zip(S, scale)])
    # (B4) the map z -> z - Y D F(z) contracts the ball of radius rho around the centre
    rho = (2 * eta).upper()
    q = A + K * ((14 * rho).exp() * (1 + rho) - 1)
    if not (q < 1 and eta + q * rho < rho and eta < arb(ETA_MAX) and q < arb(Q_MAX)):
        raise SystemExit('NOT CERTIFIED: eta %s, q %s' % (eta, q))
    print('  eta < %s, contraction factor < %s, eta + q rho < rho: exactly one steady state in the ball of radius rho = 2 eta'
          % (ETA_MAX, Q_MAX), flush=True)
    print('  |Y D F| <= %.2e, |I - Y D J| <= %.2e, | |Y| D S | <= %.2e, radius <= %.2e, contraction factor <= %.2e'
          % tuple(float(x.upper()) for x in (eta, A, K, rho, q)), file=sys.stderr, flush=True)
    return y, w, rho


def main(name):
    e, states = load(name)
    N = len(e['u'])
    print('types %d, listed pairs %d, hazard rates 1 and H = %s < 3+2 sqrt 2, r = 0' % (N, len(e['pairs']), e['H']))
    print('steady state 0: by construction')
    found = [([arb(0)] * N, [arb(0)] * N, arb(0))]
    for k, (y, w) in enumerate(states):
        print('steady state %d:' % (k + 1))
        found.append(certify(e, y, w))
    for i in range(len(found)):
        for j in range(i):
            gaps = [abs(a - b) - found[i][2] - found[j][2] for a, b in zip(found[i][0], found[j][0])]
            if not any(x > arb(GAP) for x in gaps):
                raise SystemExit('NOT CERTIFIED: states %d and %d not separated' % (j, i))
            print('states %d and %d: ln u differs by more than %s for some type' % (j, i, GAP))
    if len(found) != 3:
        raise SystemExit('NOT CERTIFIED: %d steady states' % len(found))
    print('CERTIFIED: %d distinct steady states' % len(found))


if __name__ == '__main__':
    here = os.path.dirname(os.path.abspath(__file__))
    main(sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, 'example_threestates.json'))
