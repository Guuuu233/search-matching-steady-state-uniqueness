"""Economy of Proposition 3: residuals of the original equations (V) and (F) in 50-digit arithmetic (a consistency check, not a proof).
  python3 -I check_three_states.py [example_threestates.json]
Two sides and split types; delta=1, r=0, gamma=1/2.  Type (i,s), s=0,1; the pair ((i,s),(j,s')) has A(T)=C exp(-theta T) with theta=H
if s=s' and 1 otherwise.  rho*C is recovered from state 0.  Pairs that are not listed (flow 2^-240) are left out.  No code is shared
with the certificates."""
import sys, os, json
from mpmath import mp, mpf, exp, log
mp.dps = 50
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'example_threestates.json')))


def F(a):
    return [mpf(float.fromhex(x)) for x in a]


H = mpf(d['H'][0]) / d['H'][1]
theta = [H, mpf(1)]
u0 = [x / 2 for x in F(d['u'])]                                   # each half of a type
M = [F(d['M1']), F(d['M2'])]
N = len(u0)
partners = [[] for _ in range(N)]                                 # (j, kind, flow): exactly one half of j through each kind
for q, (i, j) in enumerate(d['pairs']):
    for k in (0, 1):
        if M[k][q] > 0:
            partners[i].append((j, k, M[k][q] / 2))
            if i != j:
                partners[j].append((i, k, M[k][q] / 2))
l = [u0[i] + sum(m for _, _, m in partners[i]) for i in range(N)]
w0 = [sum(m / theta[k] for _, k, m in partners[i]) / (2 * u0[i]) for i in range(N)]
ln_rho_c = [[log(m) + theta[k] * (w0[i] + w0[j]) - log(u0[i]) - log(u0[j]) for j, k, m in partners[i]] for i in range(N)]
print('largest ln(rho C): %s; hazard rates %s and 1' % (mp.nstr(max(max(r) for r in ln_rho_c), 6), mp.nstr(H, 6)))
bad = 0
for n, s in enumerate([dict(y=['0x0p+0'] * N, w=['0x0p+0'] * N)] + d['states']):
    y, dw = F(s['y']), F(s['w'])
    u = [a * exp(b) for a, b in zip(u0, y)]
    w = [a + b for a, b in zip(w0, dw)]
    flow = value = mpf(0)
    for i in range(N):
        A = [exp(c - theta[k] * (w[i] + w[j])) * u[j] for c, (j, k, _) in zip(ln_rho_c[i], partners[i])]
        flow = max(flow, abs(1 - u[i] * (1 + sum(A)) / l[i]))
        value = max(value, abs(1 - sum(a / theta[k] for a, (_, k, _) in zip(A, partners[i])) / (2 * w[i])))
    ok = flow < 1e-14 and value < 1e-14
    bad += not ok
    print('state %d: relative residuals below 1e-14: %s; share of singles %.6f; largest |ln u - ln u0| %.5f'
          % (n, ok, float(sum(u) / sum(l)), float(max(abs(b) for b in y))))
sys.exit(1 if bad else 0)
