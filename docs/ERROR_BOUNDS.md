# Error bounds for Propositions 3 and 5

This note derives the bounds used by `code/certify_three_states.py` (part 1), `code/certify_three_states_fp.py` (part 2) and
`code/certify_marriage.py` (part 3). Parts 1 and 3 do not depend on any assumption about rounding errors in floating-point arithmetic.
Part 2 is a second verification of Proposition 3 that uses ordinary double-precision matrix products and is valid under the assumptions
stated there.

In the programs of parts 1 and 3 every inequality is a comparison of Arb balls. Such a comparison is true only if it holds for all points
of the two balls. A double enters in one of two roles: as a proposal, which is then verified, or as an exact binary number.

# Proposition 3

## The equations

There are N = 1,219 types. The data are the masses of singles `u_x > 0` and the match flows `M1_xy, M2_xy >= 0` at steady state 0,
for 2,324 listed unordered pairs. They are binary numbers and are read without rounding. Kind 1 has hazard rate `h_1 = H = 14571/2500`,
kind 2 has `h_2 = 1`. With `delta = 1`, `r = 0` and `gamma = 1/2` put

    l_x = u_x + sum M^k_xz,      w0_x = (1/(2 u_x)) sum M^k_xz / h_k,

where sums run over partners z (including z = x) and kinds k. A steady state is described by `z = (y, w)`: the mass of singles is
`u_x e^{y_x}` and the outside option `w0_x + w_x`. With `E = y_x + y_z - h_k (w_x + w_z)` the equations are

    f_x = u_x e^{y_x} - l_x + sum M^k_xz e^E = 0,
    g_x = 2 u_x e^{y_x} (w0_x + w_x) - sum M^k_xz e^E / h_k = 0.

`z = 0` solves them by the definition of `l` and `w0`. Pairs and kinds that are not listed, or are listed with flow zero, have the flow
`tau = 2^-240`; there are at most 2N such terms in a row. Write F = (f_0, g_0, f_1, g_1, ...), n = 2N, J for the Jacobian, D for a
diagonal matrix of row scales and Y for an approximate inverse of DJ at the centre c. Norms are maximum norms of vectors and the
corresponding row-sum norms of matrices.

**Contraction.** Let `T(z) = z - Y D F(z)`. Suppose `||Y D F(c)|| <= eta` and `||I - Y D J(z)|| <= q < 1` for all z in the ball B of
radius `rho` around c, and `eta + q rho <= rho`. Then T maps B into itself and is a contraction, so it has exactly one fixed point in B.
Since `||I - Y D J|| < 1`, the matrix Y is invertible, and the fixed point is a zero of F. Its masses are positive, and `g_x = 0` then
makes its outside options positive.

**Summands of J.** Each entry of J is a sum of terms of these forms (m = M^k e^E):

| row | terms |
|---|---|
| f_x | `u_x e^{y_x}`; `m` in the columns `y_x, y_z`; `-h m` in the columns `w_x, w_z` |
| g_x | `2 u_x e^{y_x} (w0_x + w_x)` in the column `y_x`; `2 u_x e^{y_x}` in the column `w_x`; `-m/h` in `y_x, y_z`; `m` in `w_x, w_z` |

Let `S_ij` be the sum of the absolute values of the terms of `J_ij`, where `|w0_x + w_x|` is replaced by `|w0_x + w_x| + 1`, and
`K = || |Y| D S ||`.

**Change over the ball.** If `|z - c| <= rho` componentwise, then E changes by at most `(2 + 2H) rho < 14 rho`. A term with `e^E`
changes by at most the factor `e^{14 rho} - 1` relative to its size. A term `a = 2 u e^y W`, `W = w0 + w`, changes by at most
`2 u e^y [ (e^rho - 1)|W| + rho e^rho ]`, which is at most `2 u e^y (|W| + 1)(e^{14 rho}(1 + rho) - 1)`. Hence

    ||Y D (J(z) - J(c))|| <= K (e^{14 rho}(1 + rho) - 1).                                              (V)

## Part 1: `certify_three_states.py`

The centre and Y are proposed by floating-point computation; nothing is claimed about their accuracy. The centre is stored as exact
binary numbers with 256 bits and D consists of powers of two. Y is replaced by the exact matrix `Y_int 2^-30`, where `Y_int` is an integer
matrix with entries of at most 2^60 in absolute value. F, J and S at the centre are computed as Arb balls.

**(B1) Products |Y| v, v >= 0.** The entries of v are replaced by integers `n_k >= v_k 2^s`, at most 2^19. `|Y_int|` is split into two parts
of at most 2^30. The two integer matrix-vector products have at most 2^12 terms and are at most 2^61, so 64-bit integers represent them
exactly. This gives upper bounds of `eta`, `K` and the terms below.

**(B2) The matrix I - Y D J(c).** For each of the at most 16 entries in a column of DJ an integer `J_int` within `1 + 2^-20` of `D J 2^60`
is chosen, and this distance is verified in ball arithmetic. Both `J_int` and `Y_int` are split into three parts of 21 bits (the last part
is signed). The nine integer matrix products are exact: a sum contains at most 3 x 16 products of size at most 2^42. Adding the parts
with carries gives `2^90 I - Y_int J_int` in the form `P_0 + P_1 2^21 + ... + P_4 2^84` with `0 <= P_0, ..., P_3 < 2^21`. With
`t = P_4 2^42 + P_3 2^21 + P_2` every entry lies in `[t, t+1) 2^42`, so its absolute value is at most `max(|t|, |t+1|) 2^42`. Row sums of
these integers bound `||I - Y J_int 2^-60||`. Replacing `J_int 2^-60` by `D J` adds at most `|| |Y| v ||`, where
`v_k = (number of entries in row k) (1 + 2^-20) 2^-60`, which (B1) bounds.

**Widths.** All integer matrices are stored in signed 64-bit integers, which hold numbers of absolute value below 2^63. NumPy and SciPy do
not report overflow. The program therefore checks the inputs of (B1) and (B2) against the limits in the first part of the table and stops
when one is violated. The second part follows from these limits; the function `widths` recomputes it from the same constants in exact
integers and stops if a number does not fit.

| input | limit | constant |
|---|---|---|
| order n of the matrices | 2^12 | `N_MAX`; here n = 2438 |
| entries of the proposed inverse, finite | 2^30 | `Y_REAL`; multiplication by 2^30 is exact, so entries of `Y_int` are at most 2^60 (`Y_INT`) |
| entries of `J_int` | 2^60 + 1 | `J_INT` |
| positions of the entries of `J_int` | between 0 and n - 1, none twice | so a column has at most n entries |
| `n_k` in (B1) | 2^19 | `V_INT` |
| `P_4` after the carries | 255 | `P4_MAX` |

| result | bound | why |
|---|---|---|
| parts of `Y_int`, `J_int` | 2^21 | the lower two by construction; the third, signed, is at most 2^18 and 2^18 + 1 |
| one product of parts | 2^42 | |
| entry of one of the five sums of products, with the identity | 3 x 2^54 + 2^6 < 2^56 | at most 3 n products |
| the same after the carries | 2^56 | a carry is at most 2^35 |
| `t` and `t + 1` | 2^50 | `255 x 2^42 + 2^42` |
| row sums of `max(abs(t), abs(t+1))` | 2^62 | at most 2^12 terms |
| sums in (B1) | 2^61 | 2^30 x 2^19 x 2^12 |

`check_integer_arithmetic.py` compares both products with exact integers of Python on random matrices and on inputs that attain the limits `Y_REAL`, `J_INT` and `P4_MAX`, and checks that inputs just beyond a limit are refused.

**(B3) Flows that are not listed.** The program checks in ball arithmetic that `|y_x| < 1/8` and `|w_x| < 1/32` for every x and that
`h <= 5.8284 < 6`. Then `2 max|y| + 12 max|w| < 5/8`, so `|E| < 1` and `|y_x| < 1/2` at the centre. One such flow
adds to a component of F at most `tau (e - 1)` in f, and at most `tau (e^{1/2} + e)/h < 6 tau` in g. In one row of J its terms add up to
at most `tau e (2 + 2h) < 40 tau` in f, and to at most `tau (e^{1/2} + 4e) < 40 tau` in g (the first part comes from its share in `w0_x`).
So `6 n tau` is added to each `|F_k|`, and `40 n tau` to each row sum of `|J - J_listed|` and of S. Since these terms are included in S, (V)
covers their change over the ball.

**(B4) Conclusion.** With `rho = 2 eta` and `q = ||I - Y D J(c)|| + K (e^{14 rho}(1 + rho) - 1)` the program verifies `q < 1`,
`eta + q rho < rho`, and the bounds stated in the paper, `eta < 1e-35` and `q < 1e-5`, in ball arithmetic. Two steady states are different
when some `ln u_x` differs by more than the sum of the radii; the program verifies that the excess is larger than .0036 for each pair. It
exits with code 0 only if this gives three steady states.

Only these statements are printed on standard output. The values of the bounds go to standard error. They depend on the approximate inverse
and hence on the BLAS library, the processor and the number of threads. In our runs `eta` was between 5e-46 and 6e-42, `K` was 2.3e+08 and `q`
was 4.9e-07 for both states.

## Part 2: `certify_three_states_fp.py`

**Assumptions.** IEEE binary64 with rounding to nearest, unit roundoff `eps = 2^-53`, no overflow or underflow in quantities that matter;
sums and matrix products are evaluated in some order with the usual operations (or fused ones); `numpy.exp` has a relative error of at
most `8 eps`. For an inner product of length m the computed value then differs from the exact one by at most
`m eps/(1 - m eps) |a|'|b|`. Here `m <= n = 2438`, so `n eps < 2.8e-13`.

Let `col` be the largest number of stored entries in a column of the sparse matrix DJ; `col = 16`. If x has `deg` partners, the column of
`y_x` has at least `2 deg + 2` stored entries, so `deg + 3 <= col + 3` bounds the number of terms that are added in any entry of J and in `w0_x`.

**(C1) eta.** The residual is computed in 160-bit balls with midpoints r and radii `rr`. The computed vector `s = -Y (d r)` has an error of at most
`(n + 10) eps |Y| |d r|`; the program uses `(2n + 10) eps 1.01`. The radii add `|Y| d rr`. Unlisted flows add `8 n tau ||Y| d|` as in (B3).

**(C2) Entries of DJ.** The exponent E is a sum of terms with `2|y| + 12|w| < 1/2`, so its absolute error is below `5 eps`, including the
rounding of H. With the error of the exponential, the multiplications by M, `h^{±1}` and d, and the addition of the two kinds, the relative
error of every term is below `30 eps`. Adding the terms of an entry contributes at most `(col + 3) eps`. The sum `w0_x` has only positive terms
and a relative error below `(col + 10) eps`; since `w0_x <= |W| + |w_x| <= |W| + 1`, it is covered by the "+1" in S. Altogether
`|DJ_computed - DJ| <= (2 col + 60) eps D S`.

**(C3) The product.** Y times the computed DJ is evaluated as inner products with at most `col` nonzero factors, which adds
`2 col eps |Y| D S`. The sum of (C2) and (C3) is `(4 col + 60) eps K`. The program uses `(4 col + 400) eps K`. J is evaluated at (y, w) while the
centre is `(y + yl, w + wl)`; this shifts E by at most `2|yl| + 12|wl|` and W by at most `|wl|`, and the program adds
`(2|yl| + 14|wl|) K`.

**(C4) Norms.** The remaining operations are sums of at most n nonnegative numbers and differences `1 - p`; their relative error is below 1e-12 and is
covered by the factors 1.001. The unlisted flows add `160 n tau` per row, more than the 40 n tau of (B3).

The program verifies `eta < 1e-25`, a contraction factor below 1e-4 and the same differences between the states as part 1. In our runs
`||I - Y D J(c)||` was 1.2e-05, almost all of it from (C2) and (C3). Part 1 obtains 4.9e-07 for the same quantity without assumptions
(C1)-(C4); there the bound comes from keeping 30 binary digits of Y after the point.

## A plain check of the equations

`check_three_states.py` evaluates the original equations (V) and (F) of the paper, with two sides and split types, in 50-digit arithmetic.
It neglects the flows of size 2^-240 and proves nothing; it guards against a mistake in setting up the equations above.

# Proposition 5

## Part 3: `certify_marriage.py`

**What is a double and what is a ball.** The corners of the parameter cells, the ends of the intervals of `t = ln rho` and the components of
the centres `z` and of `Y` are doubles and are used as the exact binary numbers that they are. Neighbouring cells and intervals share their
corners, so no gaps arise. A decimal such as .62 in the statement can differ from its double, by less than 2^-52 for numbers below 2.
`a_max` and `r/delta` are therefore enclosed in balls that contain the cell enlarged by `2^-50` on every side. All functions of these balls
are evaluated by Arb. Approximate inverses, radii, step sizes and starting points are proposals. No tolerance is added to or subtracted
from any comparison.

For a cell let `a`, `R` be the balls for `a_max` and `varrho = 1 + r/delta`, and `f`, `l`, `sigma` the balls that the calibration returns.

| | verified in ball arithmetic | what it gives |
|---|---|---|
| (M1) | the other three `X_ij` are smaller than the chosen `X_0` | the pair with the largest realized acceptance probability `a_max` |
| (M2) | `A_0 >= 1/(1 + e^{-f_ij})` for all four pairs | upper bound of the static acceptance probabilities |
| (M3) | `phi(A_0) > 0` for Corollary 2, or `A_0` below the threshold of each interval of `r/delta` in `logistic_cells.txt` that meets the cell; these thresholds are certified again by `certify_logistic.py` | one steady state with quadratic meetings for every rho |
| (M4) | `D = l_long - l_short > 0`, and `l_short - u > k sqrt(u(u + D))` at the double `u = u_0`, `k = sigma A_0` | see below |
| (M5) | `r_i + sum_j B_ij rad_j < rad_i` for i = 1, ..., 8 | the steady state is in the box, for every parameter value |
| (M6) | `|g_i| + sum_j B_ij q_j < q_i` for i = 1, ..., 8 | bound of the derivative of the steady state in t |
| (M7) | the ball of `d ln G/dt` is positive | the claim |

**(M4) Range of rho.** Let u be the mass of singles on the short side at a steady state with `sigma sqrt(UV)`. The other side has `u + D`, and
the flow of matches gives `l_short - u <= k sqrt(u(u + D))` in units delta = 1. The left side decreases in u and the right side increases, so
if the inequality fails at `u_0` it fails for all `u <= u_0`, and `u > u_0` at every steady state. Hence `t = ln(sigma/sqrt(UV))` is at most
`ln(sigma/sqrt(u_0(u_0 + D)))`; it is at least `ln(sigma/sqrt(l_X l_Y))`. The program takes a double that is verified to be at most the
second number and one that is verified to be at least the first, and covers the interval between them.

**(M5) Enclosure.** Let `F(z; t, a, R)` be the eight equations, `c` the centre, `p_0` the parameters at the centre of the box, and `J` the ball
matrix of `dF/dz` over the box `|z - c| <= rad` and all parameters of the box. Then

    Y F(c; p) is in  Y F(c; p_0) + Y F_t (t - t_0) + Y F_a (a - a_0) + Y F_R (R - R_0),

with the derivatives evaluated over the whole parameter box. `r_i` bounds the i-th component of the right side and `B_ij` the entries of
`I - Y J`. The Krawczyk operator `c - Y F(c) + (I - Y J)(z - c)` then maps the box into its interior by (M5). So `sum_j B_ij rad_j < rad_i`,
the spectral radius of B is below one, Y and every matrix in J are invertible, and the box contains exactly one zero for each parameter value.
By (M3) this zero is the steady state with quadratic meetings.

**(M6) Derivative.** `dz = dz/dt` satisfies `dz = g + (I - Y J) dz` with `g = -Y F_t`, so `|dz| <= |g| + B |dz|`. Since B is nonnegative with
spectral radius below one, (M6) implies `|dz| < q`, and then `|dz_i - g_i| <= (B q)_i`. The slope is

    d ln G/dt = 1 + (1/2)(1/U + 1/V) dU/dt,      dU/dt = sum_i u_i d(ln u_i)/dt,

because `U - V` does not depend on t. The lower bound printed for a block is the smallest of verified lower bounds of (M7), rounded down.

**Covering, by induction.** The program keeps a list of pairs (K, L). K is a closed parameter cell. L is empty at first (nothing has been done
for K) and later a set of rays `[x, oo)` or `(-oo, x]` in t. Call t *settled for K* if t lies in one of the intervals on which a box has
been verified for a parameter cell that contains K. The following holds at every moment:

> (I) The cells of the list and the finished cells cover the block. (II) If (K, L) is in the list with L not empty, then for every parameter in
> K every steady state with `sigma sqrt(UV)` has a t that is settled for K or lies in a ray of L. The settled t between the endpoints of the
> rays, or beyond the endpoint on a side without a ray, form an interval without gaps. (III) For a finished cell every such t is settled.

*Start.* The initial cells cover the block and L is empty.

*Marching.* If (M1)-(M4) fail for K, no box is computed and L does not change. If they hold, every steady state has t in `[x_0, x_1]`, where
the ends belong to K. If L is empty, the rays `[x, oo)` and `(-oo, x]` with the same x in `[x_0, x_1]` replace it; together they contain every
t. For a ray `[x, oo)` the program verifies boxes on `[x, y_1]`, `[y_1, y_2]`, ..., each starting at the double at which the last one ended.
Either it reaches `x_1`; then every t of the ray that can occur is settled, and the ray is dropped. Or a box fails at y; then `[x, y]` is
settled and the ray becomes `[y, oo)`. The same holds for `(-oo, x]` and `x_0`. If `x_1 <= x` at the start, no t beyond x can occur for K and
the ray is dropped without a box. So (II) is preserved, and if no ray is left (III) holds and K is finished.

*Halving.* If a ray is left, or (M1)-(M4) failed, K is replaced by two closed halves with a common side, and both receive the same L. This
preserves (I). A box that was verified for a cell containing K was verified for all parameters of that cell, so what is settled for K is settled for
its halves, and (II) carries over. What a half inherits is therefore only what was proved for all its parameters.

*End.* A cell that would have to be halved more than 14 times is reported and the program exits with code 1. If the list is empty, (I) and (III)
hold for the whole block. (M1)-(M4) were verified for every finished cell itself, not only for the cell from which it was obtained. For a given
parameter all steady states then have t in one interval on which `d ln G/dt > 0` by (M7), so there is at most one, and the calibrated economy
is one.

`certify_logistic.py` treats its cells in the same way: the ends of the intervals of alpha are exact doubles, the last is verified to be at
least the decimal threshold, and the interval of `r/delta` is enlarged by `2^-50`.

## The part `a_max <= .30`: `certify_application.py`

This program uses the interval arithmetic of mpmath with 25 digits. The constants `nu` and `tau`, the bound of W, the bound R of the ratio of
unmatched agents and the two Lambert values are proposed in floating point with a small margin and rounded to decimals. The margins only make
the checks succeed. The inequalities that these decimals must satisfy are then verified on interval endpoints: the bound R in
`1 + D(1 + sigma e^f sqrt(R)) <= R`, each Lambert value in `l e^l >= z`, the W used in the matrix against its upper bound, the range of alpha
against the largest static acceptance probability, and positive definiteness by bisection in alpha.
