"""Computer-assisted proofs of Lemma A.1.3 for the examples of Table 2 and of Online
Resource 1, Tables S1 and S2 (Appendix B.1.3).

Delayed state x_t = (p_S(t), p_N(t-1), ..., p_N(t-L)), L = D_E + D_I, d = D_E + 1, and
    F(s, h_1..h_L) = (q s g^K + m,  s (1 - g^K),  h_1, ..., h_{L-1}),
    g = 1 - tau sum_{j=d}^{L} q^j h_j.

For a scenario, the certificate consists of
 1. a bracket [N_lo, N_hi] with H(N_lo) > 0 > H(N_hi), H(N) = G(N) - N, which encloses
    p_N* (unique endemic fixed point, Lemma A.1.2), and the enclosure of X*;
 2. the box B of radius r around X* (max norm), the tube B_0 = B, B_{k+1} = F(B_k),
    k < P, and an interval enclosure of DF^P on B, whose row-sum norm bound c < 1 shows that
    F^P is a contraction on B with fixed point X*, so B is invariant under F^P;
 3. outward-rounded enclosures of the trajectory up to the first step at which it lies in
    B; from then on, all states lie in the tube, so the trajectory converges to X*;
 4. strict separation of each tabulated extremum from the enclosures at all other
    relevant steps before the entry step and from the range of p_N over the tube.
"""
from decimal import Decimal
from .interval import Iv, D, DOWN, UP, dist_sup


class Model:
    def __init__(self, tau, m, DE, DI):
        self.tau, self.m = D(tau), D(m)
        self.q = Iv(1) - Iv(self.m)
        assert self.q.lo == self.q.hi
        self.qd = self.q.lo
        self.DE, self.DI = DE, DI
        self.L = DE + DI
        self.d = DE + 1
        self.qpow = {}
        for j in range(0, self.L + 2):
            v = Iv(self.qd).powi(j) if j else Iv(1)
            assert v.lo == v.hi, 'q^j must be exact'
            self.qpow[j] = v.lo
        A = Iv(0)
        for j in range(self.d, self.L + 1):
            A = A + Iv(self.qpow[j])
        assert A.lo == A.hi, 'A_I must be exact'
        self.A = A.lo

    # ---- map and Jacobian ------------------------------------------------------------
    def g(self, x):
        acc = Iv(0)
        for j in range(self.d, self.L + 1):
            acc = acc + x[j] * self.qpow[j]
        return Iv(1) - acc * self.tau

    def F(self, x, K):
        g = self.g(x)
        gK = g.powr(K)
        s = x[0]
        s_new = s * gK * self.qd + self.m
        N = s * (Iv(1) - gK)
        return [s_new, N] + x[1:self.L]

    def jac(self, x, K):
        n = self.L + 1
        J = [[Iv(0)] * n for _ in range(n)]
        g = self.g(x)
        K = D(K) if not isinstance(K, Decimal) else K
        gK = g.powr(K)
        gK1 = g.powr(K - 1)
        s = x[0]
        J[0][0] = gK * self.qd
        J[1][0] = Iv(1) - gK
        common = s * gK1 * K * self.tau
        for j in range(self.d, self.L + 1):
            J[0][j] = -(common * self.qpow[j + 1])
            J[1][j] = common * self.qpow[j]
        for i in range(2, n):
            J[i][i - 1] = Iv(1)
        return J

    # ---- fixed point -----------------------------------------------------------------
    def H(self, N, K):
        """H(N) = (1 - (q/m) N)(1 - (1 - tau A N)^K) - N, interval evaluation."""
        N = N if isinstance(N, Iv) else Iv(N)
        qm = Iv(self.qd) / Iv(self.m)
        base = Iv(1) - N * (Iv(self.tau) * Iv(self.A))
        return (Iv(1) - qm * N) * (Iv(1) - base.powr(K)) - N

    def fixed_point(self, K, digits=70):
        """Bracket of p_N* by bisection with rigorous sign checks of H."""
        lo, hi = Decimal('1e-30'), self.m / self.qd
        hi = DOWN.multiply(hi, Decimal('0.999999'))
        assert self.H(Iv(lo), K).lo > 0 and self.H(Iv(hi), K).hi < 0
        eps = Decimal(10) ** (-digits)
        while hi - lo > eps:
            mid = DOWN.divide(DOWN.add(lo, hi), 2)
            h = self.H(Iv(mid), K)
            if h.lo > 0:
                lo = mid
            elif h.hi < 0:
                hi = mid
            else:
                break
        return lo, hi

    def fixed_state(self, Nlo, Nhi):
        N = Iv(Nlo, Nhi)
        qm = Iv(self.qd) / Iv(self.m)
        S = Iv(1) - qm * N
        return [S] + [N] * self.L


def matmul(A, B):
    n, k, m = len(A), len(B), len(B[0])
    C = [[Iv(0)] * m for _ in range(n)]
    for i in range(n):
        for j in range(m):
            acc = Iv(0)
            for t in range(k):
                a, b = A[i][t], B[t][j]
                if (a.lo == 0 and a.hi == 0) or (b.lo == 0 and b.hi == 0):
                    continue
                acc = acc + a * b
            C[i][j] = acc
    return C


def row_sum_norm(M):
    best = Decimal(0)
    for row in M:
        s = Decimal(0)
        for e in row:
            s = UP.add(s, e.mag())
        best = max(best, s)
    return best


def state_dist(x, y):
    return max(dist_sup(a, b) for a, b in zip(x, y))


def certify(model: Model, K_final, r, P, start, K_of_step=None, extrema=(), max_steps=5000,
            check_bracket=None, seed=None):
    """Run the certificate.

    start: 'naive' (seeding 0.01 m at step 0) or a state enclosure (list of Iv) at step 0.
    K_of_step(s): contact intensity used in the update at step s (default K_final).
    extrema: list of (label, kind, step, after) with kind 'max' or 'min'; the extremum at
             'step' must be strictly separated from all p_N(t) with t > after (t >= 0 if
             after is None), t != step, and from the tube range.
    Returns a dict with all results and the enclosures."""
    K_final = D(K_final) if not isinstance(K_final, Decimal) else K_final
    Kf = (lambda s: K_final) if K_of_step is None else K_of_step
    res = {}
    # 1. fixed point
    Nlo, Nhi = model.fixed_point(K_final)
    res['N_bracket'] = (Nlo, Nhi)
    if check_bracket:
        a, b = check_bracket
        res['H_at_published_bracket'] = (model.H(Iv(a), K_final), model.H(Iv(b), K_final))
    Xs = model.fixed_state(Nlo, Nhi)
    res['X_star'] = Xs
    # 2. box, tube, Jacobian bound
    r = D(r)
    B0 = [c.widen(r) for c in Xs]
    tube = [B0]
    J = None
    for k in range(P):
        Jk = model.jac(tube[-1], K_final)
        J = Jk if J is None else matmul(Jk, J)
        tube.append(model.F(tube[-1], K_final))
    res['norm_bound'] = row_sum_norm(J)
    res['tube'] = tube
    Nrange = tube[0][1]
    for b in tube:
        Nrange = Nrange.hull(b[1])
    res['tube_pN_range'] = Nrange
    # 3. trajectory enclosures up to the entry into the box
    if start == 'naive':
        sigma = model.m * Decimal('0.01')
        x = [Iv(1)] + [Iv(0)] * model.L
        pN = [Iv(0)]                      # p_N(0) = 0 (the seeding is p_Ntilde)
        s0 = x[0]
        x = [s0 * model.qd - Iv(sigma) * model.qd + model.m, Iv(sigma)] + x[1:model.L]
        t = 1
    else:
        x = list(start)
        pN = []
        t = 0
    states = {t: x}
    entry = None
    while t <= max_steps:
        if t > 0 or start != 'naive':
            dist = state_dist(x, Xs)
            if dist <= r and (K_of_step is None or all(Kf(s) == K_final for s in range(t, t + 50))):
                entry = t
                res['entry_distance'] = dist
                break
        x_new = model.F(x, Kf(t))
        pN.append(x_new[1])
        x = x_new
        t += 1
        states[t] = x
    res['entry_step'] = entry
    res['pN'] = pN  # pN[t] = enclosure of p_N(t), t = 0 .. entry-1
    res['state_at_entry'] = x
    # 4. extremum separation
    sep = []
    for label, kind, step, after in extrema:
        e = pN[step]
        others = [pN[u] for u in range(len(pN)) if u != step and (after is None or u > after)]
        if kind == 'max':
            ok = all(e.lo > o.hi for o in others) and e.lo > Nrange.hi
        else:
            ok = all(e.hi < o.lo for o in others) and e.hi < Nrange.lo
        sep.append((label, kind, step, e, ok))
    res['extrema'] = sep
    return res


def up12(x, digits=12):
    from decimal import Context, ROUND_CEILING
    return Context(prec=digits, rounding=ROUND_CEILING).plus(x)


def write_certificate(path, title, model, K_final, r, P, res, published=None):
    with open(path, 'w') as f:
        w = f.write
        w(f'{title}\n')
        w('=' * len(title) + '\n\n')
        w(f'Parameters: tau = {model.tau}, K = {K_final}, m = {model.m}, D_E = {model.DE}, '
          f'D_I = {model.DI}; 80-digit outward-rounded interval arithmetic.\n\n')
        Nlo, Nhi = res['N_bracket']
        w('1. Endemic fixed point\n')
        w(f'   H(N_lo) > 0 > H(N_hi) with\n   N_lo = {Nlo}\n   N_hi = {Nhi}\n')
        if 'H_at_published_bracket' in res:
            a, b = res['H_at_published_bracket']
            w(f'   Published bracket: H(lower) in {a.fmt(12)}, H(upper) in {b.fmt(12)}\n')
        w('   Enclosure of X* = (p_S*, p_N*, ..., p_N*):\n')
        w(f'   p_S* in {res["X_star"][0].fmt(30)}\n   p_N* in {res["X_star"][1].fmt(30)}\n\n')
        w(f'2. Box B: max-norm radius r = {r} around X*; tube B_0..B_{P} with B_(k+1) = F(B_k)\n')
        w(f'   ||DF^{P}(x)||_inf <= {up12(res["norm_bound"])} for all x in B '
          f'(row-sum norm of the interval product J_{P - 1} ... J_0)\n')
        w(f'   Range of p_N over the tube: {res["tube_pN_range"].fmt(20)}\n')
        for k, b in enumerate(res['tube']):
            w(f'   B_{k}: ' + ' x '.join(c.fmt(16) for c in b) + '\n')
        w('\n3. Trajectory\n')
        w(f'   Entry into B at step {res["entry_step"]}; ||X_t - X*||_inf <= '
          f'{res["entry_distance"]:.11E}\n')
        w(f'   State at entry: ' + ' x '.join(c.fmt(16) for c in res['state_at_entry']) + '\n')
        w('   Enclosures of p_N(t) before entry:\n')
        for t, e in enumerate(res['pN']):
            w(f'   {t:5d}  {e.fmt(16)}\n')
        w('\n4. Extrema (strict separation from all other relevant enclosures and from the tube range)\n')
        for label, kind, step, e, ok in res['extrema']:
            w(f'   {label}: {kind} at step {step}, p_N in {e.fmt(12)}  ->  {"certified" if ok else "NOT certified"}\n')
        if published:
            w('\nPublished values: ' + published + '\n')
