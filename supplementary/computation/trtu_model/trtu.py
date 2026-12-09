"""Turnover-renewed transmission units (TRTUs), Section 2.1 of the article.

Floating-point implementation of the single- and two-strain recursions.  The state at
step t is the delayed vector (p_S(t), c(t-1), ..., c(t-L)) with L = D_E + D_I, where c
is the cohort inflow into the exposed compartment.  In the model, c = p_Ntilde (new
exposures including seeding); in the finite-population variant of Section 3.2, c also
contains the exposed or infectious arrivals, c_V = p_Ntilde_V + m a_V / (1 - m).

Compartments follow from the cohort sums (2):
    p_E(t) = sum_{j=1}^{D_E} q^j c(t-j),   p_I(t) = sum_{j=D_E+1}^{L} q^j c(t-j),  q = 1 - m.
"""
from dataclasses import dataclass, field
import math

SEED_FRACTION = 0.01  # seeding value 0.01 m (Section 2.1)


@dataclass(frozen=True)
class UnitParams:
    tau: float
    K: float
    m: float
    DE: int
    DI: int

    @property
    def q(self):
        return 1.0 - self.m

    @property
    def L(self):
        return self.DE + self.DI


# Table 2 of the article
SCENARIOS = {
    1: UnitParams(0.05, 8, 0.025, 3, 4),
    2: UnitParams(0.05, 20, 0.035, 3, 4),
    3: UnitParams(0.12, 10, 0.035, 3, 4),
    4: UnitParams(0.12, 20, 0.035, 3, 4),
    5: UnitParams(0.12, 20, 0.020, 4, 5),
}


def A_I(m, DE, DI):
    """Expected number of steps an exposed individual spends infectious in the unit."""
    q = 1.0 - m
    return sum(q ** j for j in range(DE + 1, DE + DI + 1))


def R_df(tau, K, m, DE, DI, zeta=0.0):
    """Endemicity threshold R_df = (1 - zeta) tau K A_I (Section 2.1)."""
    return (1.0 - zeta) * tau * K * A_I(m, DE, DI)


def fixed_point(tau, K, m, DE, DI, zeta=0.0):
    """Endemic fixed point (p_S*, p_N*) of a single-strain unit (Lemma A.1.2), with an
    immune fraction zeta among the arrivals (Section 2.1).

    p_N* is the unique root in (0, (1 - zeta) m/q) of
    N = ((m(1 - zeta) - qN)/m)(1 - (1 - tau A_I N)^K).  Returns (1 - zeta, 0) if R_df <= 1.
    """
    q = 1.0 - m
    A = A_I(m, DE, DI)
    if R_df(tau, K, m, DE, DI, zeta) <= 1.0:
        return 1.0 - zeta, 0.0

    def g(x):  # Phi(x)/x: positive below the root, negative above it
        return ((1.0 - zeta) - q / m * x) * (-math.expm1(K * math.log1p(-tau * A * x))) / x - 1.0

    lo, hi = m * 1e-14, min((1.0 - zeta) * m / q, 1.0 / (tau * A)) * (1 - 1e-15)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    N = 0.5 * (lo + hi)
    return (1.0 - zeta) - q / m * N, N


class TwoStrainUnit:
    """Two-strain TRTU with the allocation rule (3).  A single-strain unit is the case
    in which Y is never seeded.

    step() advances from step t to t+1 and returns the quantities at step t.
    Optional inputs per step: seeding sigma_X, sigma_Y (Section 2.1), the immune
    fraction z among the arrivals (the constant zeta of Section 2.1 by default; the
    time-dependent zeta(t) of the finite-population variant, Section 3.2(ii)), the
    contact intensity K (Theorem 4), and exposed or infectious arrivals a_X, a_Y, which
    are used only by the alternative arrival rule of Online Resource 1, Section S1.5."""

    def __init__(self, tauX, tauY, K, m, DE, DI, zeta=0.0):
        self.tau = {'X': tauX, 'Y': tauY}
        self.zeta = zeta
        self.K = K
        self.m = m
        self.q = 1.0 - m
        self.DE, self.DI = DE, DI
        self.L = DE + DI
        self.wI = [self.q ** j for j in range(DE + 1, self.L + 1)]  # weights j = d..L
        self.wE = [self.q ** j for j in range(1, DE + 1)]
        self.pS = 1.0 - zeta
        self.pR = zeta
        # histories: index 0 holds c(t-1), index L-1 holds c(t-L)
        self.hist = {'X': [0.0] * self.L, 'Y': [0.0] * self.L}
        self.t = 0

    # ---- initial states -------------------------------------------------------------
    def set_naive(self, t0=0):
        self.pS, self.pR, self.t = 1.0 - self.zeta, self.zeta, t0
        self.hist = {'X': [0.0] * self.L, 'Y': [0.0] * self.L}

    def set_fixed_point(self, strain='X', t0=0, K=None):
        """Constant fixed-point history of one strain (shift extension)."""
        K = self.K if K is None else K
        pS, pN = fixed_point(self.tau[strain], K, self.m, self.DE, self.DI, self.zeta)
        other = 'Y' if strain == 'X' else 'X'
        self.pS = pS
        self.hist = {strain: [pN] * self.L, other: [0.0] * self.L}
        self.pR = 1.0 - pS - pN * (sum(self.wE) + sum(self.wI))
        self.t = t0
        return pS, pN

    # ---- observables ------------------------------------------------------------------
    def infectious(self, V):
        h = self.hist[V]
        return sum(w * h[j - 1] for w, j in zip(self.wI, range(self.DE + 1, self.L + 1)))

    def exposed(self, V):
        h = self.hist[V]
        return sum(w * h[j - 1] for w, j in zip(self.wE, range(1, self.DE + 1)))

    # ---- one update ---------------------------------------------------------------------
    def step(self, sigma_X=0.0, sigma_Y=0.0, a_X=0.0, a_Y=0.0, z=None, K=None):
        K = self.K if K is None else K
        z = self.zeta if z is None else z
        m, q = self.m, self.q
        pI = {V: self.infectious(V) for V in 'XY'}
        pE = {V: self.exposed(V) for V in 'XY'}
        weight = {V: self.tau[V] * pI[V] for V in 'XY'}
        total_w = weight['X'] + weight['Y']
        lam = -math.expm1(K * math.log1p(-total_w)) if total_w > 0 else 0.0
        pS = self.pS
        pN = {V: (lam * pS * weight[V] / total_w if weight[V] > 0 else 0.0) for V in 'XY'}
        sig = {'X': sigma_X, 'Y': sigma_Y}
        sig_tot = sigma_X + sigma_Y
        pNt = {V: pN[V] * (1.0 - sig_tot / pS) + sig[V] for V in 'XY'}
        cohort = {V: pNt[V] + m * (a_X if V == 'X' else a_Y) / q for V in 'XY'}
        out = dict(t=self.t, pS=pS, pE_X=pE['X'], pE_Y=pE['Y'], pI_X=pI['X'], pI_Y=pI['Y'],
                   pR=self.pR, pN_X=pN['X'], pN_Y=pN['Y'], pNt_X=pNt['X'], pNt_Y=pNt['Y'],
                   lam=lam)
        # update to t+1
        oldest = {V: self.hist[V][-1] for V in 'XY'}
        self.pS = (pS - pNt['X'] - pNt['Y']) * q + m * (1.0 - a_X - a_Y - z)
        self.pR = self.pR * q + q ** (self.L + 1) * (oldest['X'] + oldest['Y']) + m * z
        for V in 'XY':
            self.hist[V] = [cohort[V]] + self.hist[V][:-1]
        self.t += 1
        return out


def run_single(p: UnitParams, T, seed_step=0, K_of_step=None, start='naive', K0=None):
    """Single-strain trajectory for steps 0..T.

    start='naive': naive unit, seeding 0.01 m at seed_step.
    start='fixed': fixed point of contact intensity K0 at step 0 (shift extension);
    K_of_step(s) gives the contact intensity used at step s.
    Returns a list of per-step dicts."""
    u = TwoStrainUnit(p.tau, p.tau, p.K, p.m, p.DE, p.DI)
    if start == 'fixed':
        u.set_fixed_point('X', K=K0 if K0 is not None else p.K)
    rows = []
    for s in range(T + 1):
        sigma = SEED_FRACTION * p.m if (start == 'naive' and s == seed_step) else 0.0
        K = K_of_step(s) if K_of_step else p.K
        rows.append(u.step(sigma_X=sigma, K=K))
    return rows


def run_replacement(p: UnitParams, ratio, T, seed_step=0, extra_sigma=None):
    """X at its X-only fixed point, Y with tau_Y = ratio * tau_X seeded with 0.01 m at
    seed_step.  extra_sigma(t, rows) -> (sX, sY) adds further seeding (remark on
    re-importation).  Returns per-step dicts for steps 0..T."""
    u = TwoStrainUnit(p.tau, ratio * p.tau, p.K, p.m, p.DE, p.DI)
    u.set_fixed_point('X')
    rows = []
    for t in range(T + 1):
        sX, sY = (extra_sigma(t, rows) if extra_sigma else (0.0, 0.0))
        if t == seed_step:
            sY += SEED_FRACTION * p.m
        rows.append(u.step(sigma_X=sX, sigma_Y=sY))
    return rows


def local_extrema(x, start=1):
    """Indices of strict local maxima and minima of a sequence (plateaus of equal values
    are not counted)."""
    mx, mn = [], []
    for t in range(max(start, 1), len(x) - 1):
        if x[t] > x[t - 1] and x[t] > x[t + 1]:
            mx.append(t)
        elif x[t] < x[t - 1] and x[t] < x[t + 1]:
            mn.append(t)
    return mx, mn
