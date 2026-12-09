"""Continuously seeded complementary populations (CSCPs), Section 2.3 and Appendix C.

A cluster state counts the members of a cluster of size n in the substates
S, [E,1..D_E], [I,1..D_I], R.  Within a cluster, transmission is a chain binomial: each
susceptible member is exposed with probability 1 - (1 - rho_bar)^i, i = number of
infectious members, while exposed and infectious members advance by one substate and
members leaving [I, D_I] are removed.  Each infectious member seeds new clusters at the
expected rate rho per step.

The expected abundances mu(c) of cluster states evolve by the linear recursion of
Appendix C:
    mu_t(c_seed) = kappa(t) + rho * i(mu_{t-1}),
    mu_t(l)      = sum_k mu_{t-1}(k) P(k, l)          (l != c_seed),
and the exposure intensity is I(t) = number of members in [E,1] = sum_a h(a) kappa(t-a).
Completed clusters (no exposed or infectious member) are kept as absorbing states so that
removed members can be counted in the finite-population variant.
"""
from dataclasses import dataclass
from math import comb
import numpy as np


class ClusterChain:
    """State space and transition structure of the in-cluster chain (Appendix C)."""

    def __init__(self, n, DE, DI):
        self.n, self.DE, self.DI = n, DE, DI
        width = 2 + DE + DI  # S, E1..E_DE, I1..I_DI, R
        seed = tuple([n - 1, 1] + [0] * (DE - 1) + [0] * DI + [0])
        states, index = [seed], {seed: 0}
        src, dst, Sc, jc, Ic = [], [], [], [], []
        k = 0
        while k < len(states):
            c = states[k]
            S = c[0]
            E = list(c[1:1 + DE])
            I = list(c[1 + DE:1 + DE + DI])
            R = c[-1]
            itot = sum(I)
            jrange = range(S + 1) if itot > 0 else range(1)
            for j in jrange:
                newE = [j] + E[:-1]
                newI = [E[-1]] + I[:-1]
                l = tuple([S - j] + newE + newI + [R + I[-1]])
                if l not in index:
                    index[l] = len(states)
                    states.append(l)
                src.append(k); dst.append(index[l]); Sc.append(S); jc.append(j); Ic.append(itot)
            k += 1
        self.states = states
        self.index = index
        self.seed_index = 0
        arr = np.array(states, dtype=float)
        self.S = arr[:, 0]
        self.E1 = arr[:, 1]
        self.Ecount = arr[:, 1:1 + DE].sum(axis=1)
        self.Icount = arr[:, 1 + DE:1 + DE + DI].sum(axis=1)
        self.R = arr[:, -1]
        self.active = (self.Ecount + self.Icount) > 0
        self.src = np.array(src)
        self.dst = np.array(dst)
        self.Sc = np.array(Sc, dtype=float)
        self.jc = np.array(jc, dtype=float)
        self.Ic = np.array(Ic, dtype=float)
        self.binom = np.array([comb(int(s), int(j)) for s, j in zip(Sc, jc)], dtype=float)
        self.size = len(states)
        self._cache = {}

    def probs(self, rho_bar):
        key = float(rho_bar)
        if key not in self._cache:
            p = 1.0 - (1.0 - rho_bar) ** self.Ic
            pr = self.binom * p ** self.jc * (1.0 - p) ** (self.Sc - self.jc)
            self._cache[key] = pr
        return self._cache[key]

    def propagate(self, mu, rho_bar):
        """One step of the in-cluster kernel applied to an abundance vector (no seeding)."""
        w = mu[self.src] * self.probs(rho_bar)
        return np.bincount(self.dst, weights=w, minlength=self.size)

    def age_profile(self, rho_bar, amax=None):
        """Distribution of the chain started in the seeding state, ages 0..amax.
        Returns arrays Gamma_vec_C(a) (expected exposed so far), ibar(a) (expected
        infectious), and the list of distributions."""
        H = self.n * (self.DE + self.DI)
        amax = H if amax is None else amax
        dist = np.zeros(self.size)
        dist[self.seed_index] = 1.0
        G, ib, dists = [], [], []
        for a in range(amax + 1):
            dists.append(dist)
            G.append(self.n - dist @ self.S)
            ib.append(dist @ self.Icount)
            dist = self.propagate(dist, rho_bar)
        return np.array(G), np.array(ib), dists


_chains = {}


def chain(n, DE, DI):
    key = (n, DE, DI)
    if key not in _chains:
        _chains[key] = ClusterChain(n, DE, DI)
    return _chains[key]


@dataclass
class CSCPParams:
    n: int
    rho_bar: float
    rho: float
    DE: int
    DI: int
    name: str = ''


def in_cluster_cascade_size(n, rho_bar, DE, DI):
    """Gamma_C* (expected in-cluster cascade size, seed included)."""
    G, _, _ = chain(n, DE, DI).age_profile(rho_bar)
    return float(G[-1])


def solve_rho_bar(n, target, DE, DI, tol=1e-15):
    """Bisection for the in-cluster probability with Gamma_C* = target (Section 3.3)."""
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if in_cluster_cascade_size(n, mid, DE, DI) < target:
            lo = mid
        else:
            hi = mid
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


class CSCP:
    """Derived quantities of a single-strain CSCP for fixed parameters."""

    def __init__(self, p: CSCPParams):
        self.p = p
        self.chain = chain(p.n, p.DE, p.DI)
        H = p.n * (p.DE + p.DI)
        self.H = H
        G, ib, dists = self.chain.age_profile(p.rho_bar, amax=H + p.DE + p.DI + 1)
        self.Gvec_C = G
        self.ibar = ib
        self.dists = dists
        self.Gamma_C = float(G[-1])
        self.R_c = self.Gamma_C * p.rho * p.DI
        self.Gamma_total = self.Gamma_C / (1.0 - self.R_c) if self.R_c < 1 else float('inf')
        # beta(a+1) = rho * ibar(a)
        self.beta = np.concatenate([[0.0], p.rho * ib])  # beta[b], b >= 0 (beta[0] = 0)

    def kernel(self, amax):
        """Response kernel h(a), a = 0..amax (Section 2.3)."""
        beta = self.beta
        B = np.zeros(amax + 1)
        B[0] = 1.0
        nb = len(beta)
        for a in range(1, amax + 1):
            lo = max(0, a - nb + 1)
            s = 0.0
            for u in range(lo, a):
                s += B[u] * beta[a - u]
            B[a] = s
        dG = np.diff(np.concatenate([[0.0], self.Gvec_C]))  # Gvec_C(a) - Gvec_C(a-1)
        h = np.convolve(B, dG)[:amax + 1]
        return h

    def decay_factor(self):
        """Unique lambda in (0,1) with sum_b beta(b) lambda^-b = 1 (Section 2.3)."""
        if self.p.rho == 0:
            return 0.0
        b = np.arange(len(self.beta))
        lo, hi = 1e-12, 1.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if np.sum(self.beta * mid ** (-b.astype(float))) > 1:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    def stationary_abundance(self, k):
        """Abundance of active cluster states for constant seeding k since -infinity
        (shift extension).  Clusters are seeded at the rate s = k / (1 - R_c), and the
        abundance of state c is s * sum_a Pr(Y_a = c)."""
        s = k / (1.0 - self.R_c)
        mu = np.zeros(self.chain.size)
        for d in self.dists:
            mu += d
        mu *= s
        mu[~self.chain.active] = 0.0  # completed clusters are not needed in the model
        return mu


class Abundance:
    """Expected cluster-state abundances of one strain, advanced step by step.

    step(kappa, rho_bar, rho, accept) applies the recursion of Appendix C; 'accept' is
    the probability that a seeding lands on an unaffected cluster (1 in the model,
    1 - u(t-1) in the finite-population variant)."""

    def __init__(self, ch: ClusterChain, mu0=None):
        self.ch = ch
        self.mu = np.zeros(ch.size) if mu0 is None else mu0.copy()

    def infectious(self):
        return float(self.mu @ self.ch.Icount)

    def exposed_or_infectious(self):
        return float(self.mu @ (self.ch.Ecount + self.ch.Icount))

    def removed(self):
        return float(self.mu @ self.ch.R)

    def new_exposures(self):
        return float(self.mu @ self.ch.E1)

    def step(self, kappa, rho_bar, rho, accept=1.0):
        seeds = accept * (kappa + rho * self.infectious())
        mu = self.ch.propagate(self.mu, rho_bar)
        mu[self.ch.seed_index] += seeds
        self.mu = mu
        return seeds


# The three seeded populations of Section 3.3 (Gamma_total = 10, D_E = 3, D_I = 4)
RHO_BAR_X2 = 0.06094531916  # Gamma_C* = 4, n = 7 (Section 3.3 prints 0.06095)
RHO_BAR_X3 = 0.08131295535  # Gamma_C* = 3, n = 5 (Section 3.3 prints 0.081313)


def example_cscps(DE=3, DI=4, Gamma_total=10.0, exact=True):
    """CSCP_x1 (mass action), CSCP_x2 (n = 7, Gamma_C* = 4), CSCP_x3 (n = 5, Gamma_C* = 3).

    With exact=True, the in-cluster probabilities are recomputed by bisection; the
    cross-cluster rates are rho = (1 - Gamma_C/Gamma_total)/(Gamma_C D_I)."""
    rb2 = solve_rho_bar(7, 4.0, DE, DI) if exact else RHO_BAR_X2
    rb3 = solve_rho_bar(5, 3.0, DE, DI) if exact else RHO_BAR_X3
    out = []
    for name, n, rb, GC in (('x1', 1, 0.0, 1.0), ('x2', 7, rb2, 4.0), ('x3', 5, rb3, 3.0)):
        rho = (1.0 - GC / Gamma_total) / (GC * DI)
        out.append(CSCPParams(n, rb, rho, DE, DI, name))
    return out
