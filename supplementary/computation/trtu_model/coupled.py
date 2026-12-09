"""Coupled TRTA/CSCP system (Section 2.4) and its finite-population variant (Section 3.2).

One transmission unit (weight 1, population normalized to one) seeds two strain-specific
seeded populations at the rates kappa_V(t) = alpha p_I,V(t).  Exposure intensities are
expected exposures per step and per individual in the transmission unit.

Order of computation at step t:
  1. p_I,V(t) from the unit's history  ->  kappa_V(t)
  2. cluster abundances at step t (seeds at t, in-cluster transitions from t-1)
     -> I_V(t), and, in the variant, a_V(t), z(t), u(t)
  3. exposures of the unit at step t and its update to t+1, with the immune fraction
     zeta(t) = z(t) / (1 - a_X(t) - a_Y(t)) among the arrivals.

Finite-population variant (Section 3.2), r = N_U / N_C:
  (i)   departures: D(t) grows by m (1 - p_S + p_Ntilde_X + p_Ntilde_Y) per update;
        account='conserving' also subtracts m zeta(t) (Online Resource 1, Section S1.4);
  (ii)  arrivals are drawn from the members who are neither exposed nor infectious:
        immune with probability zeta(t), else susceptible.  arrivals='admit_infected'
        gives the alternative rule of Online Resource 1, Section S1.5 (exposed or
        infectious with probability a_V(t), immune with probability z(t));
  (iii) a seeding lands on an unaffected cluster with probability 1 - u(t-1); the new
        clusters are capped by min{1, M/J(t)}, M = N_U/(rn) clusters, J(t) seedings;
  (iv)  waning at rate w: a cluster seeded at step s counts in u(t) and in z(t) with
        the weight min{1, (1 - w)^(t - s - H)}, H = nL; D is multiplied by 1 - w.

With r = 0 the variant is the model.
"""
from dataclasses import dataclass, field
from typing import Callable, Optional
import numpy as np

from .trtu import TwoStrainUnit, UnitParams, fixed_point, SEED_FRACTION, A_I
from .cscp import CSCP, CSCPParams, Abundance


@dataclass
class CoupledSetup:
    unit: UnitParams            # parameters of X in the unit (tau = tau_X)
    ratio: float                # tau_Y / tau_X
    cscp: CSCPParams            # identical CSCP parameters for X and Y
    alpha: float = 0.1
    start: str = 'stationary'   # 'stationary' (X-only steady state) or 'naive'
    seed_X: Optional[int] = 0   # naive start: step at which X is seeded
    seed_Y: Optional[int] = 50  # step at which Y is seeded (None: never)
    T: int = 1000
    r: float = 0.0              # N_U / N_C (finite-population variant); 0 = model
    w: float = 0.0              # waning rate, Section 3.2(iv)
    arrivals: str = 'section_3_2'   # or 'admit_infected' (Online Resource 1, Section S1.5)
    account: str = 'section_3_2'    # or 'conserving' (Online Resource 1, Section S1.4)
    # optional perturbation of the CSCP parameters: f(t) -> (rho_bar, rho)
    cscp_params_at: Optional[Callable] = None
    # optional return seeding into the unit (remark on re-importation):
    # f(t, I_prev) -> (sigma_X, sigma_Y) added to the seeding rule of Section 2.1
    extra_sigma: Optional[Callable] = None
    init_state: Optional[dict] = None  # explicit initial state (overrides 'start')


def x_only_levels(setup: CoupledSetup):
    """X-only fixed point of the unit and stationary exposure intensity of X."""
    u = setup.unit
    pS, pN = fixed_point(u.tau, u.K, u.m, u.DE, u.DI)
    pI = pN * A_I(u.m, u.DE, u.DI)
    c = CSCP(setup.cscp)
    return dict(pS=pS, pN=pN, pI=pI, kappa=setup.alpha * pI, I=setup.alpha * pI * c.Gamma_total,
                Gamma_total=c.Gamma_total)


def run(setup: CoupledSetup):
    up, cp = setup.unit, setup.cscp
    unit = TwoStrainUnit(up.tau, setup.ratio * up.tau, up.K, up.m, up.DE, up.DI)
    cs = CSCP(cp)
    ch = cs.chain
    abX, abY = Abundance(ch), Abundance(ch)
    if setup.init_state is not None:
        st = setup.init_state
        unit.pS, unit.pR = st['pS'], st['pR']
        unit.hist = {V: list(st['hist'][V]) for V in 'XY'}
        abX.mu, abY.mu = st['muX'].copy(), st['muY'].copy()
    elif setup.start == 'stationary':
        pS, pN = unit.set_fixed_point('X')
        pI = pN * A_I(up.m, up.DE, up.DI)
        abX.mu = cs.stationary_abundance(setup.alpha * pI)
    elif setup.start == 'naive':
        unit.set_naive()
    else:
        raise ValueError(setup.start)

    r, n = setup.r, cp.n
    H = n * (up.DE + up.DI)
    waning = setup.w > 0 and r > 0
    if waning and setup.cscp_params_at is not None:
        raise ValueError('waning is implemented for constant CSCP parameters')
    Rfinal = None
    if waning:
        # expected removed members of a cluster seeded c steps ago (in-cluster chain)
        Rfinal = [float(d @ ch.R) for d in cs.dists]
    cohorts = []     # newly seeded clusters (both strains) per step, for waning
    u_aff = 0.0      # affected fraction of clusters u(t-1)
    D = 0.0          # departed non-susceptibles per individual in the units
    rows = []
    I_prev = {'X': abX.new_exposures(), 'Y': abY.new_exposures()}
    for t in range(setup.T + 1):
        pI_X, pI_Y = unit.infectious('X'), unit.infectious('Y')
        kX, kY = setup.alpha * pI_X, setup.alpha * pI_Y
        if setup.cscp_params_at is not None:
            rb, rho = setup.cscp_params_at(t)
        else:
            rb, rho = cp.rho_bar, cp.rho
        if t == 0 and setup.start == 'stationary' and setup.init_state is None:
            # the stationary state already contains step 0
            newX = newY = 0.0
        else:
            accept = 1.0 - u_aff
            J = kX + rho * abX.infectious() + kY + rho * abY.infectious()
            if r > 0 and r * n * J > 1.0:   # cap min{1, M/J(t)}, Section 3.2(iii)
                accept /= r * n * J
            newX = abX.step(kX, rb, rho, accept)
            newY = abY.step(kY, rb, rho, accept)
        if waning:
            cohorts.append(newX + newY)
            ages = range(len(cohorts) - 1, -1, -1)
            wts = [min(1.0, (1.0 - setup.w) ** (a - H)) for a in ages]
            u_aff = r * n * sum(c * wt for c, wt in zip(cohorts, wts))
            rem = sum(c * wt * Rfinal[min(a, len(Rfinal) - 1)]
                      for c, wt, a in zip(cohorts, wts, ages))
        else:
            u_aff = u_aff + r * n * (newX + newY)
            rem = abX.removed() + abY.removed()
        IX, IY = abX.new_exposures(), abY.new_exposures()
        aX = r * abX.exposed_or_infectious()
        aY = r * abY.exposed_or_infectious()
        z = r * rem + r * D
        sX = sY = 0.0
        if setup.start == 'naive' and setup.seed_X is not None and t == setup.seed_X:
            sX += SEED_FRACTION * up.m
        if setup.seed_Y is not None and t == setup.seed_Y:
            sY += SEED_FRACTION * up.m
        if setup.extra_sigma is not None:
            eX, eY = setup.extra_sigma(t, I_prev)
            sX += eX
            sY += eY
        if setup.arrivals == 'admit_infected':
            zeta = z
            o = unit.step(sigma_X=sX, sigma_Y=sY, a_X=aX, a_Y=aY, z=z)
        else:
            zeta = z / (1.0 - aX - aY) if r > 0 else 0.0
            o = unit.step(sigma_X=sX, sigma_Y=sY, z=zeta)
        D = D * (1.0 - setup.w) + up.m * (1.0 - o['pS'] + o['pNt_X'] + o['pNt_Y'])
        if setup.account == 'conserving':
            D -= up.m * zeta
        o.update(kappa_X=kX, kappa_Y=kY, I_X=IX, I_Y=IY, new_clusters_X=newX,
                 new_clusters_Y=newY, a_X=aX, a_Y=aY, z=z, zeta=zeta, u=u_aff,
                 nonsusceptible=aX + aY + z, iX=abX.infectious(), iY=abY.infectious())
        rows.append(o)
        I_prev = {'X': IX, 'Y': IY}
    return rows


def snapshot(setup: CoupledSetup, rows_needed_T):
    """Run X alone (seed_Y=None) for rows_needed_T steps and return the final state, for
    use as init_state (e.g. the X-only steady state with return seeding)."""
    import copy
    s = copy.copy(setup)
    s.seed_Y = None
    s.T = rows_needed_T
    up, cp = s.unit, s.cscp
    unit = TwoStrainUnit(up.tau, s.ratio * up.tau, up.K, up.m, up.DE, up.DI)
    # re-run with access to internal state
    cs = CSCP(cp)
    abX, abY = Abundance(cs.chain), Abundance(cs.chain)
    pS, pN = unit.set_fixed_point('X')
    abX.mu = cs.stationary_abundance(s.alpha * pN * A_I(up.m, up.DE, up.DI))
    I_prev = {'X': abX.new_exposures(), 'Y': 0.0}
    for t in range(rows_needed_T):
        kX = s.alpha * unit.infectious('X')
        if t > 0:
            abX.step(kX, cp.rho_bar, cp.rho)
        IX = abX.new_exposures()
        eX, eY = s.extra_sigma(t, I_prev) if s.extra_sigma else (0.0, 0.0)
        unit.step(sigma_X=eX, sigma_Y=eY)
        I_prev = {'X': IX, 'Y': 0.0}
    return dict(pS=unit.pS, pR=unit.pR, hist={V: list(unit.hist[V]) for V in 'XY'},
                muX=abX.mu.copy(), muY=abY.mu.copy(), I_prev=I_prev)


# ---- replacement measures (Tables 3, 4 and S3) -----------------------------------------
def first_step(seq, cond, start):
    for t in range(start, len(seq)):
        if cond(seq[t]):
            return t
    return None


def share_time(numY, numX, seed_step):
    """Counted steps (both included) from the first step after the seeding of Y at which
    the Y share reaches 1% to the first step at which it reaches 95%."""
    share = [y / (x + y) if (x + y) > 0 else 0.0 for x, y in zip(numX, numY)]
    t1 = first_step(share, lambda s: s >= 0.01, seed_step + 1)
    t95 = first_step(share, lambda s: s >= 0.95, seed_step + 1)
    return (t95 - t1 + 1) if (t1 is not None and t95 is not None) else None


def decline_times(x, level, seed_step):
    """Elapsed steps after the seeding of Y until x falls to 1% of level, and elapsed
    steps from the first step at or below 90% to the first step at or below 1%
    (None if x is already below 90% at the seeding of Y)."""
    t1 = first_step(x, lambda v: v <= 0.01 * level, seed_step)
    if t1 is None:
        return None, None
    if x[seed_step] <= 0.9 * level:
        return t1 - seed_step, None
    t90 = first_step(x, lambda v: v <= 0.9 * level, seed_step)
    return t1 - seed_step, t1 - t90
