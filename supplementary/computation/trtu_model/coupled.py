"""Coupled TRTA/CSCP system (Section 2.4) and its finite-population variant (Section 3.2).

One transmission unit (weight 1, population normalized to one) seeds two strain-specific
seeded populations at the rates kappa_V(t) = alpha p_I,V(t).  Exposure intensities are
expected exposures per step and per individual in the transmission unit.

Order of computation at step t:
  1. p_I,V(t) from the unit's history  ->  kappa_V(t)
  2. cluster abundances at step t (seeds at t, in-cluster transitions from t-1)
     -> I_V(t), and, in the variant, a_V(t), z(t), u(t)
  3. exposures of the unit at step t and its update to t+1 (with arrivals a_V(t), z(t)).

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
    # variant only: exposed or infectious arrivals a_V(t) (Section 3.2 (ii)); False sets
    # a_V = 0 (remark on the scale of the approximation: effect of infected arrivals)
    infected_arrivals: bool = True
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
            newX = abX.step(kX, rb, rho, accept)
            newY = abY.step(kY, rb, rho, accept)
        u_aff = u_aff + r * n * (newX + newY)
        IX, IY = abX.new_exposures(), abY.new_exposures()
        if setup.infected_arrivals:
            aX = r * abX.exposed_or_infectious()
            aY = r * abY.exposed_or_infectious()
        else:
            aX = aY = 0.0
        z = r * (abX.removed() + abY.removed()) + r * D
        sX = sY = 0.0
        if setup.start == 'naive' and setup.seed_X is not None and t == setup.seed_X:
            sX += SEED_FRACTION * up.m
        if setup.seed_Y is not None and t == setup.seed_Y:
            sY += SEED_FRACTION * up.m
        if setup.extra_sigma is not None:
            eX, eY = setup.extra_sigma(t, I_prev)
            sX += eX
            sY += eY
        o = unit.step(sigma_X=sX, sigma_Y=sY, a_X=aX, a_Y=aY, z=z)
        D += up.m * (1.0 - o['pS'] + o['pNt_X'] + o['pNt_Y'])
        o.update(kappa_X=kX, kappa_Y=kY, I_X=IX, I_Y=IY, new_clusters_X=newX,
                 new_clusters_Y=newY, a_X=aX, a_Y=aY, z=z, u=u_aff,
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
