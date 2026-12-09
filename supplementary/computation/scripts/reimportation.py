"""Online Resource 1, Section S1.1: re-importation of the incumbent and return seeding; two numerical
experiments outside the model.

1. Scenario 1, tau_Y = 2 tau_X, started at the X-only fixed point; after the introduction
   of Y, X is imported at a constant rate, sigma_X(t) = eps m, through the seeding rule of
   Section 2.1.
2. The three coupled systems of Table 3 with return seeding sigma_V(t) = phi I_V(t-1) for
   both strains at every step.  The X-only steady state with return seeding is reached by
   running X alone; then Y is seeded."""
from common import Checker, save_table
from trtu_model.trtu import SCENARIOS, run_replacement, fixed_point
from trtu_model.cscp import example_cscps
from trtu_model.coupled import CoupledSetup, run, snapshot, decline_times

UNIT = SCENARIOS[1]


def main():
    ck = Checker('reimportation')
    _, pN = fixed_point(UNIT.tau, UNIT.K, UNIT.m, UNIT.DE, UNIT.DI)
    lines = []
    for eps, floor_pub, t_pub in ((1e-5, 0.0035, 82), (1e-4, 0.035, 82), (1e-3, 0.35, 84)):
        rows = run_replacement(UNIT, 2.0, 4000, seed_step=0,
                               extra_sigma=lambda t, r, e=eps: ((e * UNIT.m) if t > 0 else 0.0, 0.0))
        x = [r['pN_X'] for r in rows]
        floor = 100 * x[-1] / pN
        t1 = decline_times(x, pN, 0)[0]
        lines.append(['import', eps, f'{floor:.4f}% of p_N,X*', t1, '', ''])
        ck.equal(f'eps={eps}: floor of X exposures generated in the unit (% of p_N,X*)', floor,
                 floor_pub, len(str(floor_pub).split('.')[1]), 'Online Resource 1, Section S1.1')
        ck.equal(f'eps={eps}: steps until X falls to 1%', t1, t_pub, None, 'Online Resource 1, Section S1.1')

    pub_unit = {0.001: (83, 83), 0.01: (115, 143), 0.1: (337, 510)}
    pub_cscp = {0.001: (301, 187, 210), 0.01: (321, 200, 225), 0.1: (654, 415, 463)}
    pub_inflow = {0.001: 0.1, 0.01: 1.1, 0.1: 19}
    for phi in (0.001, 0.01, 0.1):
        unit_times, cscp_times, inflows = [], [], []
        for c in example_cscps():
            ret = (lambda t, I, f=phi: (f * I['X'], f * I['Y']))
            st = snapshot(CoupledSetup(UNIT, 2.0, c, extra_sigma=ret), 8000)
            rows = run(CoupledSetup(UNIT, 2.0, c, seed_Y=50, T=1500, extra_sigma=ret, init_state=st))
            IX = [r['I_X'] for r in rows]; pNX = [r['pN_X'] for r in rows]
            inflow = 100 * phi * IX[49] / UNIT.m
            tu = decline_times(pNX, pNX[49], 50)[0]
            tc = decline_times(IX, IX[49], 50)[0]
            unit_times.append(tu); cscp_times.append(tc); inflows.append(inflow)
            lines.append(['return', phi, f'{inflow:.1f}% of inflow exposed (CSCP_{c.name})', tu, tc, c.name])
        ck.equal(f'phi={phi}: exposed share of the turnover inflow (%)', max(inflows), pub_inflow[phi],
                 0 if phi == 0.1 else 1, 'Online Resource 1, Section S1.1')
        ck.equal(f'phi={phi}: shortest unit time to 1%', min(unit_times), pub_unit[phi][0], None,
                 'Online Resource 1, Section S1.1')
        ck.equal(f'phi={phi}: longest unit time to 1%', max(unit_times), pub_unit[phi][1], None,
                 'Online Resource 1, Section S1.1')
        for c, tc, e in zip(('x1', 'x2', 'x3'), cscp_times, pub_cscp[phi]):
            ck.equal(f'phi={phi}: CSCP_{c} time to 1%', tc, e, None, 'Online Resource 1, Section S1.1')
    save_table('reimportation', ['experiment', 'rate', 'floor / inflow', 'unit: steps to 1%',
                                 'CSCP: steps to 1%', 'CSCP'], lines,
               'Online Resource 1, Section S1.1: re-importation of the incumbent (scenario 1, tau_Y = 2 tau_X).')
    return ck.report()


if __name__ == '__main__':
    main()
