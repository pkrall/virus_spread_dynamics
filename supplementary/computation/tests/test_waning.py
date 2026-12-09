"""Consistency test of the waning rule (Section 3.2(iv)) against the bounds of
Proposition A.8.1(a) and (b): X alone in scenario 1, finite start, three seeded
populations of Table 3, waning rate w = 0.01, r = 1e-3, 6,000 steps.  Also checks that
w -> 0 reproduces the variant without waning."""
import os
import sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from trtu_model.trtu import SCENARIOS
from trtu_model.cscp import example_cscps, CSCP
from trtu_model.coupled import CoupledSetup, run

UNIT, ALPHA, R, W, T = SCENARIOS[1], 0.1, 1e-3, 0.01, 6000


def main():
    L = UNIT.DE + UNIT.DI
    for c in example_cscps():
        G = CSCP(c).Gamma_total
        H = c.n * L
        B = ALPHA * G * (H + 1 / W) + UNIT.m / W
        rows = run(CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=None, T=T, r=R, w=W))
        tail = rows[T // 2:]
        assert all(r['I_X'] <= ALPHA * G + 1e-12 for r in rows), 'exposure intensity bound'
        assert max(r['a_X'] for r in tail) <= R * L * ALPHA * G, 'exposed/infectious bound'
        assert max(r['nonsusceptible'] for r in tail) <= R * B, 'non-susceptible bound'
        assert all(r['zeta'] <= r['nonsusceptible'] + 1e-15 for r in rows), 'zeta <= z + a'
        assert min(r['pI_X'] for r in tail) > 0.5 * rows[399]['pI_X'], 'endemicity of the unit'
        assert min(r['I_X'] for r in tail) > 0, 'persistence in the seeded population'
        # w -> 0 gives the variant without waning
        a = run(CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100, r=R))
        b = run(CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100, r=R, w=1e-13))
        assert max(abs(x['I_X'] - y['I_X']) for x, y in zip(a, b)) < 1e-12
        assert max(abs(x['z'] - y['z']) for x, y in zip(a, b)) < 1e-9
        print(f'CSCP_{c.name}: max non-susceptible {max(r["nonsusceptible"] for r in tail):.4f} '
              f'<= rB = {R * B:.4f}; late p_I,X {tail[-1]["pI_X"]:.5f}')
    print('waning rule: consistency test passed')


if __name__ == '__main__':
    main()
