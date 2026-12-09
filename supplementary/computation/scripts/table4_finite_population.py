"""Table 4: replacement times in the finite-population variant of Section 3.2, and the
numbers in the remark on the scale of the approximation after Theorem 5.

Finite start: X is seeded into a naive transmission unit at step 0 with no clusters
affected (C0 = D0 = 0), Y (tau_Y = 2 tau_X) is introduced at step 400, times are counted
from then, and the run ends at step 1,100.  r = N_U/N_C; r = 0 is the model."""
from common import Checker, save_table, plt, savefig
from trtu_model.trtu import SCENARIOS
from trtu_model.cscp import example_cscps
from trtu_model.coupled import CoupledSetup, run, x_only_levels, share_time, decline_times

UNIT = SCENARIOS[1]
R_VALUES = [('0 (model)', lambda n: 0.0), ('2e-5', lambda n: 2e-5), ('2e-4', lambda n: 2e-4),
            ('1e-3', lambda n: 1e-3), ('1/(100n)', lambda n: 1.0 / (100 * n))]
PUBLISHED = {
    '0 (model)': ((151, 299, 239), (102, 185, 128), (111, 209, 151)),
    '2e-5': ((150, 298, 238), (102, 185, 128), (111, 208, 151)),
    '2e-4': ((149, 291, 233), (102, 184, 128), (111, 206, 150)),
    '1e-3': ((141, 267, 229), (100, 179, 131), (109, 198, 152)),
    '1/(100n)': ((110, 171, None), (100, 176, 140), (106, 189, None)),
}


def main():
    ck = Checker('table4_finite_population')
    cscps = example_cscps()
    table, runs, computed = [], {}, {}
    for lab, rf in R_VALUES:
        line = [lab]
        for j, c in enumerate(cscps):
            setup = CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100, r=rf(c.n))
            rows = run(setup)
            runs[(lab, c.name)] = rows
            lv = x_only_levels(setup)
            IX = [r['I_X'] for r in rows]; IY = [r['I_Y'] for r in rows]
            sh = share_time(IY, IX, 400)
            d1, d90 = decline_times(IX, lv['I'], 400)
            computed[(lab, c.name)] = (sh, d1, d90)
            line.append(f"{sh} / {d1} / {d90 if d90 is not None else '–'}")
            for k, (v, e) in enumerate(zip((sh, d1, d90), PUBLISHED[lab][j])):
                ck.equal(f'Table 4 r={lab} CSCP_{c.name} column {k + 1}', v, e, None, 'Table 4')
        table.append(line)
    save_table('table4', ['r', 'CSCP_x1, mass action', 'CSCP_x2, n = 7', 'CSCP_x3, n = 5'], table,
               'Table 4. Replacement times in the finite-population variant: counted steps of '
               'the Y share from 1% to 95% / elapsed steps until I_X falls to 1% of its X-only '
               'stationary level in the model / elapsed steps from 90% to 1% of that level.')

    # remark on the scale of the approximation
    lv_unit = x_only_levels(CoupledSetup(UNIT, 2.0, cscps[0]))
    lines = []
    for lab, rf in R_VALUES[1:]:
        for c in cscps:
            rows = runs[(lab, c.name)]
            lv = x_only_levels(CoupledSetup(UNIT, 2.0, c))
            rel400 = rows[400]['I_X'] / lv['I']
            nonsus = rows[1100]['nonsusceptible']
            pNX = [r['pN_X'] for r in rows]
            d_prev = decline_times(pNX, pNX[400], 400)[0]
            d_model = decline_times(pNX, lv_unit['pN'], 400)[0]
            lines.append([lab, c.name, f'{100 * rel400:.1f}%', f'{100 * nonsus:.1f}%', d_prev, d_model])
            if lab == '1e-3':
                ck.within(f'r=1e-3 CSCP_{c.name}: I_X at step 400 relative to X-only level (%)',
                          round(100 * rel400), 91, 93, 'Remark (scale of the approximation)')
                ck.within(f'r=1e-3 CSCP_{c.name}: non-susceptible fraction at step 1100 (%)',
                          round(100 * nonsus, 1), 5.0, 5.4, 'Remark (scale of the approximation)')
            if lab == '1/(100n)':
                ck.equal(f'100 clusters per unit individual, CSCP_{c.name}: non-susceptible (%)',
                         100 * nonsus, {'x1': 31, 'x2': 7, 'x3': 10}[c.name], 0,
                         'Remark (scale of the approximation)')
            ck.equal(f'r={lab} CSCP_{c.name}: unit exposures of X fall to 1% of their previous level',
                     d_prev, 82, None, 'Remark (scale of the approximation)')
    save_table('table4_remark', ['r', 'CSCP', 'I_X(400) / X-only level', 'non-susceptible fraction of the seeded population at step 1100',
                                 'unit: X to 1% of its level at step 400 (steps)',
                                 'unit: X to 1% of the model fixed point (steps)'], lines,
               'Numbers in the remark on the scale of the approximation (Theorem 5).')
    src = 'Remark (scale of the approximation)'
    # the variant is conservative for the Y-share time and the time to 1% (computed values)
    for c in cscps:
        model = computed[('0 (model)', c.name)]
        for lab, _ in R_VALUES[1:]:
            v = computed[(lab, c.name)]
            ck.true(f'r={lab} CSCP_{c.name}: variant not slower than the model (share, X to 1%)',
                    all(v[k] <= model[k] for k in (0, 1)), src)
        # r = 2e-5: the times differ from those of the model by at most one step
        v = computed[('2e-5', c.name)]
        ck.true(f'r=2e-5 CSCP_{c.name}: times differ from the model by at most one step',
                all(abs(a - b) <= 1 for a, b in zip(v, model) if a is not None and b is not None), src)
    # infected arrivals (a_V) change the times by at most two steps
    worst = 0
    arr_rows = []
    for lab, rf in R_VALUES[1:]:
        for c in cscps:
            setup = CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100,
                                 r=rf(c.n), infected_arrivals=False)
            rows = run(setup)
            lv = x_only_levels(setup)
            IX = [r['I_X'] for r in rows]; IY = [r['I_Y'] for r in rows]
            d1, d90 = decline_times(IX, lv['I'], 400)
            v0 = (share_time(IY, IX, 400), d1, d90)
            v = computed[(lab, c.name)]
            diff = max(abs(a - b) for a, b in zip(v, v0) if a is not None and b is not None)
            worst = max(worst, diff)
            arr_rows.append([lab, c.name, ' / '.join(str(x) if x is not None else '–' for x in v),
                             ' / '.join(str(x) if x is not None else '–' for x in v0), diff])
    ck.within('infected arrivals: largest change of the Table 4 times (steps)', worst, 0, 2, src)
    save_table('table4_infected_arrivals', ['r', 'CSCP', 'with infected arrivals (Table 4)',
                                            'without infected arrivals (a_V = 0)', 'largest difference'],
               arr_rows, 'Effect of infected arrivals on the Table 4 times (remark on the scale of '
                         'the approximation).')
    return ck.report()


if __name__ == '__main__':
    main()
