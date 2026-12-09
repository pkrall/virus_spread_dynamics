"""Table 4: replacement times in the finite-population variant of Section 3.2, the numbers
in the remark on the scale of the approximation after Theorem 5, and Online Resource 1,
Sections S1.4 (conserving account of departures) and S1.5 (admission of exposed and
infectious arrivals).

Finite start: X is seeded into a naive transmission unit at step 0 with no clusters
affected (C0 = D0 = 0), Y (tau_Y = 2 tau_X) is introduced at step 400, times are counted
from then, and the run ends at step 1,100.  r = N_U/N_C; r = 0 is the model.

    python table4_finite_population.py                  # rule of Section 3.2 (Table 4)
    python table4_finite_population.py --admit-infected # also write Table 4 under the
                                                        # alternative rule of Section S1.5
All three rules are always computed and checked; the option only adds the table
outputs/tables/table4_admit_infected.*."""
import sys
from common import Checker, save_table
from trtu_model.trtu import SCENARIOS
from trtu_model.cscp import example_cscps
from trtu_model.coupled import CoupledSetup, run, x_only_levels, share_time, decline_times

UNIT = SCENARIOS[1]
R_VALUES = [('0 (model)', lambda n: 0.0), ('2e-5', lambda n: 2e-5), ('2e-4', lambda n: 2e-4),
            ('1e-3', lambda n: 1e-3), ('1/(100n)', lambda n: 1.0 / (100 * n))]
PUBLISHED = {  # Table 4: (Y share 1%->95%, X to 1%, 90% -> 1%) for x1, x2, x3
    '0 (model)': ((151, 299, 239), (102, 185, 128), (111, 209, 151)),
    '2e-5': ((150, 298, 238), (102, 185, 128), (111, 208, 151)),
    '2e-4': ((149, 291, 233), (102, 184, 128), (111, 206, 150)),
    '1e-3': ((141, 266, 229), (100, 178, 131), (109, 198, 152)),
    '1/(100n)': ((109, 170, None), (100, 176, 142), (107, 189, None)),
}
# Online Resource 1, Section S1.5: entries of Table 4 that change under the alternative rule
PUBLISHED_S15 = {
    ('1e-3', 'x1'): (141, 267, 229), ('1e-3', 'x2'): (100, 179, 131),
    ('1/(100n)', 'x1'): (110, 171, None), ('1/(100n)', 'x2'): (100, 176, 140),
    ('1/(100n)', 'x3'): (106, 189, None),
}
S15_IX400 = {'x1': (91.46, 91.32), 'x2': (93.34, 93.19), 'x3': (92.85, 92.70)}  # S1.5 vs Sec. 3.2
# Online Resource 1, Section S1.4: non-susceptible fraction at step 1,100 (%), rule of
# Section 3.2 -> conserving account
S14 = {('1e-3', 'x1'): (5.02, 4.97), ('1e-3', 'x2'): (5.40, 5.34), ('1e-3', 'x3'): (5.30, 5.25),
       ('1/(100n)', 'x1'): (30.54, 27.32), ('1/(100n)', 'x2'): (7.43, 7.32),
       ('1/(100n)', 'x3'): (9.72, 9.51)}


def simulate(**kw):
    """Times, I_X(400) relative to the model's X-only level, non-susceptible fraction at
    step 1,100 and the time until the unit's exposures of X fall to 1% of their level at
    step 400, for every r and CSCP."""
    out = {}
    for lab, rf in R_VALUES:
        for c in example_cscps():
            setup = CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100,
                                 r=rf(c.n), **kw)
            rows = run(setup)
            lv = x_only_levels(setup)
            IX = [r['I_X'] for r in rows]; IY = [r['I_Y'] for r in rows]
            d1, d90 = decline_times(IX, lv['I'], 400)
            pNX = [r['pN_X'] for r in rows]
            out[(lab, c.name)] = dict(times=(share_time(IY, IX, 400), d1, d90),
                                      rel400=IX[400] / lv['I'],
                                      nonsus=rows[1100]['nonsusceptible'],
                                      unit_prev=decline_times(pNX, pNX[400], 400)[0])
    return out


def fmt_times(v):
    return ' / '.join(str(x) if x is not None else '–' for x in v)


def main(admit_table=False):
    ck = Checker('table4_finite_population')
    cscps = example_cscps()
    base = simulate()
    cons = simulate(account='conserving')
    admit = simulate(arrivals='admit_infected')

    # ---- Table 4 ------------------------------------------------------------------------
    table = []
    for lab, _ in R_VALUES:
        line = [lab]
        for j, c in enumerate(cscps):
            v = base[(lab, c.name)]['times']
            line.append(fmt_times(v))
            for k, (x, e) in enumerate(zip(v, PUBLISHED[lab][j])):
                ck.equal(f'Table 4 r={lab} CSCP_{c.name} column {k + 1}', x, e, None, 'Table 4')
        table.append(line)
    hdr = ['r', 'CSCP_x1, mass action', 'CSCP_x2, n = 7', 'CSCP_x3, n = 5']
    save_table('table4', hdr, table,
               'Table 4. Replacement times in the finite-population variant: counted steps of '
               'the Y share from 1% to 95% / elapsed steps until I_X falls to 1% of its X-only '
               'stationary level in the model / elapsed steps from 90% to 1% of that level.')

    # ---- remark on the scale of the approximation --------------------------------------
    src = 'Remark (scale of the approximation)'
    lines = []
    for lab, _ in R_VALUES[1:]:
        for c in cscps:
            b = base[(lab, c.name)]
            lines.append([lab, c.name, f"{100 * b['rel400']:.2f}%", f"{100 * b['nonsus']:.2f}%",
                          b['unit_prev']])
            if lab == '1e-3':
                ck.within(f'r=1e-3 CSCP_{c.name}: I_X at step 400 relative to X-only level (%)',
                          round(100 * b['rel400']), 91, 93, src)
                ck.within(f'r=1e-3 CSCP_{c.name}: non-susceptible fraction at step 1100 (%)',
                          round(100 * b['nonsus'], 1), 5.0, 5.4, src)
            if lab == '1/(100n)':
                ck.equal(f'100 clusters per unit individual, CSCP_{c.name}: non-susceptible (%)',
                         100 * b['nonsus'], {'x1': 31, 'x2': 7, 'x3': 10}[c.name], 0, src)
            e = 81 if (lab == '1/(100n)' and c.name == 'x1') else 82
            ck.equal(f'r={lab} CSCP_{c.name}: unit exposures of X fall to 1% of their previous level',
                     b['unit_prev'], e, None, src)
    save_table('table4_remark', ['r', 'CSCP', 'I_X(400) / X-only level in the model',
                                 'non-susceptible fraction of the seeded population at step 1100',
                                 'unit: X to 1% of its level at step 400 (steps)'], lines,
               'Numbers in the remark on the scale of the approximation (Theorem 5).')
    for c in cscps:
        model = base[('0 (model)', c.name)]['times']
        for lab, _ in R_VALUES[1:]:
            v = base[(lab, c.name)]['times']
            ck.true(f'r={lab} CSCP_{c.name}: share and X-to-1% times no longer than in the model',
                    all(v[k] <= model[k] for k in (0, 1)), src)
            if lab in ('1e-3', '1/(100n)'):
                ck.true(f'r={lab} CSCP_{c.name}: share or X-to-1% time shorter than in the model',
                        any(v[k] < model[k] for k in (0, 1)), src)
        v = base[('2e-5', c.name)]['times']
        ck.true(f'r=2e-5 CSCP_{c.name}: times differ from the model by at most one step',
                all(abs(a - b) <= 1 for a, b in zip(v, model) if a is not None and b is not None), src)

    # ---- Online Resource 1, Section S1.4 and Section 3.2(i) --------------------------
    s14, s32 = 'Online Resource 1, Section S1.4', 'Section 3.2(i)'
    ck.true('conserving account: all replacement times of Table 4 unchanged',
            all(cons[k]['times'] == base[k]['times'] for k in base), s14)
    for (lab, name), (e0, e1) in S14.items():
        ck.equal(f'r={lab} CSCP_{name}: non-susceptible at step 1100, Section 3.2 (%)',
                 100 * base[(lab, name)]['nonsus'], e0, 2, s14)
        ck.equal(f'r={lab} CSCP_{name}: non-susceptible at step 1100, conserving (%)',
                 100 * cons[(lab, name)]['nonsus'], e1, 2, s14)
    diffs = {k: 100 * (base[k]['nonsus'] - cons[k]['nonsus']) for k in base}
    ck.equal('conserving account: largest change apart from mass action, 100 clusters (pp)',
             max(v for k, v in diffs.items() if k != ('1/(100n)', 'x1')), 0.21, 2, s32)
    ck.equal('conserving account: mass action, 100 clusters, Section 3.2 (%)',
             100 * base[('1/(100n)', 'x1')]['nonsus'], 31, 0, s32)
    ck.equal('conserving account: mass action, 100 clusters, conserving (%)',
             100 * cons[('1/(100n)', 'x1')]['nonsus'], 27, 0, s32)

    # ---- Online Resource 1, Section S1.5 ------------------------------------------------
    s15 = 'Online Resource 1, Section S1.5'
    worst = 0
    for k in base:
        v, v0 = admit[k]['times'], base[k]['times']
        worst = max([worst] + [abs(a - b) for a, b in zip(v, v0) if a is not None and b is not None])
        e = PUBLISHED_S15.get(k)
        if e is not None:
            ck.true(f'admitting infected arrivals, r={k[0]} CSCP_{k[1]}: {fmt_times(e)}', v == e, s15)
        else:
            ck.true(f'admitting infected arrivals, r={k[0]} CSCP_{k[1]}: unchanged', v == v0, s15)
        ck.equal(f'admitting infected arrivals, r={k[0]} CSCP_{k[1]}: unit X to 1% of previous level',
                 admit[k]['unit_prev'], 82, None, s15)
    ck.within('admitting infected arrivals: largest change of the Table 4 entries (steps)', worst, 0, 2, s15)
    for name, (e1, e0) in S15_IX400.items():
        ck.equal(f'r=1e-3 CSCP_{name}: I_X(400) / X-only level, admitting infected arrivals (%)',
                 100 * admit[('1e-3', name)]['rel400'], e1, 2, s15)
        ck.equal(f'r=1e-3 CSCP_{name}: I_X(400) / X-only level, rule of Section 3.2 (%)',
                 100 * base[('1e-3', name)]['rel400'], e0, 2, s15)
    # published as 'at most 0.09 percentage points' (an upper bound; the largest difference is 0.081)
    ck.within('non-susceptible fractions: largest difference between the two rules (pp)',
              max(abs(100 * (admit[k]['nonsus'] - base[k]['nonsus'])) for k in base), 0, 0.09, s15)
    ck.equal('mass action, 100 clusters, admitting infected arrivals: non-susceptible (%)',
             100 * admit[('1/(100n)', 'x1')]['nonsus'], 30.62, 2, s15)

    if admit_table:
        rows = [[lab] + [fmt_times(admit[(lab, c.name)]['times']) for c in cscps] for lab, _ in R_VALUES]
        save_table('table4_admit_infected', hdr, rows,
                   'Table 4 under the alternative arrival rule of Online Resource 1, Section S1.5 '
                   '(exposed and infectious arrivals admitted).')
    return ck.report()


if __name__ == '__main__':
    main(admit_table='--admit-infected' in sys.argv[1:])
