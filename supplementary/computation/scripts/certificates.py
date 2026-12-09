"""Interval-arithmetic certificates of Appendices B.1.3 and B.4.2 (Lemma A.1.3, Theorem 2(a)) for the
five scenarios of Table 2 and for the K ramps of Online Resource 1, Tables S1 and S2.

Each certificate encloses the endemic fixed point, proves that the P-step map is a
contraction on a box around it, encloses the seeded trajectory up to its entry into the
box, and certifies the tabulated extrema by strict separation.  Output: one text file per
certificate in outputs/certificates, with all enclosures and tube boxes."""
import os
import time
from decimal import Decimal
from common import Checker, CERTS, save_table
from trtu_model.certify import Model, certify, write_certificate, up12

SCENARIOS = {  # tau, K, m, D_E, D_I, box radius r, power P, extremum steps (Table 2)
    1: ('0.05', 8, '0.025', 3, 4, '1e-5', 78, (117, 190, 271)),
    2: ('0.05', 20, '0.035', 3, 4, '5e-5', 27, (37, 61, 90)),
    3: ('0.12', 10, '0.035', 3, 4, '5e-5', 24, (32, 53, 79)),
    4: ('0.12', 20, '0.035', 3, 4, '5e-5', 15, (22, 34, 54)),
    5: ('0.12', 20, '0.020', 4, 5, '5e-5', 21, (26, 41, 66)),
}
PUB = {  # Appendix B.4.2: derivative bound (as printed), entry step
    1: ('0.9072', 588), 2: ('0.8869', 229), 3: ('0.846151839477', 203), 4: ('0.8956', 123),
    5: ('0.8917', 154)}
RAMPS = {  # table: (K0, K1, box of scenario, extremum steps per ramp length, entry steps)
    'S1': (10, 20, 4, {5: (8, 23, 40), 10: (10, 25, 43), 20: (14, 32, 48)}, {5: 92, 10: 95, 20: 99}),
    'S2': (20, 10, 3, {5: (11, 37, 61), 10: (15, 40, 64), 20: (20, 48, 72)}, {5: 161, 10: 163, 20: 148}),
}


def main():
    ck = Checker('certificates')
    src = 'Appendix B.4.2'
    src_ext = 'Appendix B.1.3'
    summary = []
    for k, (tau, K, m, DE, DI, r, P, (a, b, c)) in SCENARIOS.items():
        t0 = time.time()
        mdl = Model(tau, m, DE, DI)
        bracket = ('0.02664168989885590', '0.02664168989885591') if k == 3 else None
        res = certify(mdl, K, r, P, 'naive', check_bracket=bracket,
                      extrema=[('p_N max', 'max', a, None), ('p_N min_l', 'min', b, a),
                               ('p_N max2', 'max', c, b)])
        write_certificate(os.path.join(CERTS, f'table2_scenario{k}.txt'),
                          f'Certificate for scenario {k} of Table 2', mdl, K, r, P, res)
        bound, entry = PUB[k]
        ck.true(f'Scenario {k}: ||DF^{P}|| bound {up12(res["norm_bound"])} <= {bound} < 1',
                res['norm_bound'] <= Decimal(bound) < 1, src)
        ck.equal(f'Scenario {k}: entry step', res['entry_step'], entry, None, src)
        for lab, kind, step, e, ok in res['extrema']:
            ck.true(f'Scenario {k}: {lab} at step {step} certified', ok, src_ext if k == 3 else src)
        if k == 3:
            hl, hh = res['H_at_published_bracket']
            ck.true('Scenario 3: H(0.02664168989885590) > 3.5299e-18', hl.lo > Decimal('3.5299e-18'), src)
            ck.true('Scenario 3: H(0.02664168989885591) < -2.4611e-17', hh.hi < Decimal('-2.4611e-17'), src)
            ck.true('Scenario 3: ||X_203 - X*|| <= 3.0640403924e-5',
                    res['entry_distance'] <= Decimal('3.0640403924e-5'), src)
            for t, lo, hi in ((32, '0.09321115', '0.09321118'), (53, '0.01642654', '0.01642660'),
                              (79, '0.03122697', '0.03122701'), (103, '0.02516950', '0.02516951')):
                e = res['pN'][t]
                ck.true(f'Scenario 3: enclosure of p_N({t}) inside the published [{lo}, {hi}]',
                        Decimal(lo) <= e.lo and e.hi <= Decimal(hi), src_ext)
            pN = res['pN']
            ck.true('Scenario 3: enclosures at steps 102 and 104 show that step 103 is a local minimum',
                    pN[103].hi < pN[102].lo and pN[103].hi < pN[104].lo, src_ext)
            S = res['X_star'][0]
            ck.true('Scenario 3: p_S* inside the published [0.2654505499315444, 0.2654505499315445]',
                    Decimal('0.2654505499315444') <= S.lo and S.hi <= Decimal('0.2654505499315445'), src)
        summary.append([f'Table 2, scenario {k}', K, r, P, str(up12(res['norm_bound'])),
                        res['entry_step'], 'yes' if all(e[4] for e in res['extrema']) else 'NO',
                        f'{time.time() - t0:.1f}'])

    for tab, (K0, K1, box, ext, entries) in RAMPS.items():
        tau, _, m, DE, DI, r, P, _ = SCENARIOS[box]
        mdl = Model(tau, m, DE, DI)
        lo, hi = mdl.fixed_point(Decimal(K0))
        start = mdl.fixed_state(lo, hi)
        kinds = ('max', 'min', 'max') if K1 > K0 else ('min', 'max', 'min')
        for n in (5, 10, 20):
            t0 = time.time()
            Kf = (lambda s, n=n: Decimal(K0) if s == 0 else
                  Decimal(K0) + Decimal(K1 - K0) * Decimal(min(s, n)) / Decimal(n))
            a, b, c = ext[n]
            res = certify(mdl, K1, r, P, start, K_of_step=Kf,
                          extrema=[('first extremum', kinds[0], a, None), ('second extremum', kinds[1], b, a),
                                   ('third extremum', kinds[2], c, b)])
            write_certificate(os.path.join(CERTS, f'table_{tab.lower()}_ramp{n}.txt'),
                              f'Certificate for Table {tab}, ramp of {n} steps (K {K0} -> {K1})',
                              mdl, K1, r, P, res,
                              published=f'trajectory starts at the delayed fixed-point state for K = {K0} (enclosure)')
            ck.equal(f'Table {tab} ramp {n}: entry step', res['entry_step'], entries[n], None, src)
            for lab, kind, step, e, ok in res['extrema']:
                ck.true(f'Table {tab} ramp {n}: {lab} ({kind}) at step {step} certified', ok, src)
            summary.append([f'Table {tab}, ramp {n}', f'{K0}->{K1}', r, P, str(up12(res['norm_bound'])),
                            res['entry_step'], 'yes' if all(e[4] for e in res['extrema']) else 'NO',
                            f'{time.time() - t0:.1f}'])
    save_table('certificates_summary', ['Example', 'K', 'box radius r', 'P', '||DF^P|| on B <=',
                                        'entry step', 'extrema certified', 'seconds'], summary,
               'Interval certificates of Appendices B.1.3 and B.4.2 (80-digit outward rounding).')
    return ck.report()


if __name__ == '__main__':
    main()
