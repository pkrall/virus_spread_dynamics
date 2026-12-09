"""Table 3, Figs. 4 and 5: the transmission unit of scenario 1 coupled (alpha = 0.1) to
the three seeded populations CSCP_x1 (mass action), CSCP_x2 (n = 7) and CSCP_x3 (n = 5),
all with expected total cascade size 10.

* Fig. 4 and columns 2-5 of Table 3: X seeded into a naive unit at step 0, empty CSCPs,
  Y (tau_Y = 2 tau_X) seeded at step 400.
* Fig. 5 and columns 6-8 of Table 3: X-only steady state (shift extension), Y seeded at
  step 50.
Also computes the numbers in the numerical observation after Table 3 and in the remarks
after Lemma A.3.1."""
from common import Checker, save_table, save_series, plt, savefig, fmt
from trtu_model.trtu import SCENARIOS, A_I, local_extrema
from trtu_model.cscp import example_cscps, CSCP
from trtu_model.coupled import CoupledSetup, run, x_only_levels, share_time, decline_times

UNIT = SCENARIOS[1]
PUB_SINGLE = {'TRTU': (0.0071, 0.0127, 0.0058, 0.0076), 'x1': (0.0249, 0.0276, 0.0231, 0.0252),
              'x2': (0.0249, 0.0349, 0.0223, 0.0257), 'x3': (0.0249, 0.0331, 0.0227, 0.0256)}
PUB_REPL = {'TRTU': (0.0163, 60, 82, 43), 'x1': (0.0566, 151, 299, 239),
            'x2': (0.0566, 102, 185, 128), 'x3': (0.0566, 111, 209, 152)}


def extrema(x):
    tmax = max(range(len(x)), key=lambda t: x[t])
    mx, mn = local_extrema(x)
    tmin = min((t for t in mn if t > tmax), key=lambda t: x[t])
    tmax2 = max((t for t in mx if t > tmin), key=lambda t: x[t])
    return x[tmax], x[tmin], x[tmax2]


def main():
    ck = Checker('table3_figs4_5')
    cscps = example_cscps()
    naive, stat = {}, {}
    for c in cscps:
        naive[c.name] = run(CoupledSetup(UNIT, 2.0, c, start='naive', seed_X=0, seed_Y=400, T=1100))
        stat[c.name] = run(CoupledSetup(UNIT, 2.0, c, start='stationary', seed_Y=50, T=1200))
    lv = x_only_levels(CoupledSetup(UNIT, 2.0, cscps[0]))

    table = []
    # TRTU row
    tr_n = naive['x1']
    xN = [r['pN_X'] for r in tr_n[:400]]
    sN = extrema(xN)
    tr = stat['x1']
    X = [r['pN_X'] for r in tr]; Y = [r['pN_Y'] for r in tr]
    d = decline_times(X, lv['pN'], 50)
    vals_t = (lv['pN'],) + sN
    repl_t = (Y[-1], share_time(Y, X, 50), d[0], d[1])
    table.append(['TRTU'] + [fmt(v) for v in vals_t] + [fmt(repl_t[0]), repl_t[1], f'{d[0]} ({d[1]})'])
    for lab, v, e in zip(('p_N*', 'max', 'min_l', 'max2'), vals_t, PUB_SINGLE['TRTU']):
        ck.equal(f'Table 3 TRTU {lab}', v, e, 4, 'Table 3')
    for lab, v, e in zip(('p_N,Y*', 'Y share', 'X to 1%', '90%->1%'), repl_t, PUB_REPL['TRTU']):
        ck.equal(f'Table 3 TRTU {lab}', v, e, 4 if isinstance(e, float) else None, 'Table 3')

    for c in cscps:
        lvc = x_only_levels(CoupledSetup(UNIT, 2.0, c))
        IXn = [r['I_X'] for r in naive[c.name][:400]]
        s = extrema(IXn)
        rows = stat[c.name]
        IX = [r['I_X'] for r in rows]; IY = [r['I_Y'] for r in rows]
        d = decline_times(IX, lvc['I'], 50)
        vals = (lvc['I'],) + s
        repl = (IY[-1], share_time(IY, IX, 50), d[0], d[1])
        table.append([f'CSCP_{c.name}'] + [fmt(v) for v in vals] + [fmt(repl[0]), repl[1], f'{d[0]} ({d[1]})'])
        for lab, v, e in zip(('I*', 'I max', 'I min_l', 'I max2'), vals, PUB_SINGLE[c.name]):
            ck.equal(f'Table 3 CSCP_{c.name} {lab}', v, e, 4, 'Table 3')
        for lab, v, e in zip(('I_Y*', 'Y share', 'X to 1%', '90%->1%'), repl, PUB_REPL[c.name]):
            ck.equal(f'Table 3 CSCP_{c.name} {lab}', v, e, 4 if isinstance(e, float) else None, 'Table 3')
        tot = [a + b for a, b in zip(IX, IY)]
        ck.true(f'CSCP_{c.name}: total never below its pre-introduction level',
                min(tot) >= tot[0] * (1 - 1e-12), 'Numerical observation; Fig. 5')
        ck.equal(f'CSCP_{c.name}: total ends at x pre-introduction', tot[-1] / tot[0], 2.27, 2,
                 'Numerical observation (strain replacement)')
        ck.equal(f'CSCP_{c.name}: Y-share time in turnover times 1/m',
                 repl[1] * UNIT.m, {'x1': 3.8, 'x2': 2.6, 'x3': 2.8}[c.name], 1,
                 'Numerical observation (strain replacement)')
        save_series(f'fig4_{c.name}', {'step': list(range(len(naive[c.name]))),
                                       'p_N_X_unit': [r['pN_X'] for r in naive[c.name]],
                                       'p_N_Y_unit': [r['pN_Y'] for r in naive[c.name]],
                                       'I_X': [r['I_X'] for r in naive[c.name]],
                                       'I_Y': [r['I_Y'] for r in naive[c.name]]})
        save_series(f'fig5_{c.name}', {'step': list(range(len(rows))), 'I_X': IX, 'I_Y': IY,
                                       'total': tot})
    save_table('table3', ['System', 'p_N* / I*', 'max', 'min_l', 'max2', 'p_N,Y* / I_Y*',
                          'Y share 1%->95% (counted steps)', 'X to 1% (90%->1%) (elapsed steps)'],
               table, 'Table 3. Fluctuations and strain replacement in the transmission unit '
                      '(scenario 1) and in the three CSCPs.')

    # ---- remarks after Lemma A.3.1 ----------------------------------------------------
    AI = A_I(UNIT.m, UNIT.DE, UNIT.DI)
    s = 0.1 * AI
    G = 10.0
    ck.equal('A_I of scenario 1', AI, 3.48, 2, 'Remark after Lemma A.3.1')
    ck.equal('s = (alpha/N_U) A_I', s, 0.35, 2, 'Remark after Lemma A.3.1')
    ck.equal('share generated within CSCP (%)', 100 * s * (G - 1) / (1 + s * G), 70, 0, 'Remark after Lemma A.3.1')
    ck.equal('share occurring in CSCP (%)', 100 * s * G / (1 + s * G), 78, 0, 'Remark after Lemma A.3.1')
    ck.equal('s = 1: share generated within CSCP (%)', 100 * (G - 1) / (1 + G), 82, 0, 'Remark after Lemma A.3.1')
    ck.equal('s = 1: share occurring in CSCP (%)', 100 * G / (1 + G), 91, 0, 'Remark after Lemma A.3.1')
    lines = []
    for c in cscps:
        rows = stat[c.name]
        IX = [r['I_X'] for r in rows]
        w = decline_times(IX, x_only_levels(CoupledSetup(UNIT, 2.0, c))['I'], 50)[0]
        rng = range(51, 50 + w + 1)
        clusters = sum(rows[t]['new_clusters_X'] + rows[t]['new_clusters_Y'] for t in rng)
        I = sum(rows[t]['I_X'] + rows[t]['I_Y'] for t in rng)
        k = sum(rows[t]['kappa_X'] + rows[t]['kappa_Y'] for t in rng)
        pn = sum(rows[t]['pN_X'] + rows[t]['pN_Y'] for t in rng)
        gen = (I - k) / (I + pn)
        lines.append([c.name, w, f'{clusters:.2f}', f'{100 * gen:.1f}%', f'{I:.1f}'])
        ck.within(f'CSCP_{c.name}: share generated within the CSCP over the window', 100 * gen, 67, 68.5,
                  'Remark (finite populations) after Lemma A.3.1 (67% to 68%)')
        if c.name == 'x1':
            ck.equal('mass action: CSCP exposures over the window', I, 15, 0, 'Remark (finite populations) after Lemma A.3.1')
        else:
            ck.equal(f'CSCP_{c.name}: clusters newly seeded during replacement', clusters,
                     {'x2': 2.4, 'x3': 3.5}[c.name], 1, 'Remark (finite populations) after Lemma A.3.1')
    for c in cscps[1:]:
        rows = naive[c.name]
        lvc = x_only_levels(CoupledSetup(UNIT, 2.0, c))
        IX = [r['I_X'] for r in rows]
        ck.within(f'CSCP_{c.name}: I_X(400) within 1% of stationary level', IX[400] / lvc['I'],
                  0.99, 1.01, 'Remark (finite populations) after Lemma A.3.1')
        w = decline_times(IX, lvc['I'], 400)[0]
        ck.equal(f'CSCP_{c.name}: finite start, X to 1%', w, {'x2': 185, 'x3': 209}[c.name], None,
                 'Remark (finite populations) after Lemma A.3.1')
        c400 = sum(r['new_clusters_X'] + r['new_clusters_Y'] for r in rows[:401])
        cw = sum(r['new_clusters_X'] + r['new_clusters_Y'] for r in rows[:400 + w + 1])
        Iw = sum(r['I_X'] + r['I_Y'] for r in rows[:400 + w + 1])
        ck.equal(f'CSCP_{c.name}: clusters seeded through step 400', c400,
                 {'x2': 2.05, 'x3': 2.68}[c.name], 2, 'Remark (finite populations) after Lemma A.3.1')
        ck.equal(f'CSCP_{c.name}: clusters over steps 0-{400 + w}', cw,
                 {'x2': 4.4, 'x3': 6.2}[c.name], 1, 'Remark (finite populations) after Lemma A.3.1')
        ck.equal(f'CSCP_{c.name}: CSCP exposures over steps 0-{400 + w}', Iw,
                 {'x2': 17, 'x3': 18}[c.name], 0, 'Remark (finite populations) after Lemma A.3.1')
        lines.append([c.name + ' (finite start)', f'0-{400 + w}', f'{cw:.2f} ({c400:.2f} through step 400)', '', f'{Iw:.1f}'])
    save_table('lemma_a31_counts', ['CSCP', 'window (steps)', 'clusters seeded per individual in units',
                                    'exposures generated within CSCP', 'CSCP exposures per individual in units'],
               lines, 'Counts in the remarks after Lemma A.3.1 (alpha/N_U = 0.1).')

    # ---- figures ----------------------------------------------------------------------
    p = plt()
    colors = {'x1': 'tab:blue', 'x2': 'tab:orange', 'x3': 'tab:green'}
    fig, ax = p.subplots(figsize=(7.2, 3.0))
    tN = range(801)
    ax.plot(tN, [r['pN_X'] + r['pN_Y'] for r in naive['x1'][:801]], color='k', lw=1,
            label='transmission unit, new exposures')
    for c in cscps:
        ax.plot(tN, [r['I_X'] + r['I_Y'] for r in naive[c.name][:801]], color=colors[c.name], lw=1,
                label=f'CSCP$_{{{c.name}}}$, exposure intensity')
    ax.axvline(400, color='0.7', lw=0.8, ls=':')
    ax.set_xlabel('step'); ax.legend(frameon=False, fontsize=7)
    savefig(fig, 'fig4')
    fig, ax = p.subplots(figsize=(7.2, 3.0))
    for c in cscps:
        rows = stat[c.name][:451]
        t = range(len(rows))
        ax.plot(t, [r['I_X'] + r['I_Y'] for r in rows], color=colors[c.name], lw=1, label=f'CSCP$_{{{c.name}}}$')
        ax.plot(t, [r['I_Y'] for r in rows], color=colors[c.name], lw=1, ls='--')
        ax.plot(t, [r['I_X'] for r in rows], color=colors[c.name], lw=1, ls=':')
    ax.set_xlabel('step (Y seeded into the unit at step 50)'); ax.set_ylabel('exposure intensity')
    ax.legend(frameon=False, fontsize=7)
    savefig(fig, 'fig5')
    return ck.report()


if __name__ == '__main__':
    main()
