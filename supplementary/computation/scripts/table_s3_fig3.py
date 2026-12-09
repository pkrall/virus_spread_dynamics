"""Online Resource 1, Table S3 and Fig. 3: strain replacement in single transmission units.

X starts at its X-only endemic fixed point; Y with tau_Y = 1.5 tau_X or 2 tau_X is seeded
with 0.01 m at step 0.  Also computes the numbers in the remark on the rate of elimination
(after Lemma A.1.4) and in the remark on replacement in the strong sense (after
Corollary A.4.1)."""
from common import Checker, save_table, save_series, plt, savefig, fmt
from trtu_model.trtu import SCENARIOS, run_replacement, fixed_point, A_I
from trtu_model.coupled import share_time, first_step

T = 3000
PUBLISHED = {  # p_N,X*, then for ratio 1.5 and 2.0: p_N,Y*, 1->95%, down 1%, max, min
    1: (0.0071, (0.0132, 105, 137, 0.0183, 0.0117), (0.0163, 60, 82, 0.0320, 0.0119)),
    2: (0.0248, (0.0284, 103, 144, 0.0293, 0.0284), (0.0302, 61, 85, 0.0345, 0.0298)),
    3: (0.0266, (0.0296, 102, 144, 0.0303, 0.0296), (0.0311, 61, 85, 0.0345, 0.0310)),
    4: (0.0311, (0.0326, 103, 146, 0.0328, 0.0326), (0.0333, 62, 85, 0.0347, 0.0333)),
    5: (0.0183, (0.0189, 130, 190, 0.0191, 0.0189), (0.0192, 76, 111, 0.0202, 0.0192)),
}


def replacement_measures(p, ratio, T=T):
    rows = run_replacement(p, ratio, T, seed_step=0)
    _, pNX = fixed_point(p.tau, p.K, p.m, p.DE, p.DI)
    _, pNY = fixed_point(ratio * p.tau, p.K, p.m, p.DE, p.DI)
    X = [r['pN_X'] for r in rows]
    Y = [r['pN_Y'] for r in rows]
    tot = [a + b for a, b in zip(X, Y)]
    share = share_time(Y, X, 0)
    down = first_step(X, lambda v: v <= 0.01 * pNX, 0)
    tm = max(range(1, len(tot)), key=lambda t: tot[t])
    tmin = min(range(tm, len(tot)), key=lambda t: tot[t])
    return dict(rows=rows, pNX=pNX, pNY=pNY, share=share, down=down, max=tot[tm],
                min=tot[tmin], tot=tot, X=X, Y=Y,
                lowest_rel=min(tot[1:]) / pNX - 1, highest_rel=max(tot[1:]) / pNX - 1,
                end_rel=tot[-1] / pNX)


def main():
    ck = Checker('table_s3_fig3')
    table, res = [], {}
    for k, p in SCENARIOS.items():
        line = [k, None]
        for i, ratio in enumerate((1.5, 2.0)):
            r = replacement_measures(p, ratio)
            res[(k, ratio)] = r
            line[1] = fmt(r['pNX'])
            line += [fmt(r['pNY']), r['share'], r['down'], fmt(r['max']), fmt(r['min'])]
            pub = PUBLISHED[k][1 + i]
            src = 'Online Resource 1, Table S3'
            ck.equal(f'S3 scen {k} ratio {ratio} p_N,X*', r['pNX'], PUBLISHED[k][0], 4, src)
            for lab, v, e in zip(('p_N,Y*', '1->95%', 'down 1%', 'max', 'min'),
                                 (r['pNY'], r['share'], r['down'], r['max'], r['min']), pub):
                ck.equal(f'S3 scen {k} ratio {ratio} {lab}', v, e,
                         4 if isinstance(e, float) else None, src)
            save_series(f'fig3_scenario{k}_ratio{ratio}', {
                'step': list(range(len(r['X']))), 'p_N_X': r['X'], 'p_N_Y': r['Y'],
                'total': r['tot']})
        table.append(line)
    save_table('table_s3', ['S', 'p_N,X*', '1.5: p_N,Y*', '1.5: 1->95%', '1.5: down 1%',
                            '1.5: max', '1.5: min', '2.0: p_N,Y*', '2.0: 1->95%',
                            '2.0: down 1%', '2.0: max', '2.0: min'], table,
               'Table S3. Strain replacement in single transmission units.')

    # remark after Corollary A.4.1 (replacement in the strong sense)
    lowest = min(r['lowest_rel'] for r in res.values())
    worst = min(res, key=lambda k: res[k]['lowest_rel'])
    ck.equal('Totals never fall more than 0.19% below p_N,X*', round(-100 * lowest, 2), 0.19, 2,
             'Remark after Corollary A.4.1; Table S3 notes')
    ck.equal('Largest dip in scenario 4', worst[0], 4, None, 'Table S3 notes')
    ends = [r['end_rel'] for r in res.values()]
    ck.equal('Totals end at least at 1.04 x p_N,X*', min(ends), 1.04, 2, 'Remark after Corollary A.4.1')
    ck.equal('Totals end at most at 2.27 x p_N,X*', max(ends), 2.27, 2, 'Remark after Corollary A.4.1')
    lo45 = min(res[(k, 1.5)]['lowest_rel'] for k in (4, 5))
    hi45 = max(res[(k, 1.5)]['highest_rel'] for k in (4, 5))
    ck.equal('Scenarios 4, 5, ratio 1.5: lowest total (% below)', -100 * lo45, 0.2, 1,
             'Remark after Corollary A.4.1')
    ck.equal('Scenarios 4, 5, ratio 1.5: highest total (% above)', 100 * hi45, 5.6, 1,
             'Remark after Corollary A.4.1')
    downs = [r['down'] for r in res.values()]
    ck.equal('X falls to 1% within at least 82 steps', min(downs), 82, None, 'Fig. 3 caption')
    ck.equal('X falls to 1% within at most 190 steps', max(downs), 190, None, 'Fig. 3 caption')

    # remark on the rate of elimination (after Lemma A.1.4): scenario 1, tau_Y = 2 tau_X
    r = res[(1, 2.0)]
    L = SCENARIOS[1].DE + SCENARIOS[1].DI
    ck.equal('Rate bound (tau_X/tau_Y)^(1/L)', 0.5 ** (1 / L), 0.906, 3, 'Remark (rate of elimination)')
    X = r['X']
    gf = X[2000] / X[1999]
    ck.equal('Growth factor of p_N,X converges to', gf, 0.883, 3, 'Remark (rate of elimination)')

    # numerical observation (strain replacement), Section 3.3: seeding of the coupled
    # systems of Table 3 (scenario 1, tau_Y = 2 tau_X)
    u = SCENARIOS[1]
    rows = run_replacement(u, 2.0, 2000, seed_step=0)
    pIY = [x['pI_Y'] for x in rows]; pIX = [x['pI_X'] for x in rows]
    src = 'Numerical observation (strain replacement)'
    q, d, sig = 1 - u.m, u.DE + 1, 0.01 * u.m
    ck.true('infectious mass of Y falls from q^d sigma_Y to q^(d+1) sigma_Y between steps d and d+1',
            abs(pIY[d] - q ** d * sig) < 1e-15 and abs(pIY[d + 1] - q ** (d + 1) * sig) < 1e-15, src)
    tmax = max(range(len(pIY)), key=lambda t: pIY[t])
    ck.equal('infectious mass of Y: maximum', pIY[tmax], 0.10413, 5, src)
    ck.equal('infectious mass of Y: step of the maximum after the introduction', tmax, 67, None, src)
    ck.equal('infectious mass of Y: eventual level', pIY[-1], 0.05658, 5, src)
    ck.true('seeding of X (infectious mass of X) is nonincreasing',
            all(pIX[t + 1] <= pIX[t] for t in range(len(pIX) - 1)), src)
    # remark after Lemma A.5.1: early crossing before t_ref
    src = 'Lemma A.5.1, remark on t_ref'
    _, pNX1 = fixed_point(u.tau, u.K, u.m, u.DE, u.DI)
    rel = [v / (pNX1 * A_I(u.m, u.DE, u.DI)) for v in pIX]
    ck.equal('p_I,X / p_I,X* at D_E + 1 = 4 steps after the introduction', rel[d], 0.99991, 5, src)
    ck.equal('f = 0.99995: first crossing (steps after the introduction)',
             next(t for t, v in enumerate(rel) if v <= 0.99995), 4, None, src)
    ck.equal('t_ref (steps after the introduction)', d + u.DE, 7, None, src)

    p = plt()
    fig, ax = p.subplots(1, 2, figsize=(7.2, 2.8), sharey=True)
    for j, ratio in enumerate((1.5, 2.0)):
        for k in SCENARIOS:
            r = res[(k, ratio)]
            l, = ax[j].plot(range(301), r['Y'][:301], lw=1, label=f'scenario {k}')
            ax[j].plot(range(301), r['X'][:301], lw=1, ls=':', color=l.get_color())
            ax[j].plot(range(301), r['tot'][:301], lw=0.8, ls='--', color=l.get_color())
        ax[j].set_title(f"({'ab'[j]}) $\\tau_Y = {ratio}\\,\\tau_X$", loc='left')
        ax[j].set_xlabel('steps after the seeding of Y')
    ax[0].set_ylabel('new exposures'); ax[1].legend(frameon=False, fontsize=7)
    savefig(fig, 'fig3')
    return ck.report()


if __name__ == '__main__':
    main()
