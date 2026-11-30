"""Table 2 and Fig. 2: transient in single transmission units after seeding (Lemma A.1.3).

Each scenario starts from a naive unit seeded with 0.01 m at step 0.  Table 2 reports the
fixed point p_N*, the maximum in the transient, the lowest local minimum after it and the
highest local maximum after that minimum.  The extrema are certified with interval
arithmetic in certificates.py."""
from common import Checker, save_table, save_series, plt, savefig, fmt
from trtu_model.trtu import SCENARIOS, run_single, fixed_point, local_extrema

T = 2000
PUBLISHED = {  # Table 2: p_N*, max, min_l, max2
    1: (0.0071, 0.0127, 0.0058, 0.0076), 2: (0.0248, 0.0786, 0.0155, 0.0290),
    3: (0.0266, 0.0932, 0.0164, 0.0312), 4: (0.0311, 0.1473, 0.0216, 0.0347),
    5: (0.0183, 0.1288, 0.0112, 0.0212)}


def table2_extrema(x):
    tmax = max(range(len(x)), key=lambda t: x[t])
    mx, mn = local_extrema(x)
    tmin = min((t for t in mn if t > tmax), key=lambda t: x[t])
    tmax2 = max((t for t in mx if t > tmin), key=lambda t: x[t])
    return tmax, tmin, tmax2


def main():
    ck = Checker('table2_fig2')
    rows, series = [], {}
    for k, p in SCENARIOS.items():
        traj = run_single(p, T)
        x = [r['pN_X'] for r in traj]
        series[k] = traj
        _, pN = fixed_point(p.tau, p.K, p.m, p.DE, p.DI)
        t1, t2, t3 = table2_extrema(x)
        rows.append([f'{k}: tau={p.tau}, K={p.K}, D_E={p.DE}, D_I={p.DI}, m={p.m}',
                     fmt(pN), fmt(x[t1]), t1, fmt(x[t2]), t2, fmt(x[t3]), t3])
        for lab, v, e in zip(('p_N*', 'max', 'min_l', 'max2'), (pN, x[t1], x[t2], x[t3]),
                             PUBLISHED[k]):
            ck.equal(f'Table 2 scenario {k} {lab}', v, e, 4, 'Table 2')
        if k == 1:
            ck.equal('Fig. 2 caption: scenario 1 later minimum step', t2, 190, None, 'Fig. 2')
            ck.equal('Fig. 2 caption: scenario 1 later maximum step', t3, 271, None, 'Fig. 2')
        if k == 3:  # Appendix B.1.3: extremum steps of scenario 3
            ck.equal('B.1.3 scenario 3 maximum step', t1, 32, None, 'Appendix B.1.3')
            ck.equal('B.1.3 scenario 3 minimum step', t2, 53, None, 'Appendix B.1.3')
            ck.equal('B.1.3 scenario 3 second maximum step', t3, 79, None, 'Appendix B.1.3')
        save_series(f'fig2_scenario{k}', {
            't': [r['t'] for r in traj], 'p_S': [r['pS'] for r in traj],
            'p_E': [r['pE_X'] for r in traj], 'p_I': [r['pI_X'] for r in traj],
            'p_R': [r['pR'] for r in traj], 'p_N': x})
    save_table('table2', ['Scenario', 'p_N*', 'p_N max', 'step', 'p_N min_l', 'step',
                          'p_N max2', 'step'], rows,
               'Table 2. Exposures in single transmission units after seeding at step 0.')

    p = plt()
    fig, ax = p.subplots(1, 2, figsize=(7.2, 2.8))
    for k, traj in series.items():
        ax[0].plot(range(151), [r['pN_X'] for r in traj[:151]], lw=1, label=f'scenario {k}')
    ax[0].set_xlabel('step'); ax[0].set_ylabel('new exposures $p_N$'); ax[0].legend(frameon=False)
    ax[0].set_title('(a)', loc='left')
    traj = series[3][:151]
    for key, lab in (('pS', '$p_S$'), ('pE_X', '$p_E$'), ('pI_X', '$p_I$'), ('pR', '$p_R$')):
        ax[1].plot(range(151), [r[key] for r in traj], lw=1, label=lab)
    ax[1].plot(range(151), [10 * r['pN_X'] for r in traj], lw=1, ls='--', label='$10\\,p_N$')
    ax[1].set_xlabel('step'); ax[1].set_ylabel('fraction of the unit'); ax[1].legend(frameon=False)
    ax[1].set_title('(b) scenario 3', loc='left')
    savefig(fig, 'fig2')
    return ck.report()


if __name__ == '__main__':
    main()
