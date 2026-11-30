"""Fig. 6 and Online Resource 1, Fig. S3: plateaus in aggregates of transmission units
(numerical illustrations after Lemma A.6.1).

Fig. 6: three units with the parameters of scenario 3, seeded at steps 0, 10 and 20 with
weights 0.4, 0.29 and 0.31; weighted infectious mass p_I of the aggregate.
Fig. S3: two units with the parameters of scenario 1, X at its endemic fixed point in
both, Y (tau_Y = 2 tau_X) introduced 18 steps apart (first into the unit with weight
0.6, then into the unit with weight 0.4)."""
from common import Checker, save_series, plt, savefig
from trtu_model.trtu import SCENARIOS, run_single, run_replacement, fixed_point, A_I, local_extrema

T = 3000


def band(x, level):
    """Maximal run of consecutive steps containing the maximum with x >= level * max;
    returns (first, last, interpolated length)."""
    M = max(x); tm = x.index(M); a = b = tm
    while a > 0 and x[a - 1] >= level * M:
        a -= 1
    while b < len(x) - 1 and x[b + 1] >= level * M:
        b += 1
    fa = (x[a] - level * M) / (x[a] - x[a - 1])
    fb = (x[b] - level * M) / (x[b] - x[b + 1])
    return a, b, (b - a) + fa + fb


def main():
    ck = Checker('plateaus_fig6_figs3')
    p = plt()
    # ---- Fig. 6 ----------------------------------------------------------------------
    s3 = SCENARIOS[3]
    w = (0.4, 0.29, 0.31)
    units = [[r['pI_X'] for r in run_single(s3, T, seed_step=off)] for off in (0, 10, 20)]
    agg = [sum(wi * u[t] for wi, u in zip(w, units)) for t in range(T + 1)]
    M = max(agg)
    a, b, interp = band(agg, 0.95)
    mx, mn = local_extrema(agg)
    tmin = next(t for t in mn if t > b)
    tmax2 = next(t for t in mx if t > tmin)
    tail = agg[tmax2 + 11:]
    src = 'Numerical illustration (plateauing) after Lemma A.6.1; Fig. 6'
    ck.equal('Fig. 6: consecutive steps at or above 95% of the maximum', b - a + 1, 21, None, src)
    ck.equal('Fig. 6: interpolated band length', interp, 20.96, 2, src)
    ck.equal('Fig. 6: minimum (% of maximum)', 100 * agg[tmin] / M, 46, 0, src)
    ck.equal('Fig. 6: steps from the band to the minimum', tmin - b, 14, None, src)
    ck.equal('Fig. 6: second local maximum (% of maximum)', 100 * agg[tmax2] / M, 64, 0, src)
    ck.equal('Fig. 6: steps from the minimum to the second maximum', tmax2 - tmin, 26, None, src)
    ck.within('Fig. 6: from 11 steps after the second maximum, lowest value (%)', 100 * min(tail) / M, 57.5, 61.5, src)
    ck.within('Fig. 6: from 11 steps after the second maximum, highest value (%)', 100 * max(tail) / M, 57.5, 61.5, src)
    ck.equal('Fig. 6: limit (% of maximum)', 100 * agg[-1] / M, 59.7, 1, src)
    save_series('fig6', {'step': list(range(T + 1)), 'unit1': [w[0] * x for x in units[0]],
                         'unit2': [w[1] * x for x in units[1]], 'unit3': [w[2] * x for x in units[2]],
                         'aggregate': agg})
    fig, ax = p.subplots(1, 2, figsize=(7.2, 2.8))
    for i in range(3):
        ax[0].plot(range(151), [w[i] * x for x in units[i][:151]], lw=0.8, label=f'unit {i + 1} (weighted)')
    ax[0].plot(range(151), agg[:151], color='k', lw=1.2, label='aggregate')
    ax[0].set_xlabel('step'); ax[0].set_ylabel('weighted infectious mass'); ax[0].legend(frameon=False, fontsize=7)
    ax[0].set_title('(a)', loc='left')
    ax[1].plot(range(151), [100 * x / M for x in agg[:151]], color='k', lw=1.2)
    ax[1].axvspan(a, b, color='0.85'); ax[1].axhline(95, color='0.6', lw=0.8, ls='--')
    ax[1].set_xlabel('step'); ax[1].set_ylabel('% of maximum'); ax[1].set_title('(b)', loc='left')
    savefig(fig, 'fig6')

    # ---- Fig. S3 ---------------------------------------------------------------------
    s1 = SCENARIOS[1]
    _, pN = fixed_point(s1.tau, s1.K, s1.m, s1.DE, s1.DI)
    pIX = pN * A_I(s1.m, s1.DE, s1.DI)
    r1 = run_replacement(s1, 2.0, T, seed_step=0)
    r2 = run_replacement(s1, 2.0, T, seed_step=18)
    Y = [0.6 * r1[t]['pI_Y'] + 0.4 * r2[t]['pI_Y'] for t in range(T + 1)]
    X = [0.6 * r1[t]['pI_X'] + 0.4 * r2[t]['pI_X'] for t in range(T + 1)]
    M = max(Y)
    a, b, _ = band(Y, 0.95)
    tx = next(t for t in range(T + 1) if X[t] < 0.01 * pIX)
    mx, mn = local_extrema(Y)
    tmin = next(t for t in mn if t > b)
    tmax2 = next(t for t in mx if t > tmin)
    src = 'Numerical illustration (plateau during strain replacement); Online Resource 1, Fig. S3'
    ck.equal('Fig. S3: steps of Y at or above 95% of its maximum', b - a + 1, 17, None, src)
    ck.equal('Fig. S3: X at the start of the window (% of endemic level)', 100 * X[a] / pIX, 47, 0, src)
    ck.equal('Fig. S3: X at the end of the window (% of endemic level)', 100 * X[b] / pIX, 13, 0, src)
    ck.equal('Fig. S3: steps after the window until X < 1%', tx - b, 17, None, src)
    ck.equal('Fig. S3: Y minimum after the window (% of maximum)', 100 * Y[tmin] / M, 56, 0, src)
    ck.equal('Fig. S3: steps from the window to the Y minimum', tmin - b, 26, None, src)
    ck.equal('Fig. S3: Y rebound (% of maximum)', 100 * Y[tmax2] / M, 76, 0, src)
    ck.equal('Fig. S3: Y limit (% of maximum)', 100 * Y[-1] / M, 70, 0, src)
    for k in (2, 3, 4, 5):
        q = SCENARIOS[k]
        rr = run_replacement(q, 2.0, T)
        _, pNY = fixed_point(2 * q.tau, q.K, q.m, q.DE, q.DI)
        over = max(r['pI_Y'] for r in rr) / (pNY * A_I(q.m, q.DE, q.DI)) - 1
        ck.true(f'Scenario {k}: overshoot of Y over its endemic level below 1% ({100 * over:.3f}%)',
                over < 0.01, src)
    save_series('fig_s3', {'step': list(range(T + 1)), 'p_I_X_aggregate': X, 'p_I_Y_aggregate': Y})
    fig, ax = p.subplots(figsize=(4.5, 2.8))
    ax.plot(range(301), Y[:301], lw=1.2, label='Y (aggregate)')
    ax.plot(range(301), X[:301], lw=1.2, ls=':', label='X (aggregate)')
    ax.axvspan(a, b, color='0.85')
    ax.set_xlabel('steps after the first introduction of Y'); ax.set_ylabel('weighted infectious mass')
    ax.legend(frameon=False, fontsize=7)
    savefig(fig, 'fig_s3')
    return ck.report()


if __name__ == '__main__':
    main()
