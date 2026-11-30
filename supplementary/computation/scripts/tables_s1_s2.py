"""Online Resource 1, Tables S1 and S2 and Figs. S1 and S2: non-monotone adjustment after
stepwise changes of the contact intensity K between scenarios 3 and 4 of Table 2.

Start at the fixed point for K0 (step 0); at step s >= 1 the contact intensity is
K(s) = K0 + (K1 - K0) min(s, n)/n, with ramp length n = 5, 10 or 20."""
from common import Checker, save_table, save_series, plt, savefig, fmt
from trtu_model.trtu import UnitParams, run_single, fixed_point, local_extrema

TAU, M, DE, DI = 0.12, 0.035, 3, 4
T = 1500
PUBLISHED = {
    # S1 (K 10 -> 20): p_N*, max, step, min, step, max2, step
    ('S1', 5): (0.0311, 0.0458, 8, 0.0278, 23, 0.0321, 40),
    ('S1', 10): (0.0311, 0.0455, 10, 0.0281, 25, 0.0321, 43),
    ('S1', 20): (0.0311, 0.0397, 14, 0.0291, 32, 0.0317, 48),
    # S2 (K 20 -> 10): p_N*, min, step, max, step, min2, step
    ('S2', 5): (0.0266, 0.0171, 11, 0.0307, 37, 0.0253, 61),
    ('S2', 10): (0.0266, 0.0178, 15, 0.0304, 40, 0.0254, 64),
    ('S2', 20): (0.0266, 0.0197, 20, 0.0294, 48, 0.0257, 72),
}


def ramp(K0, K1, n):
    return lambda s: K0 if s == 0 else K0 + (K1 - K0) * min(s, n) / n


def ramp_run(K0, K1, n, T=T):
    return run_single(UnitParams(TAU, K1, M, DE, DI), T, K_of_step=ramp(K0, K1, n),
                      start='fixed', K0=K0)


def extrema(x, increase):
    mx, mn = local_extrema(x)
    if increase:
        t1 = max(range(len(x)), key=lambda t: x[t])
        t2 = min((t for t in mn if t > t1), key=lambda t: x[t])
        t3 = max((t for t in mx if t > t2), key=lambda t: x[t])
    else:
        t1 = min(range(len(x)), key=lambda t: x[t])
        t2 = max((t for t in mx if t > t1), key=lambda t: x[t])
        t3 = min((t for t in mn if t > t2), key=lambda t: x[t])
    return t1, t2, t3


def main():
    ck = Checker('tables_s1_s2')
    p = plt()
    for tab, (K0, K1) in (('S1', (10, 20)), ('S2', (20, 10))):
        rows = []
        fig, ax = p.subplots(figsize=(3.6, 2.6))
        _, pN = fixed_point(TAU, K1, M, DE, DI)
        for n in (5, 10, 20):
            traj = ramp_run(K0, K1, n)
            x = [r['pN_X'] for r in traj]
            t1, t2, t3 = extrema(x, increase=(K1 > K0))
            vals = (pN, x[t1], t1, x[t2], t2, x[t3], t3)
            rows.append([n, fmt(pN), fmt(x[t1]), t1, fmt(x[t2]), t2, fmt(x[t3]), t3])
            for i, (v, e) in enumerate(zip(vals, PUBLISHED[(tab, n)])):
                ck.equal(f'Table {tab}, ramp {n}, column {i + 2}', v, e,
                         4 if isinstance(e, float) else None, f'Online Resource 1, Table {tab}')
            ax.plot(range(121), x[:121], lw=1, label=f'ramp {n} steps')
            save_series(f'table_{tab.lower()}_ramp{n}', {'step': list(range(len(x))), 'p_N': x,
                                                         'K': [ramp(K0, K1, n)(s) for s in range(len(x))]})
        ax.axhline(pN, color='0.6', lw=0.8, ls='--')
        ax.set_xlabel('steps after the start of the ramp'); ax.set_ylabel('new exposures $p_N$')
        ax.legend(frameon=False)
        savefig(fig, f'fig_{tab.lower()}')
        if K1 > K0:
            head = ['Steps', 'p_N*', 'p_N max', 'step', 'p_N min', 'step', 'p_N max2', 'step']
            cap = 'Table S1. Transition from scenario 3 to scenario 4 by stepwise increase of K.'
        else:
            head = ['Steps', 'p_N*', 'p_N min', 'step', 'p_N max', 'step', 'p_N min2', 'step']
            cap = 'Table S2. Transition from scenario 4 to scenario 3 by stepwise reduction of K.'
        save_table(f'table_{tab.lower()}', head, rows, cap)
    return ck.report()


if __name__ == '__main__':
    main()
