"""Fig. 7: fading out of a temporary perturbation in the three CSCPs of Table 3
(numerical illustration after Corollary A.7.2).

Constant seeding kappa = 0.025 with the CSCPs in their steady state (baseline exposure
intensity 0.25).  During the update steps 200 <= t < 220 (the updates that produce the
states at steps 200..219) the in-cluster probability is multiplied by 1.5 and the
cross-cluster rate by 1.25; from step 220 on, the baseline parameters apply."""
from common import Checker, save_series, plt, savefig
from trtu_model.cscp import example_cscps, CSCP, Abundance, in_cluster_cascade_size

KAPPA = 0.025
T = 1200


def main():
    ck = Checker('perturbation_fig7')
    src = 'Numerical illustration (fading out of perturbations) after Corollary A.7.2; Fig. 7'
    res = {}
    for p in example_cscps():
        c = CSCP(p)
        ab = Abundance(c.chain, c.stationary_abundance(KAPPA))
        I = [ab.new_exposures()]
        for t in range(1, T + 1):
            pert = 200 <= t < 220
            ab.step(KAPPA, p.rho_bar * (1.5 if pert else 1.0), p.rho * (1.25 if pert else 1.0))
            I.append(ab.new_exposures())
        res[p.name] = (p, I)
        base = KAPPA * c.Gamma_total
        ck.equal(f'CSCP_{p.name}: baseline intensity', base, 0.25, 2, src)
        GCp = in_cluster_cascade_size(p.n, 1.5 * p.rho_bar, p.DE, p.DI) if p.n > 1 else 1.0
        Rcp = GCp * 1.25 * p.rho * p.DI
        ck.equal(f'CSCP_{p.name}: perturbed cluster-level reproduction number', Rcp,
                 {'x1': 1.125, 'x2': 1.028, 'x3': 1.135}[p.name], 3, src)
        if p.n > 1:
            ck.equal(f'CSCP_{p.name}: perturbed in-cluster cascade size', GCp,
                     {'x2': 5.484, 'x3': 3.890}[p.name], 3, src)
        peak = max(I)
        ck.equal(f'CSCP_{p.name}: peak', peak, {'x1': 0.5281, 'x2': 0.5205, 'x3': 0.5448}[p.name], 4, src)
        ck.equal(f'CSCP_{p.name}: peak / baseline', peak / base, {'x1': 2.11, 'x2': 2.08, 'x3': 2.18}[p.name], 2, src)
        ck.equal(f'CSCP_{p.name}: excess at step 250', I[250] - base,
                 {'x1': 0.1282, 'x2': 0.0590, 'x3': 0.0831}[p.name], 4, src)
        last = max(t for t in range(len(I)) if abs(I[t] - base) > 0.01 * base)
        ck.equal(f'CSCP_{p.name}: post-intervention steps until within 1% for good', last + 1 - 220,
                 {'x1': 237, 'x2': 115, 'x3': 143}[p.name], None, src)
    save_series('fig7', {'step': list(range(T + 1)), **{f'I_{k}': v[1] for k, v in res.items()}})
    p = plt()
    fig, ax = p.subplots(figsize=(6.0, 3.0))
    colors = {'x1': 'tab:blue', 'x2': 'tab:orange', 'x3': 'tab:green'}
    for k, (pp, I) in res.items():
        ax.plot(range(150, 551), I[150:551], color=colors[k], lw=1, label=f'CSCP$_{{{k}}}$')
    ax.axvspan(200, 219, color='0.88'); ax.axhline(0.25, color='0.5', lw=0.8, ls='--')
    ax.set_xlabel('step'); ax.set_ylabel('exposure intensity'); ax.legend(frameon=False, fontsize=7)
    savefig(fig, 'fig7')
    return ck.report()


if __name__ == '__main__':
    main()
