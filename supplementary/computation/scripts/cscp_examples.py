"""Parameters and response kernels of the three seeded populations of Section 3.3, and the
worked example of Section 2 (CSCP_x2: R_c = 0.6, 2.5 clusters per cascade, Gamma = 10), and
the decay factors lambda_X quoted in Corollary A.4.1(f).

The in-cluster probabilities are fine-tuned by bisection so that the expected in-cluster
cascade sizes are 4 (n = 7) and 3 (n = 5); the cross-cluster rates then give an expected
total cascade size of 10."""
import numpy as np
from common import Checker, save_table, save_series
from trtu_model.cscp import example_cscps, CSCP

AMAX = 3000


def main():
    ck = Checker('cscp_examples')
    src = 'Section 3.3 and the example of Section 2'
    rows, kern = [], {'a': list(range(AMAX + 1))}
    for p in example_cscps():
        c = CSCP(p)
        h = c.kernel(AMAX)
        lam = c.decay_factor()
        rows.append([p.name, p.n, f'{p.rho_bar:.11f}', f'{p.rho:.6f}', f'{c.Gamma_C:.6f}',
                     f'{c.R_c:.6f}', f'{c.Gamma_total:.6f}', f'{lam:.6f}', f'{h[:p.DE + 2].sum() / c.Gamma_total:.4f}',
                     c.chain.size])
        kern[f'h_{p.name}'] = h.tolist()
        ck.equal(f'CSCP_{p.name}: expected total cascade size', c.Gamma_total, 10.0, 9, src)
        ck.equal(f'CSCP_{p.name}: kernel sums to the cascade size', float(h.sum()), 10.0, 9, src)
        ck.equal(f'CSCP_{p.name}: cluster-level reproduction number', c.R_c,
                 {'x1': 0.9, 'x2': 0.6, 'x3': 0.7}[p.name], 9, src)
        if p.n > 1:
            ck.equal(f'CSCP_{p.name}: in-cluster probability (10 significant digits)',
                     float(f'{p.rho_bar:.10g}'), {'x2': 0.06094531916, 'x3': 0.08131295535}[p.name], 11, src)
        ck.equal(f'CSCP_{p.name}: rho', p.rho, {'x1': 0.225, 'x2': 0.0375, 'x3': 0.0583}[p.name],
                 4 if p.name != 'x3' else 4, src)
        ck.equal(f'CSCP_{p.name}: decay factor lambda_X of the response kernel', lam,
                 {'x1': 0.981, 'x2': 0.963, 'x3': 0.969}[p.name], 3, 'Corollary A.4.1(f)')
        if p.name == 'x2':
            ck.equal('Section 2 example: clusters per cascade 1/(1 - R_c)', 1 / (1 - c.R_c), 2.5, 9, src)
    save_table('cscp_examples', ['CSCP', 'n', 'rho_bar', 'rho', 'Gamma_C*', 'R_c', 'Gamma', 'decay factor lambda',
                                 'kernel share at ages <= D_E + 1', 'cluster states'], rows,
               'Seeded populations of Section 3.3 (D_E = 3, D_I = 4).')
    save_series('response_kernels', kern)
    return ck.report()


if __name__ == '__main__':
    main()
