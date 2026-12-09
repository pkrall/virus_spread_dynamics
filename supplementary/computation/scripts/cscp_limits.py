"""Remark after Lemma A.2.2(a): for an expected total cascade size of 10, cluster size 7,
   D_E = 3 and D_I = 4, the bound 2A/B equals 0.175, whereas the limiting ratio of the
   exposure-reduction times (in-cluster probability -> 1, cross-cluster rate adjusted so
   that Gamma = 10) is 0.145.  The ratio of exposure-reduction times in the limit f -> 0
   is gamma_1 / gamma_i with lambda = exp(-gamma) the decay factor of the response kernel."""
import math
from common import Checker, save_table
from trtu_model.cscp import CSCP, CSCPParams, in_cluster_cascade_size


def decay(n, rho_bar, Gamma, DE, DI):
    GC = in_cluster_cascade_size(n, rho_bar, DE, DI)
    rho = (1.0 - GC / Gamma) / (GC * DI)
    return CSCP(CSCPParams(n, rho_bar, rho, DE, DI)).decay_factor()


def main():
    ck = Checker('cscp_limits')
    rows = []

    src = 'Remark after Lemma A.2.2(a)'
    G, n, DE, DI = 10.0, 7, 3, 4
    A, B = math.log(G / (G - 1)), math.log(G / (G - n))
    ck.equal('bound 2A/B (Gamma = 10, n = 7)', 2 * A / B, 0.175, 3, src)
    g1 = -math.log(decay(1, 0.0, G, DE, DI))
    ratios = []
    for rb in (1 - 1e-3, 1 - 1e-6, 1 - 1e-9):
        ratios.append(g1 / -math.log(decay(n, rb, G, DE, DI)))
    ck.equal('limiting ratio of the exposure-reduction times', ratios[-1], 0.145, 3, src)
    ck.true('ratio settled as the in-cluster probability tends to one',
            abs(ratios[-1] - ratios[-2]) < 1e-6, src)
    rows += [['Lemma A.2.2(a): 2A/B', f'{2 * A / B:.4f}'],
             ['Lemma A.2.2(a): gamma_1/gamma_i, in-cluster probability 1 - 1e-9', f'{ratios[-1]:.4f}']]

    save_table('cscp_limits', ['Quantity', 'Value'], rows,
               'Numbers in the remark after Lemma A.2.2(a).')
    return ck.report()


if __name__ == '__main__':
    main()
