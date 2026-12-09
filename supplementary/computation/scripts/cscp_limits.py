"""Numbers in the statements and proofs on the limiting cases of the seeded population.

1. Remark after Lemma A.2.2(a): for an expected total cascade size of 10, cluster size 7,
   D_E = 3 and D_I = 4, the bound 2A/B equals 0.175, whereas the limiting ratio of the
   exposure-reduction times (in-cluster probability -> 1, cross-cluster rate adjusted so
   that Gamma = 10) is 0.145.  The ratio of exposure-reduction times in the limit f -> 0
   is gamma_1 / gamma_i with lambda = exp(-gamma) the decay factor of the response kernel.
2. Proof of Lemma A.7.3 (Appendix B.2.6): the exact rational inequalities for G_3, the
   common baseline total cascade size 57/23 and the Y reproduction numbers.  G_3 and the
   two-member cascade size are also compared with the in-cluster chain of Appendix C."""
import math
from fractions import Fraction as Fr
from common import Checker, save_table
from trtu_model.cscp import CSCP, CSCPParams, in_cluster_cascade_size


def decay(n, rho_bar, Gamma, DE, DI):
    GC = in_cluster_cascade_size(n, rho_bar, DE, DI)
    rho = (1.0 - GC / Gamma) / (GC * DI)
    return CSCP(CSCPParams(n, rho_bar, rho, DE, DI)).decay_factor()


def G3(p):
    q = 1 - (1 - p) ** 2
    return 1 + 2 * (q + q * q - q ** 3)


def main():
    ck = Checker('cscp_limits')
    rows = []

    # ---- 1. Lemma A.2.2(a) -------------------------------------------------------------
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

    # ---- 2. Lemma A.7.3 (Appendix B.2.6) -----------------------------------------------
    src = 'Proof of Lemma A.7.3 (Appendix B.2.6)'
    ck.true('G3(11/100) < 3/2', G3(Fr(11, 100)) < Fr(3, 2), src)
    ck.true('3/2 < G3(3/25)', Fr(3, 2) < G3(Fr(3, 25)), src)
    ck.true('G3(11/50) > 19/10', G3(Fr(11, 50)) > Fr(19, 10), src)
    ck.true('G3 agrees with the in-cluster chain (n = 3, D_E = 1, D_I = 2)',
            all(abs(float(G3(Fr(k, 20))) - in_cluster_cascade_size(3, k / 20, 1, 2)) < 1e-12
                for k in range(21)), src)
    ck.true('2 - (1 - p)^2 agrees with the in-cluster chain (n = 2, D_E = 1, D_I = 2)',
            all(abs(2 - (1 - k / 20) ** 2 - in_cluster_cascade_size(2, k / 20, 1, 2)) < 1e-12
                for k in range(21)), src)
    DIa = 2
    systems = [('1', Fr(1), Fr(17, 57)), ('2', Fr(3, 2), Fr(5, 38)), ('3', Fr(3, 2), Fr(5, 38))]
    for name, GC, rho in systems:
        Gam = GC / (1 - GC * rho * DIa)
        ck.equal(f'system {name}: baseline total cascade size', Gam, Fr(57, 23), None, src)
        rows.append([f'Lemma A.7.3: system {name}, Gamma_X', str(Gam)])
    # p* with G3(p*) = 3/2, bisection on (11/100, 3/25)
    lo, hi = 0.11, 0.12
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if G3(mid) < 1.5 else (lo, mid)
    p_star = 0.5 * (lo + hi)
    ck.equal('system 2: in-cluster cascade size at p* (chain)', in_cluster_cascade_size(3, p_star, 1, 2), 1.5, 12, src)
    ck.equal('system 3: in-cluster cascade size at 1 - 1/sqrt(2) (chain)',
             in_cluster_cascade_size(2, 1 - 1 / math.sqrt(2), 1, 2), 1.5, 12, src)
    R1 = 2 * Fr(17, 57) * DIa
    R2 = G3(2 * p_star) * 2 * 5 / 38 * DIa
    R3 = (2 * math.sqrt(2) - 1) * 2 * 5 / 38 * DIa
    ck.equal('system 1: Y reproduction number 68/57', R1, Fr(68, 57), None, src)
    ck.true('system 1 is Y-supercritical', R1 > 1, src)
    ck.true('system 2 is Y-supercritical', R2 > 1, src)
    ck.true('system 3 remains Y-subcritical', R3 < 1, src)
    rows += [['Lemma A.7.3: p*', f'{p_star:.10f}'], ['Lemma A.7.3: Y reproduction numbers',
             f'{float(R1):.4f}, {R2:.4f}, {R3:.4f}']]
    save_table('cscp_limits', ['Quantity', 'Value'], rows,
               'Numbers in the remark after Lemma A.2.2(a) and in the proof of Lemma A.7.3.')
    return ck.report()


if __name__ == '__main__':
    main()
