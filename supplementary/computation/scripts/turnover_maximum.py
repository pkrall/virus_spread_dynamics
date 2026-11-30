"""Lemma A.1.1: dependence of endemicity and of the endemic level p_N* on the turnover
fraction m, with tau, K, D_E, D_I fixed.

Computes the largest turnover fraction m_dagger that supports endemicity (R_df = 1), the
maximizer m_max of p_N*(m) and the maximum, checks unimodality on a grid and the
monotonicity of m_dagger in D_E, and checks the example of Lemma A.1.1(d): for K = 1,
tau = 1, D_E = D_I = 2, 1 - m_max is a root of q^5 + 2q^4 + q^3 + 4q^2 - 2q - 4, which is
irreducible mod 3 and squarefree with factor degrees (2, 3) mod 11, so that its Galois
group over Q is S5 (Dedekind: a 5-cycle, and a product of a transposition and a 3-cycle
whose cube is a transposition; a transitive subgroup of S5 with a transposition and a
5-cycle is S5)."""
import itertools
import math
from common import Checker, save_table
from trtu_model.trtu import R_df, fixed_point, SCENARIOS


def m_dagger(tau, K, DE, DI):
    if tau * K * DI <= 1:
        return None
    lo, hi = 1e-15, 1 - 1e-15
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if R_df(tau, K, mid, DE, DI) > 1:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def pN_star(m, tau, K, DE, DI):
    return fixed_point(tau, K, m, DE, DI)[1]


def maximize(tau, K, DE, DI, tol=1e-13):
    """Golden-section search; p_N* is unimodal on (0, m_dagger) by Lemma A.1.1(c)."""
    md = m_dagger(tau, K, DE, DI)
    lo, hi = md * 1e-9, md * (1 - 1e-12)
    phi = (math.sqrt(5) - 1) / 2
    c, d = hi - phi * (hi - lo), lo + phi * (hi - lo)
    fc, fd = pN_star(c, tau, K, DE, DI), pN_star(d, tau, K, DE, DI)
    while hi - lo > tol:
        if fc > fd:
            hi, d, fd = d, c, fc
            c = hi - phi * (hi - lo); fc = pN_star(c, tau, K, DE, DI)
        else:
            lo, c, fc = c, d, fd
            d = lo + phi * (hi - lo); fd = pN_star(d, tau, K, DE, DI)
    m = 0.5 * (lo + hi)
    return md, m, pN_star(m, tau, K, DE, DI)


# ---- polynomials over GF(p) -------------------------------------------------------------
def _norm(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[0] == 0:
        a = a[1:]
    return a


def _divmod(a, b, p):
    a, b = _norm(a, p), _norm(b, p)
    inv, quot = pow(b[0], -1, p), []
    while len(a) >= len(b) and any(a):
        c = a[0] * inv % p
        quot.append(c)
        for i in range(len(b)):
            a[i] = (a[i] - c * b[i]) % p
        a = a[1:]
    return quot, (a if a else [0])


def _gcd(a, b, p):
    a, b = _norm(a, p), _norm(b, p)
    while any(b):
        a, b = b, _norm(_divmod(a, b, p)[1], p)
    return a


def factor_degrees(poly, p):
    """Degrees of the irreducible factors of a monic polynomial of degree <= 5 over GF(p)."""
    f, degs = _norm(poly, p), []
    for d in (1, 2):
        for tail in itertools.product(range(p), repeat=d):
            g = [1, *tail]
            if d == 2 and any(sum(c * pow(x, 2 - i, p) for i, c in enumerate(g)) % p == 0 for x in range(p)):
                continue
            while True:
                quot, rem = _divmod(f, g, p)
                if any(rem):
                    break
                degs.append(d); f = _norm(quot, p)
    if len(f) > 1:
        degs.append(len(f) - 1)
    return sorted(degs)


def squarefree(poly, p):
    n = len(poly) - 1
    deriv = [c * (n - i) for i, c in enumerate(poly[:-1])]
    return len(_gcd(poly, deriv, p)) == 1


def main():
    ck = Checker('turnover_maximum')
    src = 'Lemma A.1.1(d)'
    md, mmax, pmax = maximize(1.0, 1, 2, 2)
    P = [1, 2, 1, 4, -2, -4]
    f = lambda q: sum(c * q ** (5 - i) for i, c in enumerate(P))
    lo, hi = 0.5, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if (f(mid) < 0) == (f(lo) < 0) else (lo, mid)
    q0 = 0.5 * (lo + hi)
    ck.equal('Example: m_max', mmax, 0.1043081, 7, src)
    ck.equal('Example: p_N*(m_max)', pmax, 0.0309653, 7, src)
    ck.true(f'Example: 1 - m_max is the root of the quintic in (0.5, 1) (|diff| = {abs(1 - mmax - q0):.1e})',
            abs(1 - mmax - q0) < 1e-9, src)
    ck.equal('Quintic mod 3: irreducible', factor_degrees(P, 3), [5], None, src)
    ck.equal('Quintic mod 11: factor degrees', factor_degrees(P, 11), [2, 3], None, src)
    ck.true('Quintic squarefree mod 11', squarefree(P, 11), src)
    # K = 1: closed form p = m/(1-m) (1 - 1/R_df) (proof of Lemma A.1.1)
    for m in (0.02, 0.05, 0.1, 0.15):
        R = R_df(1.0, 1, m, 2, 2)
        ck.equal(f'K = 1 closed form at m = {m}', pN_star(m, 1.0, 1, 2, 2), m / (1 - m) * (1 - 1 / R), 12,
                 'proof of Lemma A.1.1')
    rows = [['Lemma A.1.1(d) example: tau=1, K=1, D_E=D_I=2', f'{md:.7f}', f'{mmax:.7f}', f'{pmax:.7f}', '', '']]
    for k, p in SCENARIOS.items():
        md, mmax, pmax = maximize(p.tau, p.K, p.DE, p.DI)
        grid = [md * i / 400 for i in range(1, 400)]
        vals = [pN_star(m, p.tau, p.K, p.DE, p.DI) for m in grid]
        imax = max(range(len(vals)), key=lambda i: vals[i])
        unimodal = all(vals[i] < vals[i + 1] for i in range(imax)) and \
                   all(vals[i] > vals[i + 1] for i in range(imax, len(vals) - 1))
        below_m = all(0 < v < m for v, m in zip(vals, grid))
        md_longer_latency = m_dagger(p.tau, p.K, p.DE + 1, p.DI)
        ck.true(f'Scenario {k}: p_N* unimodal on a grid of (0, m_dagger)', unimodal, 'Lemma A.1.1(c)')
        ck.true(f'Scenario {k}: 0 < p_N* < m on the grid', below_m, 'Lemma A.1.1(c)')
        ck.true(f'Scenario {k}: m_dagger decreases when D_E increases', md_longer_latency < md, 'Lemma A.1.1(b)')
        ck.true(f'Scenario {k}: m = {p.m} lies below m_dagger', p.m < md, 'Lemma A.1.1(b)')
        rows.append([f'Table 2, scenario {k}', f'{md:.6f}', f'{mmax:.6f}', f'{pmax:.6f}', p.m,
                     f'{md_longer_latency:.6f}'])
    save_table('turnover_maximum', ['Parameters', 'm_dagger', 'm_max', 'max p_N*', 'm in Table 2',
                                    'm_dagger with D_E + 1'], rows,
               'Lemma A.1.1: largest turnover fraction supporting endemicity and maximizer of p_N*(m).')
    return ck.report()


if __name__ == '__main__':
    main()
