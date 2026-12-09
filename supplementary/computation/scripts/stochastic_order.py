"""Online Resource 1, Section S1.3: stochastic ordering of the cascade ages in the examples
of Table 3.

For the clustered systems CSCP_x2 and CSCP_x3 and the mass-action system CSCP_x1, all
with Gamma = 10, the claim P_j(a) >= P_1(a) for all a >= 0 is equivalent to
T_j(a) <= T_1(a), where T(a) = sum_{b > a} h(b) is the tail of the response kernel.

* a <= D_E = 3: the profiles coincide (only the seed is exposed).
* 4 <= a < A_j*: direct comparison.  T_1(a) is bounded below by omitting the terms beyond
  age 4,000; T_j(a) is bounded above by adding the geometric bound for these terms.
* a >= A_j*: geometric bounds.  With lambda' = 0.981066 (not above the decay factor of
  CSCP_x1) and c = min h_1(a)/lambda'^a over the ages 200 to 206 (L = 7 consecutive
  ages), T_1(a) >= c lambda'^(a+1)/(1 - lambda').  With lambda'' = 0.963236 and 0.969291
  (not below the decay factors of CSCP_x2 and CSCP_x3) and H = n (D_E + D_I),
  T_j(a) <= Gamma_C lambda''^(a+1-H)/(1 - lambda'').
Published: A_2* = 232, A_3* = 282; smallest relative gaps 2.0% and 1.8%."""
import numpy as np
from common import Checker, save_table
from trtu_model.cscp import example_cscps, CSCP

AMAX = 4000
LAM1 = 0.981066
LAMJ = {'x2': 0.963236, 'x3': 0.969291}
A_STAR = {'x2': 232, 'x3': 282}
GAP = {'x2': 2.0, 'x3': 1.8}


def tails(h):
    """T(a) = sum_{a < b <= AMAX} h(b), a = 0..AMAX."""
    c = np.cumsum(h[::-1])[::-1]          # c[a] = sum_{b >= a} h(b)
    return np.append(c[1:], 0.0)


def main():
    ck = Checker('stochastic_order')
    src = 'Online Resource 1, Section S1.3'
    p1, p2, p3 = example_cscps()
    c1 = CSCP(p1)
    h1 = c1.kernel(AMAX)
    T1_low = tails(h1)
    lam_x1 = c1.decay_factor()
    ck.true(f"lambda' = {LAM1} does not exceed the decay factor of CSCP_x1 ({lam_x1:.7f})",
            LAM1 <= lam_x1, src)
    L = p1.DE + p1.DI
    ck.true("rho sum_{b=D_E+1}^{L} lambda'^-b >= 1 (induction step of the lower bound)",
            p1.rho * sum(LAM1 ** (-b) for b in range(p1.DE + 1, L + 1)) >= 1, src)
    c = min(h1[a] / LAM1 ** a for a in range(200, 207))
    ages = np.arange(AMAX + 1)
    T1_geo = c * LAM1 ** (ages + 1.0) / (1 - LAM1)
    rows = []
    for p in (p2, p3):
        cj = CSCP(p)
        hj = cj.kernel(AMAX)
        lam = cj.decay_factor()
        lj = LAMJ[p.name]
        H = p.n * (p.DE + p.DI)
        ck.true(f"lambda'' = {lj} is not below the decay factor of CSCP_{p.name} ({lam:.7f})",
                lj >= lam, src)
        ck.true(f'CSCP_{p.name}: profiles coincide with CSCP_x1 up to age D_E = 3',
                all(abs(hj[a] - h1[a]) < 1e-15 for a in range(p.DE + 1)), src)
        geo = lambda a: cj.Gamma_C * lj ** (a + 1.0 - H) / (1 - lj)
        Tj_up = tails(hj) + geo(AMAX)
        Tj_geo = geo(ages)
        # A_j*: first age from which the geometric upper bound stays below the lower bound
        below = Tj_geo < T1_geo
        a_star = next(a for a in range(p.DE + 1, AMAX) if below[a:].all())
        ck.equal(f'CSCP_{p.name}: A* (start of the geometric comparison)', a_star, A_STAR[p.name], None, src)
        rng = range(p.DE + 1, a_star)
        gap = min((T1_low[a] - Tj_up[a]) / T1_low[a] for a in rng)
        ck.equal(f'CSCP_{p.name}: smallest relative gap for 4 <= a < A* (%)', 100 * gap, GAP[p.name], 1, src)
        ck.true(f'CSCP_{p.name}: T_j(a) <= T_1(a) for all ages (direct and geometric parts)',
                gap > 0 and below[a_star:].all() and lj < LAM1, src)
        rows.append([p.name, f'{lam:.7f}', lj, H, a_star, f'{100 * gap:.2f}%'])
    save_table('stochastic_order', ['CSCP', 'decay factor', "lambda''", 'H', 'A*',
                                    'smallest relative gap, 4 <= a < A*'], rows,
               f"Online Resource 1, Section S1.3: stochastic ordering of cascade ages "
               f"(lambda' = {LAM1}, c = {c:.6g}).")
    return ck.report()


if __name__ == '__main__':
    main()
