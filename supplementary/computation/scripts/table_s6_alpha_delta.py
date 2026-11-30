"""Online Resource 1, Table S6: observed Alpha share below 1% after Delta establishment in
the 27 EU member states, from the GISAID-derived country-week records of the ECDC dataset
on SARS-CoV-2 variants (ECDC 2023a), weeks 2020-W40 to 2021-W52, with the threshold
sensitivity analysis described in Section S2.

Usage:
    python table_s6_alpha_delta.py [path/to/ecdc_variants.csv]
Without a path, the script looks for data/ecdc_variants.csv and otherwise tries to download
the archived ECDC file (https://opendata.ecdc.europa.eu/covid19/virusvariant/csv/data.csv).

Definitions (notes to Table S6):
* Shares are variant detections divided by sequences with a known variant (all sequences
  minus the detections of the category 'UNK').
* Alpha: B.1.1.7 and B.1.1.7+E484K; Delta: B.1.617.2 and AY.4.2.
* A week qualifies if at least 50 sequences with a known variant were reported.
  'Consecutive' means adjacent calendar (ISO) weeks that both qualify.
* Alpha established: first of two consecutive qualifying weeks with Alpha share >= 50%.
* Delta established: first of two consecutive qualifying weeks, from Alpha establishment
  on, with Delta share >= 10%.
* Endpoint: first of two consecutive qualifying weeks, from Alpha establishment on, with
  an observed Alpha share below 1%.
* Weeks between: qualifying weeks strictly between Alpha and Delta establishment, with the
  lowest Alpha share among them.
* Last column: Alpha detections and known-variant sequences pooled over the two endpoint
  weeks, with the one-sided 95% Clopper-Pearson upper bound of the Alpha share.
Only the Python standard library is used."""
import csv
import datetime as dt
import math
import os
import sys
import urllib.request
from collections import defaultdict
from common import Checker, save_table, ROOT

URL = 'https://opendata.ecdc.europa.eu/covid19/virusvariant/csv/data.csv'
EU27 = ['Austria', 'Belgium', 'Bulgaria', 'Croatia', 'Cyprus', 'Czechia', 'Denmark', 'Estonia',
        'Finland', 'France', 'Germany', 'Greece', 'Hungary', 'Ireland', 'Italy', 'Latvia',
        'Lithuania', 'Luxembourg', 'Malta', 'Netherlands', 'Poland', 'Portugal', 'Romania',
        'Slovakia', 'Slovenia', 'Spain', 'Sweden']
ALPHA = {'B.1.1.7', 'B.1.1.7+E484K'}
DELTA = {'B.1.617.2', 'AY.4.2'}
FIRST, LAST = (2020, 40), (2021, 52)

# Table S6 as published: qualifying weeks, Alpha est., Delta est., weeks between,
# lowest Alpha share between (%), endpoint, Delta to endpoint, Alpha, sequences, bound (%)
PUBLISHED = {
    'Austria': (60, '2021-06', '2021-22', 15, 50.6, '2021-28', 6, 8, 2351, 0.61),
    'Belgium': (65, '2021-07', '2021-22', 14, 59.1, '2021-31', 9, 20, 4623, 0.63),
    'Bulgaria': (47, '2021-03', '2021-25', 17, 71.1, '2021-32', 7, 0, 798, 0.37),
    'Croatia': (48, '2021-08', '2021-22', 13, 68.2, '2021-33', 11, 4, 893, 1.02),
    'Cyprus': (19, '2021-18', '2021-27', 1, 98.1, '2021-35', 8, 0, 130, 2.28),
    'Czechia': (64, '2021-05', '2021-20', 14, 68.2, '2021-30', 10, 3, 567, 1.36),
    'Denmark': (66, '2021-07', '2021-25', 17, 76.0, '2021-30', 5, 91, 11114, 0.97),
    'Estonia': (42, '2021-09', '2021-26', 12, 73.3, '2021-31', 5, 0, 360, 0.83),
    'Finland': (60, '2021-05', '2021-19', 13, 53.7, '2021-28', 9, 12, 1491, 1.30),
    'France': (66, '2021-04', '2021-22', 17, 50.4, '2021-32', 10, 52, 12620, 0.52),
    'Germany': (66, '2021-07', '2021-23', 15, 51.0, '2021-32', 9, 54, 13347, 0.51),
    'Greece': (49, '2021-04', '2021-29', 21, 12.7, '2021-35', 6, 1, 757, 0.63),
    'Hungary': (1, None, None, None, None, None, None, None, None, None),
    'Ireland': (60, '2021-03', '2021-23', 19, 73.2, '2021-31', 8, 11, 2743, 0.66),
    'Italy': (66, '2021-08', '2021-21', 12, 73.2, '2021-32', 11, 20, 3521, 0.82),
    'Latvia': (50, '2021-11', '2021-23', 11, 73.9, '2021-30', 7, 0, 151, 1.96),
    'Lithuania': (55, '2021-10', '2021-25', 14, 60.3, '2021-29', 4, 5, 1395, 0.75),
    'Luxembourg': (63, '2021-05', '2021-20', 14, 53.8, '2021-31', 11, 0, 388, 0.77),
    'Malta': (3, None, None, None, None, None, None, None, None, None),
    'Netherlands': (66, '2021-07', '2021-23', 15, 76.5, '2021-31', 8, 16, 2897, 0.84),
    'Poland': (52, '2021-07', '2021-26', 17, 70.0, '2021-32', 6, 2, 763, 0.82),
    'Portugal': (51, '2021-05', '2021-19', 9, 54.3, '2021-29', 10, 7, 967, 1.36),
    'Romania': (51, '2021-04', '2021-22', 16, 62.0, '2021-33', 11, 3, 368, 2.09),
    'Slovakia': (50, '2021-07', '2021-25', 17, 78.9, '2021-31', 6, 0, 480, 0.62),
    'Slovenia': (66, '2021-11', '2021-24', 12, 67.7, '2021-31', 7, 8, 1808, 0.80),
    'Spain': (66, '2021-07', '2021-23', 15, 62.5, '2021-33', 10, 25, 4703, 0.74),
    'Sweden': (61, '2021-06', '2021-22', 15, 65.5, '2021-30', 8, 35, 4613, 1.005),
}


# ---- data ----------------------------------------------------------------------------------
def load(path):
    """Country -> {(year, week): {'known': n, 'alpha': a, 'delta': d}} from GISAID records."""
    raw = defaultdict(lambda: defaultdict(lambda: {'seq': None, 'known_col': None, 'unk': 0,
                                                   'alpha': 0, 'delta': 0}))
    with open(path, newline='', encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            if row.get('source', '').strip().upper() != 'GISAID':
                continue
            c = row['country'].strip()
            if c not in EU27:
                continue
            y, w = (int(v) for v in row['year_week'].strip().replace('W', '').split('-'))
            if not (FIRST <= (y, w) <= LAST):
                continue
            rec = raw[c][(y, w)]
            v = row['variant'].strip()
            det = int(float(row['number_detections_variant'] or 0))
            if row.get('number_sequenced'):
                rec['seq'] = int(float(row['number_sequenced']))
            if row.get('number_sequenced_known_variant'):
                rec['known_col'] = int(float(row['number_sequenced_known_variant']))
            if v == 'UNK':
                rec['unk'] += det
            if v in ALPHA:
                rec['alpha'] += det
            if v in DELTA:
                rec['delta'] += det
    data = {}
    for c, weeks in raw.items():
        data[c] = {}
        for yw, rec in weeks.items():
            known = rec['known_col'] if rec['known_col'] is not None else (rec['seq'] or 0) - rec['unk']
            data[c][yw] = {'known': known, 'alpha': rec['alpha'], 'delta': rec['delta']}
    return data


def iso_weeks():
    out, d = [], dt.date.fromisocalendar(*FIRST, 1)
    while d.isocalendar()[:2] <= LAST:
        out.append(tuple(d.isocalendar()[:2]))
        d += dt.timedelta(days=7)
    return out


WEEKS = iso_weeks()
INDEX = {w: i for i, w in enumerate(WEEKS)}


def label(w):
    return f'{w[0]}-{w[1]:02d}'


# ---- statistics ----------------------------------------------------------------------------
def binom_cdf(x, n, p):
    if p <= 0:
        return 1.0
    if p >= 1:
        return 0.0 if x < n else 1.0
    lp, lq = math.log(p), math.log1p(-p)
    terms = [math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1) + k * lp + (n - k) * lq
             for k in range(x + 1)]
    mx = max(terms)
    return math.exp(mx) * sum(math.exp(t - mx) for t in terms)


def clopper_pearson_upper(x, n, alpha=0.05):
    """One-sided upper (1 - alpha) bound: p with P(X <= x; n, p) = alpha."""
    if x >= n:
        return 1.0
    lo, hi = x / n, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if binom_cdf(x, n, mid) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---- analysis ------------------------------------------------------------------------------
def analyse(weeks, min_seq=50, alpha_thr=0.50, delta_thr=0.10):
    q = {w: v for w, v in weeks.items() if v['known'] >= min_seq}
    share = {w: (v['alpha'] / v['known'], v['delta'] / v['known']) for w, v in q.items()}
    order = [w for w in WEEKS if w in q]

    def first_pair(cond, start_idx=0):
        for w in order:
            i = INDEX[w]
            if i < start_idx or i + 1 >= len(WEEKS):
                continue
            nxt = WEEKS[i + 1]
            if nxt in q and cond(w) and cond(nxt):
                return w
        return None

    res = {'qualifying': len(order)}
    a = first_pair(lambda w: share[w][0] >= alpha_thr)
    if a is None:
        return res
    d = first_pair(lambda w: share[w][1] >= delta_thr, INDEX[a])
    e = first_pair(lambda w: share[w][0] < 0.01, INDEX[a])
    res.update(alpha=a, delta=d, endpoint=e)
    if d is not None:
        between = [w for w in order if INDEX[a] < INDEX[w] < INDEX[d]]
        res['between'] = len(between)
        res['lowest_between'] = min((share[w][0] for w in between), default=None)
        res['violations'] = [(label(w), share[w][0]) for w in order
                             if INDEX[a] <= INDEX[w] < INDEX[d] and share[w][0] < 0.01]
    if e is not None:
        e2 = WEEKS[INDEX[e] + 1]
        x = q[e]['alpha'] + q[e2]['alpha']
        n = q[e]['known'] + q[e2]['known']
        res.update(end_alpha=x, end_seq=n, bound=clopper_pearson_upper(x, n))
        if d is not None:
            res['delta_to_end'] = INDEX[e] - INDEX[d]
    return res


def main(path=None):
    ck = Checker('table_s6_alpha_delta')
    path = path or os.path.join(ROOT, 'data', 'ecdc_variants.csv')
    if not os.path.exists(path):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        print(f'Downloading {URL} ...')
        urllib.request.urlretrieve(URL, path)
    data = load(path)
    rows = []
    for c in EU27:
        r = analyse(data.get(c, {}))
        pub = PUBLISHED[c]
        if 'alpha' not in r or r.get('delta') is None or r.get('endpoint') is None:
            rows.append([c, r['qualifying'], '–', '–', '–', '–', '–', '–'])
            ck.equal(f'{c}: qualifying weeks', r['qualifying'], pub[0], None, 'Table S6')
            ck.true(f'{c}: criteria not applicable, as in the published table', pub[1] is None, 'Table S6')
            continue
        comp = (r['qualifying'], label(r['alpha']), label(r['delta']), r['between'],
                round(100 * r['lowest_between'], 1), label(r['endpoint']), r['delta_to_end'],
                r['end_alpha'], r['end_seq'], round(100 * r['bound'], 3 if c == 'Sweden' else 2))
        names = ('qualifying weeks', 'Alpha established', 'Delta established', 'weeks between',
                 'lowest Alpha share between', 'endpoint', 'Delta to endpoint', 'Alpha at endpoint',
                 'sequences at endpoint', 'upper bound')
        for nm, v, e in zip(names, comp, pub):
            ck.equal(f'{c}: {nm}', v, e, None, 'Table S6')
        rows.append([c, r['qualifying'], label(r['alpha']), label(r['delta']),
                     f"{r['between']} ({100 * r['lowest_between']:.1f})", label(r['endpoint']),
                     r['delta_to_end'], f"{r['end_alpha']} / {r['end_seq']:,} ({100 * r['bound']:.2f})"])
    # summary statements of Section S2.2
    res = {c: analyse(data.get(c, {})) for c in EU27}
    ok = {c: r for c, r in res.items() if r.get('alpha') and r.get('delta') and r.get('endpoint')}
    src = 'Online Resource 1, Section S2.2'
    ck.equal('countries with Alpha established and criteria applicable', len(ok), 25, None, src)
    ck.true('in all of them the endpoint follows Delta establishment',
            all(INDEX[r['endpoint']] > INDEX[r['delta']] for r in ok.values()), src)
    ck.true('no qualifying week between Alpha and Delta establishment below 1%',
            all(not r['violations'] for r in ok.values()), src)
    gaps = [r['delta_to_end'] for r in ok.values()]
    ck.equal('Delta to endpoint: shortest (weeks)', min(gaps), 4, None, src)
    ck.equal('Delta to endpoint: longest (weeks)', max(gaps), 11, None, src)
    ck.equal('lowest Alpha share between establishments (Greece, %)', 100 * ok['Greece']['lowest_between'], 12.7, 1, src)
    ck.true('lowest Alpha share between establishments at least 50% elsewhere',
            all(r['lowest_between'] >= 0.5 for c, r in ok.items() if c != 'Greece'), src)
    ck.equal('upper bounds below 1%', sum(r['bound'] < 0.01 for r in ok.values()), 17, None, src)
    ck.true('all upper bounds below 2.3%', all(r['bound'] < 0.023 for r in ok.values()), src)

    save_table('table_s6', ['Country', 'Qualifying weeks', 'Alpha established', 'Delta established',
                            'Weeks between (lowest Alpha share, %)', 'Endpoint: Alpha share < 1%',
                            'Delta to endpoint (weeks)', 'Alpha / sequences at endpoint (upper bound, %)'],
               rows, 'Table S6. Observed Alpha share below 1% after Delta establishment in EU countries.')

    # sensitivity analysis
    sens, unexpected = [], []
    for min_seq in (20, 30, 50, 75, 100):
        for a_thr in (0.25, 0.50):
            for d_thr in (0.05, 0.10, 0.50):
                n_app, viol, before = 0, [], []
                for c in EU27:
                    r = analyse(data.get(c, {}), min_seq, a_thr, d_thr)
                    if r.get('alpha') is None or r.get('delta') is None or r.get('endpoint') is None:
                        continue
                    n_app += 1
                    viol += [f'{c} {w} ({100 * s:.1f}%)' for w, s in r.get('violations', [])]
                    if INDEX[r['endpoint']] < INDEX[r['delta']]:
                        before.append(c)
                    for w, s in r.get('violations', []):
                        if not (min_seq == 100 and d_thr == 0.50 and c == 'Luxembourg' and w == '2021-26'):
                            unexpected.append((min_seq, a_thr, d_thr, c, w))
                sens.append([min_seq, f'{int(100 * a_thr)}%', f'{int(100 * d_thr)}%', n_app,
                             '; '.join(viol) or 'none', ', '.join(before) or 'none'])
    save_table('table_s6_sensitivity', ['min. known-variant sequences per week', 'Alpha threshold',
                                        'Delta threshold', 'countries with criteria applicable',
                                        'qualifying weeks with Alpha share < 1% before Delta establishment',
                                        'endpoint before Delta establishment'], sens,
               'Threshold sensitivity of Table S6.')
    ck.true('sensitivity: the only week below 1% before Delta establishment is Luxembourg 2021-W26 '
            '(at least 100 sequences, Delta threshold 50%)', not unexpected, src)
    return ck.report()


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else None)
