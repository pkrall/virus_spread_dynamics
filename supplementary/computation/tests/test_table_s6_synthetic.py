"""Synthetic test of the Table S6 pipeline (no ECDC download needed).

Builds a file in the ECDC long format for one country with known establishment weeks and
checks that the analysis recovers them.  Run: python tests/test_table_s6_synthetic.py"""
import csv
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'scripts'))
from table_s6_alpha_delta import load, analyse, WEEKS, label, clopper_pearson_upper  # noqa: E402


def shares(w):
    y, k = w
    t = (y - 2020) * 53 + k  # monotone index
    if (y, k) < (2021, 6):
        a = 0.3 if (y, k) >= (2021, 3) else 0.05
    elif (y, k) < (2021, 28):
        a = 0.8
    else:
        a = 0.004
    d = 0.2 if (y, k) >= (2021, 22) else 0.0
    if (y, k) >= (2021, 28):
        d = 0.99
    return a, min(d, 1 - a)


def main():
    rows = []
    for w in WEEKS:
        a, d = shares(w)
        known = 250 if w != (2021, 10) else 30  # one non-qualifying week
        unk = 7
        na, nd = round(a * known), round(d * known)
        other = known - na - nd
        yw = label(w)
        for v, n in (('B.1.1.7', na), ('B.1.617.2', nd), ('Other', other), ('UNK', unk)):
            rows.append({'country': 'Austria', 'country_code': 'AT', 'year_week': yw, 'source': 'GISAID',
                         'new_cases': 1000, 'number_sequenced': known + unk, 'percent_cases_sequenced': '',
                         'valid_denominator': 'Yes', 'variant': v, 'number_detections_variant': n,
                         'number_sequenced_known_variant': known, 'percent_variant': ''})
            rows.append({**rows[-1], 'source': 'TESSy', 'number_detections_variant': 0})
    fd, path = tempfile.mkstemp(suffix='.csv')
    with os.fdopen(fd, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    data = load(path)
    r = analyse(data['Austria'])
    os.remove(path)
    assert label(r['alpha']) == '2021-06', r
    assert label(r['delta']) == '2021-22', r
    assert label(r['endpoint']) == '2021-28', r
    assert r['delta_to_end'] == 6
    assert r['qualifying'] == len(WEEKS) - 1
    assert r['between'] == 14, r['between']          # 2021-07..2021-21 (15 weeks) minus the non-qualifying 2021-10
    assert r['end_alpha'] == 2 and r['end_seq'] == 500
    assert abs(r['bound'] - clopper_pearson_upper(2, 500)) < 1e-15
    assert r['violations'] == []
    print('table S6 pipeline: synthetic test passed')


if __name__ == '__main__':
    main()
