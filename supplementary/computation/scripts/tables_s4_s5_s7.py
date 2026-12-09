"""Online Resource 1, Section S2: arithmetic of Tables S4, S5 and S7 and of the numbers
quoted from them in Sections S2.1, S2.2 and S2.4.

The input counts are those printed in the tables (sources: GISAID via ECDC 2023a; RKI 2023;
BLGL 2023).  Checked: the percentages and estimated counts of Tables S4 and S5
(estimated cases = reported cases x detections / all sequenced, rounded to the nearest
case), the quoted rises and declines, and the relative declines of Table S7.  Relative
declines are computed from the unrounded estimates."""
from common import Checker, save_table

# Table S4 (Denmark, 2021): week, reported, sequenced, B.1.1.7, B.1.617.2,
# printed shares (%), printed estimates
S4 = [
    ('2021-W22', 5666, 3885, 3815, 32, 98.2, 0.8, 5564, 47),
    ('2021-W23', 2823, 1997, 1923, 65, 96.3, 3.3, 2718, 92),
    ('2021-W24', 1659, 1090, 993, 91, 91.1, 8.3, 1511, 139),
    ('2021-W25', 1324, 973, 633, 329, 65.1, 33.8, 861, 448),
    ('2021-W26', 2681, 2153, 669, 1465, 31.1, 68.0, 833, 1824),
    ('2021-W27', 4621, 2972, 389, 2575, 13.1, 86.6, 605, 4004),
    ('2021-W28', 6823, 6093, 326, 5758, 5.4, 94.5, 365, 6448),
    ('2021-W29', 5299, 4782, 124, 4653, 2.6, 97.3, 137, 5156),
    ('2021-W30', 6256, 5547, 55, 5488, 1.0, 98.9, 62, 6189),
    ('2021-W31', 6360, 5369, 36, 5327, 0.7, 99.2, 43, 6310),
]
# Table S5 (Denmark, 2022): week, reported, sequenced, BA.2, BA.2+L452X, BA.4, BA.5,
# printed shares (%), printed estimates BA.2 (+), BA.4, BA.5
S5 = [
    ('2022-W20', 3826, 2910, 2464, 264, 52, 114, (84.7, 9.1, 1.8, 3.9), (3587, 68, 150)),
    ('2022-W21', 3062, 2236, 1500, 313, 82, 317, (67.1, 14.0, 3.7, 14.2), (2483, 112, 434)),
    ('2022-W22', 3464, 2308, 1161, 319, 117, 703, (50.3, 13.8, 5.1, 30.5), (2221, 176, 1055)),
    ('2022-W23', 5128, 3591, 1108, 529, 265, 1684, (30.9, 14.7, 7.4, 46.9), (2338, 378, 2405)),
    ('2022-W24', 7136, 5732, 1084, 598, 456, 3588, (18.9, 10.4, 8.0, 62.6), (2094, 568, 4467)),
    ('2022-W25', 8757, 4528, 475, 373, 356, 3324, (10.5, 8.2, 7.9, 73.4), (1640, 688, 6429)),
    ('2022-W26', 10784, 4120, 207, 223, 289, 3394, (5.0, 5.4, 7.0, 82.4), (1126, 756, 8884)),
    ('2022-W27', 12329, 3945, 134, 129, 304, 3372, (3.4, 3.3, 7.7, 85.5), (822, 950, 10538)),
    ('2022-W28', 12049, 3959, 47, 79, 247, 3578, (1.2, 2.0, 6.2, 90.4), (383, 752, 10889)),
    ('2022-W29', 10250, 4338, 35, 44, 253, 3999, (0.8, 1.0, 5.8, 92.2), (187, 598, 9449)),
]
# Table S7: 7-day incidence per 100k, weeks 2022-W37..W50
S7_WEEKS = list(range(37, 51))
S7 = {'Munich': [219, 395, 916, 1187, 947, 357, 205, 109, 123, 92, 102, 107, 126, 150],
      'Berlin': [273, 341, 550, 701, 772, 649, 448, 291, 242, 201, 203, 220, 239, 266]}


def main():
    ck = Checker('tables_s4_s5_s7')
    src4, src5, src7 = 'Online Resource 1, Table S4', 'Online Resource 1, Table S5', 'Online Resource 1, Table S7'
    alpha, delta = [], []
    for w, rep, seq, a, d, pa, pd, ea, ed in S4:
        ck.equal(f'{w}: B.1.1.7 share (%)', 100 * a / seq, pa, 1, src4)
        ck.equal(f'{w}: B.1.617.2 share (%)', 100 * d / seq, pd, 1, src4)
        ck.equal(f'{w}: estimated B.1.1.7', round(rep * a / seq), ea, None, src4)
        ck.equal(f'{w}: estimated B.1.617.2', round(rep * d / seq), ed, None, src4)
        alpha.append(rep * a / seq); delta.append(rep * d / seq)
    ba2, ba5 = [], []
    for w, rep, seq, b2, bl, b4, b5, pct, est in S5:
        for nm, v, e in zip(('BA.2', 'BA.2+L452X', 'BA.4', 'BA.5'), (b2, bl, b4, b5), pct):
            ck.equal(f'{w}: {nm} share (%)', 100 * v / seq, e, 1, src5)
        for nm, v, e in zip(('BA.2 (+)', 'BA.4', 'BA.5'), (b2 + bl, b4, b5), est):
            ck.equal(f'{w}: estimated {nm}', round(rep * v / seq), e, None, src5)
        ba2.append(rep * (b2 + bl) / seq); ba5.append(rep * b5 / seq)

    s21, s22 = 'Online Resource 1, Section S2.1', 'Online Resource 1, Section S2.2'
    ck.equal('Alpha estimate W22', round(alpha[0]), 5564, None, s21)
    ck.equal('Alpha estimate W31', round(alpha[-1]), 43, None, s21)
    ck.equal('Delta estimate W22', round(delta[0]), 47, None, s21)
    ck.equal('Delta estimate W31', round(delta[-1]), 6310, None, s21)
    ck.equal('BA.2 (+) estimate W20', round(ba2[0]), 3587, None, s21)
    ck.equal('BA.2 (+) estimate W29', round(ba2[-1]), 187, None, s21)
    ck.equal('BA.5 estimate W20', round(ba5[0]), 150, None, s21)
    ck.equal('BA.5 maximum (W28)', round(max(ba5)), 10889, None, s21)
    ck.equal('BA.5 estimate W29', round(ba5[-1]), 9449, None, s21)
    ck.true('BA.2 (+) one-week increase W22 -> W23 (2,221 -> 2,338), the only increase',
            [i for i in range(9) if ba2[i + 1] > ba2[i]] == [2], s21)
    ck.true('Alpha continues to decline W25 -> W26 (861 -> 833)', alpha[4] < alpha[3], s21)
    ck.equal('decline of estimated Alpha incidence W22 -> W24 (%)', 100 * (1 - alpha[2] / alpha[0]), 72.8, 1, s21)
    for i, e in enumerate((51.1, 44.4, 43.0, 3.3)):
        ck.equal(f'weekly decline of estimated Alpha W{22 + i} -> W{23 + i} (%)',
                 100 * (1 - alpha[i + 1] / alpha[i]), e, 1, s22)

    s24 = 'Online Resource 1, Section S2.4'
    rows = []
    for city, peak_w, end_w, e in (('Munich', 40, 44, 9.2), ('Berlin', 41, 45, 31.3)):
        x = S7[city]
        ck.equal(f'{city}: peak week', S7_WEEKS[x.index(max(x))], peak_w, None, s24)
        v = 100 * x[S7_WEEKS.index(end_w)] / max(x)
        ck.equal(f'{city}: W{end_w} as % of the peak', v, e, 1, s24)
        rows.append([city, f'W{peak_w}', max(x), f'W{end_w}', x[S7_WEEKS.index(end_w)], f'{v:.1f}%'])
    save_table('table_s7_declines', ['City', 'peak week', 'peak', 'week', 'value', '% of peak'], rows,
               'Online Resource 1, Section S2.4: decline after the 2022 Oktoberfest (Table S7).')
    return ck.report()


if __name__ == '__main__':
    main()
