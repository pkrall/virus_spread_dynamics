"""Shared helpers: output paths, tables, figures and checks against the published values."""
import csv
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

OUT = os.path.join(ROOT, 'outputs')
TABLES = os.path.join(OUT, 'tables')
FIGURES = os.path.join(OUT, 'figures')
DATA = os.path.join(OUT, 'data')
CHECKS = os.path.join(OUT, 'checks')
CERTS = os.path.join(OUT, 'certificates')
for d in (OUT, TABLES, FIGURES, DATA, CHECKS, CERTS):
    os.makedirs(d, exist_ok=True)


def save_table(name, header, rows, caption=''):
    """Write a table as CSV and as Markdown."""
    with open(os.path.join(TABLES, name + '.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    with open(os.path.join(TABLES, name + '.md'), 'w') as f:
        if caption:
            f.write(caption + '\n\n')
        f.write('| ' + ' | '.join(str(h) for h in header) + ' |\n')
        f.write('|' + '---|' * len(header) + '\n')
        for r in rows:
            f.write('| ' + ' | '.join(str(x) for x in r) + ' |\n')


def save_series(name, columns: dict):
    """Write equally long series as CSV (one column per key)."""
    keys = list(columns)
    n = len(columns[keys[0]])
    with open(os.path.join(DATA, name + '.csv'), 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(keys)
        for i in range(n):
            w.writerow([columns[k][i] for k in keys])


def fmt(x, d=4):
    return f'{x:.{d}f}'


class Checker:
    """Compares computed values with the values printed in the article or in Online
    Resource 1.  A float is compared after rounding to the printed number of decimals;
    integers must agree exactly; ranges are checked with lo <= value <= hi."""

    def __init__(self, script):
        self.script = script
        self.items = []

    def equal(self, label, value, expected, decimals=None, source=''):
        if decimals is None:
            ok = value == expected
            shown = value
        else:
            shown = round(value, decimals)
            ok = abs(shown - expected) < 0.5 * 10 ** (-decimals) + 1e-12
        self.items.append(dict(label=label, computed=shown, expected=expected, ok=bool(ok),
                               source=source))
        return ok

    def within(self, label, value, lo, hi, source=''):
        ok = lo <= value <= hi
        self.items.append(dict(label=label, computed=value, expected=f'[{lo}, {hi}]',
                               ok=bool(ok), source=source))
        return ok

    def true(self, label, cond, source=''):
        self.items.append(dict(label=label, computed=bool(cond), expected=True, ok=bool(cond),
                               source=source))
        return cond

    def report(self):
        n_ok = sum(i['ok'] for i in self.items)
        with open(os.path.join(CHECKS, self.script + '.json'), 'w') as f:
            json.dump(self.items, f, indent=1, default=str)
        for i in self.items:
            if not i['ok']:
                print(f"  MISMATCH {i['label']}: computed {i['computed']}, published {i['expected']}")
        print(f'{self.script}: {n_ok}/{len(self.items)} checks agree with the published values')
        return n_ok == len(self.items)


def plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as p
    p.rcParams.update({'font.family': 'serif', 'font.size': 9, 'axes.spines.top': False,
                       'axes.spines.right': False, 'figure.dpi': 150})
    return p


def savefig(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIGURES, name + '.png'), dpi=300)
    fig.savefig(os.path.join(FIGURES, name + '.pdf'))
