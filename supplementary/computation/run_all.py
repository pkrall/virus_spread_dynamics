"""Regenerate all tables, figures, data series and certificates, and compare every
reproduced number with the value published in the article or in Online Resource 1.

    python run_all.py            # everything except Table S6
    python run_all.py --ecdc     # also Table S6 (downloads the ECDC variant file if needed)
    python run_all.py --ecdc path/to/ecdc_variants.csv

The comparison is written to outputs/CHECKS.md (one line per checked value in
outputs/checks/*.json)."""
import importlib
import json
import os
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(ROOT, 'scripts'))
sys.path.insert(0, ROOT)

SCRIPTS = [
    ('table2_fig2', 'Table 2, Fig. 2'),
    ('tables_s1_s2', 'Online Resource 1: Tables S1, S2, Figs. S1, S2'),
    ('table_s3_fig3', 'Online Resource 1: Table S3; Fig. 3; remarks on the rate of elimination and on replacement in the strong sense; seeding in the numerical observation; Lemma A.5.1'),
    ('cscp_examples', 'Seeded populations of Section 3.3; example of Section 2'),
    ('cscp_limits', 'Remark after Lemma A.2.2(a) (2A/B and limiting ratio)'),
    ('table3_figs4_5', 'Table 3, Figs. 4, 5; numerical observation; remark after Lemma A.3.1; Online Resource 1, Section S1.2'),
    ('stochastic_order', 'Online Resource 1, Section S1.3 (stochastic ordering of cascade ages)'),
    ('table4_finite_population', 'Table 4; remark on the scale of the approximation (Theorem 5); Online Resource 1, Sections S1.4, S1.5'),
    ('reimportation', 'Online Resource 1, Section S1.1 (re-importation and return seeding)'),
    ('plateaus_fig6_figs3', 'Fig. 6; Online Resource 1, Fig. S3 (plateaus, Lemma A.6.1)'),
    ('perturbation_fig7', 'Fig. 7 (fading of perturbations, Corollary A.7.2)'),
    ('turnover_maximum', 'Lemma A.1.1 (turnover bound and maximizer of the endemic level)'),
    ('certificates', 'Appendices B.1.3, B.4.2: interval certificates for Table 2 and Tables S1, S2'),
    ('tables_s4_s5_s7', 'Online Resource 1: arithmetic of Tables S4, S5, S7 and of Sections S2.1, S2.2, S2.4'),
]


def main():
    args = sys.argv[1:]
    ecdc = '--ecdc' in args
    ecdc_path = next((a for a in args if a != '--ecdc'), None)
    todo = list(SCRIPTS)
    if ecdc:
        todo.append(('table_s6_alpha_delta', 'Online Resource 1: Table S6 and its sensitivity analysis'))
    lines, all_ok, n_items, n_ok = [], True, 0, 0
    for mod, desc in todo:
        t0 = time.time()
        m = importlib.import_module(mod)
        ok = m.main(ecdc_path) if mod == 'table_s6_alpha_delta' else m.main()
        with open(os.path.join(ROOT, 'outputs', 'checks', mod + '.json')) as f:
            items = json.load(f)
        k = sum(i['ok'] for i in items)
        n_items += len(items); n_ok += k
        all_ok &= bool(ok)
        lines.append(f'| `scripts/{mod}.py` | {desc} | {k}/{len(items)} | {time.time() - t0:.1f} s |')
    with open(os.path.join(ROOT, 'outputs', 'CHECKS.md'), 'w') as f:
        f.write('# Reproduced values compared with the published values\n\n')
        f.write('| Script | Reproduces | Agreeing checks | Run time |\n|---|---|---|---|\n')
        f.write('\n'.join(lines) + '\n\n')
        f.write(f'Total: {n_ok}/{n_items} checked values agree with the article and Online Resource 1.\n')
        if not ecdc:
            f.write('\nTable S6 was not run (it needs the ECDC variant file; use `python run_all.py --ecdc`).\n')
    print(f'\nTotal: {n_ok}/{n_items} checked values agree with the published values.')
    return 0 if all_ok else 1


if __name__ == '__main__':
    sys.exit(main())
