# Reproduced values compared with the published values

| Script | Reproduces | Agreeing checks | Run time |
|---|---|---|---|
| `scripts/table2_fig2.py` | Table 2, Fig. 2 | 25/25 | 0.7 s |
| `scripts/tables_s1_s2.py` | Online Resource 1: Tables S1, S2, Figs. S1, S2 | 42/42 | 0.2 s |
| `scripts/table_s3_fig3.py` | Online Resource 1: Table S3; Fig. 3; remarks on the rate of elimination and on replacement in the strong sense; seeding in the numerical observation; Lemma A.5.1 | 78/78 | 0.4 s |
| `scripts/cscp_examples.py` | Seeded populations of Section 3.3; example of Section 2 | 15/15 | 0.1 s |
| `scripts/cscp_limits.py` | Remark after Lemma A.2.2(a) (2A/B and limiting ratio) | 3/3 | 0.0 s |
| `scripts/table3_figs4_5.py` | Table 3, Figs. 4, 5; numerical observation; remark after Lemma A.3.1; Online Resource 1, Section S1.2 | 63/63 | 0.5 s |
| `scripts/stochastic_order.py` | Online Resource 1, Section S1.3 (stochastic ordering of cascade ages) | 12/12 | 0.1 s |
| `scripts/table4_finite_population.py` | Table 4; remark on the scale of the approximation (Theorem 5); Online Resource 1, Sections S1.4, S1.5 | 142/142 | 2.1 s |
| `scripts/reimportation.py` | Online Resource 1, Section S1.1 (re-importation and return seeding) | 24/24 | 1.4 s |
| `scripts/plateaus_fig6_figs3.py` | Fig. 6; Online Resource 1, Fig. S3 (plateaus, Lemma A.6.1) | 21/21 | 0.4 s |
| `scripts/perturbation_fig7.py` | Fig. 7 (fading of perturbations, Corollary A.7.2) | 20/20 | 0.2 s |
| `scripts/turnover_maximum.py` | Lemma A.1.1 (turnover bound and maximizer of the endemic level) | 30/30 | 0.1 s |
| `scripts/certificates.py` | Appendices B.1.3, B.4.2: interval certificates for Table 2 and Tables S1, S2 | 58/58 | 0.3 s |
| `scripts/tables_s4_s5_s7.py` | Online Resource 1: arithmetic of Tables S4, S5, S7 and of Sections S2.1, S2.2, S2.4 | 130/130 | 0.0 s |

Total: 663/663 checked values agree with the article and Online Resource 1.

Table S6 was not run (it needs the ECDC variant file; use `python run_all.py --ecdc`).
