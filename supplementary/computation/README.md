# computation

Code, numerical results and interval-arithmetic certificates for

> P. Krall, C. Krall: *Endemicity, strain replacement and transient dynamics in a population
> seeded from turnover-renewed transmission units* (submitted to the Journal of Mathematical
> Biology), and its Online Resource 1.

Every table, figure and numerical statement of the article and of Section S1 of Online
Resource 1 is regenerated from the model definitions. Each reproduced number is compared
automatically with the value printed in the papers. Table S6 is the exception: its script
needs the ECDC variant file, which it downloads when asked.

## Quick start

```bash
pip install -r requirements.txt      # numpy, matplotlib
python run_all.py                    # about 10 s; writes outputs/ and outputs/CHECKS.md
python run_all.py --ecdc             # additionally Table S6 (downloads the ECDC file)
python tests/test_table_s6_synthetic.py
python tests/test_waning.py          # waning rule against the bounds of Proposition A.8.1
python scripts/table4_finite_population.py --admit-infected   # also Table 4 under the rule of S1.5
```

`run_all.py` ends with a line of the form `Total: 663/663 checked values agree with the
published values` and exits with a non-zero status if any value disagrees. The individual
comparisons, with their sources in the papers, are in `outputs/checks/*.json`, and the summary
is in `outputs/CHECKS.md`. Each script in `scripts/` can also be run on its own from that folder.

Tested with Python 3.13, numpy 2.5 and matplotlib 3.11. The model code needs numpy. The
certificates (`trtu_model/interval.py`, `trtu_model/certify.py`) and the Table S6 analysis use
only the Python standard library.

## What reproduces what

| Article / Online Resource 1 | Script | Outputs |
|---|---|---|
| Table 2, Fig. 2 | `scripts/table2_fig2.py` | `tables/table2.*`, `figures/fig2.*`, `data/fig2_*.csv` |
| Tables S1, S2, Figs. S1, S2 | `scripts/tables_s1_s2.py` | `tables/table_s1.*`, `tables/table_s2.*`, `figures/fig_s1.*`, `figures/fig_s2.*` |
| Table S3, Fig. 3; remark on the rate of elimination (after Lemma A.1.4); remark on replacement in the strong sense (after Corollary A.4.1); seeding of Y and X in the numerical observation (strain replacement); remark on t_ref in Lemma A.5.1 | `scripts/table_s3_fig3.py` | `tables/table_s3.*`, `figures/fig3.*` |
| Parameters of CSCP_x1, x2, x3 (Section 3.3); example in Section 2 | `scripts/cscp_examples.py` | `tables/cscp_examples.*`, `data/response_kernels.csv` |
| Remark after Lemma A.2.2(a) (bound 2A/B = 0.175, limiting ratio 0.145) | `scripts/cscp_limits.py` | `tables/cscp_limits.*` |
| Table 3, Figs. 4, 5; numerical observation (strain replacement); remark after Lemma A.3.1; Online Resource 1, Section S1.2 (cluster and exposure counts) | `scripts/table3_figs4_5.py` | `tables/table3.*`, `tables/lemma_a31_counts.*`, `figures/fig4.*`, `figures/fig5.*` |
| Online Resource 1, Section S1.3 (stochastic ordering of cascade ages) | `scripts/stochastic_order.py` | `tables/stochastic_order.*` |
| Table 4; remark on the scale of the approximation (Theorem 5); Section 3.2(i) (accounting of immune arrivals); Online Resource 1, Sections S1.4 and S1.5 | `scripts/table4_finite_population.py` | `tables/table4.*`, `tables/table4_remark.*`, `tables/table4_admit_infected.*` (with `--admit-infected`) |
| Online Resource 1, Section S1.1 (re-importation of the incumbent and return seeding) | `scripts/reimportation.py` | `tables/reimportation.*` |
| Fig. 6, Fig. S3 (plateaus, Lemma A.6.1) | `scripts/plateaus_fig6_figs3.py` | `figures/fig6.*`, `figures/fig_s3.*` |
| Fig. 7 (fading of perturbations, Corollary A.7.2) | `scripts/perturbation_fig7.py` | `figures/fig7.*`, `data/fig7.csv` |
| Lemma A.1.1 (turnover bound m†, maximizer of p_N*, quintic example with Galois group S5) | `scripts/turnover_maximum.py` | `tables/turnover_maximum.*` |
| Appendices B.1.3 and B.4.2 (certificates for Table 2 and Tables S1, S2) | `scripts/certificates.py` | `certificates/*.txt`, `tables/certificates_summary.*` |
| Arithmetic of Tables S4, S5, S7 and the numbers quoted from them (Sections S2.1, S2.2, S2.4) | `scripts/tables_s4_s5_s7.py` | `tables/table_s7_declines.*` |
| Table S6 and its threshold sensitivity (Section S2.2) | `scripts/table_s6_alpha_delta.py` | `tables/table_s6.*`, `tables/table_s6_sensitivity.*` |

Fig. 1 is a schematic and is not generated. The counts in Tables S4, S5 and S7 of Online
Resource 1 are taken from the official sources cited there; `scripts/tables_s4_s5_s7.py`
checks the shares, estimated case numbers and relative declines derived from them.

## Model code (`trtu_model/`)

- `trtu.py`: single- and two-strain transmission units (Section 2.1). The state at step t
  is the delayed vector (p_S(t), c(t−1), …, c(t−L)), L = D_E + D_I, where c is the cohort
  inflow into the exposed compartment. Exposed and infectious fractions are the cohort
  sums (2). Exposures are allocated between the strains by rule (3), seeding follows the rule
  for p_Ñ,V with seed 0.01 m, and the fixed point is computed as in Lemma A.1.2. A fraction
  ζ of the arrivals is immune (ζ = 0 in all examples of the model; time-dependent ζ(t) in
  the finite-population variant).
- `cscp.py`: the cluster-state chain of Appendix C (chain binomial within clusters of size n),
  expected in-cluster cascade sizes, the response kernel h(a), the decay factor, the
  stationary abundances for constant seeding (shift extension) and the abundance recursion
  with time-dependent parameters.
- `coupled.py`: the coupled system (Section 2.4, κ_V(t) = α p_I,V(t)) and the
  finite-population variant of Section 3.2: (i) exchange with the departure counter D,
  (ii) arrivals drawn from the members who are neither exposed nor infectious, immune with
  probability ζ(t) = z(t)/(1 − a_X(t) − a_Y(t)), (iii) acceptance 1 − u(t−1) with the cap
  min{1, M/J(t)}, (iv) waning at rate `w` (cluster-level renewal after H = nL steps).
  r = 0 gives the model. `account='conserving'` gives the account of Online Resource 1,
  Section S1.4, and `arrivals='admit_infected'` the rule of Section S1.5. It also contains
  the replacement measures used in Tables 3, 4 and S3.
- `interval.py`, `certify.py`: 80-digit outward-rounded interval arithmetic and the
  certificates of Appendices B.1.3 and B.4.2.

Conventions that matter for the numbers:

- **Seeding.** Seeding is σ = 0.01 m at the seeding step. In a two-strain unit,
  p_Ñ,V = p_N,V (1 − (σ_X + σ_Y)/p_S) + σ_V.
- **Steady-state starts.** These use the shift extension: the unit is at the X-only fixed
  point with constant history, and the seeded population holds the stationary abundance for
  constant seeding α p_I,X*.
- **Order within a step.** At step t, κ_V(t) is computed from the unit's history first. The
  cluster abundances are then advanced to step t, and only then does the unit expose and
  update to t+1. In the variant, the unit uses the immune fraction ζ(t) of the arrivals.
- **Counted steps.** The Y share is counted from the first step after the seeding of Y at
  which it reaches 1% to the first step at which it reaches 95%, both included.
- **Elapsed steps.** These are differences of step indices: from the seeding of Y to the
  first step at or below 1% of the reference level, and from the first step at or below 90%
  to the first step at or below 1%.
- **Fig. 7.** The perturbed parameters are used in the updates that produce the states at
  steps 200 to 219.
- **Re-importation (Online Resource 1, Section S1.1).** In the second experiment, the return seeding is
  σ_V(t) = φ ℐ_V(t−1) for both strains at every step. The X-only steady state with return is
  reached by running X alone for 8,000 steps.

## Certificates

`scripts/certificates.py` writes one file per example to `outputs/certificates/`. Each file
contains:

- the fixed-point bracket (with H(N_lo) > 0 > H(N_hi)) and the enclosure of X*;
- the box radius r and power P;
- the tube B_0, …, B_P with B_(k+1) = F(B_k);
- the bound on ‖DF^P‖_∞ over B, from the interval product of the Jacobian enclosures;
- the entry step with ‖X_t − X*‖_∞ at entry;
- the enclosures of p_N(t) up to the entry step;
- the strict separation of each tabulated extremum.

Additions, multiplications and divisions use the decimal module's correctly rounded
operations with directed rounding. Integer powers use repeated directed multiplication.
Non-integer powers, which are needed for the 20-step ramps, use exp and ln, widened by two
units in the last place. The results agree with Appendices B.1.3 and B.4.2 to all printed
digits:

- scenario 3: the enclosures of p_N at steps 32, 53, 79 and 103 (B.1.3); the fixed-point
  bracket, with H equal to 3.5299·10⁻¹⁸ and −2.4611·10⁻¹⁷ at its ends, and
  p_S* ∈ [0.2654505499315444, 0.2654505499315445]; ‖DF²⁴‖ ≤ 0.846151839477; the trajectory
  enters the box at step 203 at distance 3.0640403924·10⁻⁵ (B.4.2);
- the bounds 0.9072, 0.8869, 0.8956 and 0.8917 and the entry steps 588, 229, 123 and 154 for
  scenarios 1, 2, 4 and 5;
- the entry steps 92, 95 and 99 (Table S1) and 161, 163 and 148 (Table S2).

## Table S6 data

`scripts/table_s6_alpha_delta.py` reads the GISAID-derived records of the ECDC dataset *Data
on SARS-CoV-2 variants in the EU/EEA* (ECDC 2023a). It uses `data/ecdc_variants.csv` if that
file exists and otherwise downloads
`https://opendata.ecdc.europa.eu/covid19/virusvariant/csv/data.csv`. The data are subject to
ECDC's copyright policy and GISAID's data usage policy, so they are not redistributed here.

The script compares its result with Table S6 as published, country by country, and with the
summary statements of Section S2.2. It also writes the threshold-sensitivity table. The
Clopper–Pearson bounds are computed with the standard library; they reproduce all 25
published bounds from the published counts. The analysis logic is tested on synthetic data
in `tests/test_table_s6_synthetic.py`.

## Layout

```
computation/
  run_all.py            regenerate everything and compare with the published values
  requirements.txt
  trtu_model/           model code (transmission units, seeded populations, coupling,
                        finite-population variant, interval arithmetic, certificates)
  scripts/              one script per group of tables and figures; common.py holds helpers
  tests/                synthetic test of the Table S6 pipeline; consistency test of the
                        waning rule (Proposition A.8.1)
  outputs/              generated: tables (CSV and Markdown), figures (PNG and PDF),
                        data series (CSV), certificates (TXT), checks (JSON), CHECKS.md
  data/                 (created on demand) ECDC variant file for Table S6
```
