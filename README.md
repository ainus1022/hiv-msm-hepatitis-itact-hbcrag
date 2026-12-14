# Analysis code

Analysis and figure-generation code for:

> **Seroprevalence of viral hepatitis markers and clinical utility of high-sensitivity
> iTACT-HBcrAg in men who have sex with men and are living with Human Immunodeficiency
> Virus: a cross-sectional study in Tokyo**

This repository reproduces **the statistical results, tables and figures reported in the
article** from the study dataset. Running `python run_all.py` regenerates the full set and
verifies each value against the reference values recorded in `config.py` and in the individual
scripts; the pipeline halts if any value fails to reproduce.

Two items in the article are abstracted from the medical record rather than computed here: the
history of AIDS in Table 1, and the case-level listing in Table 3 (`07` links that listing to
the study dataset).

Archived at Zenodo: https://doi.org/10.5281/zenodo.25178593 (all versions).

## Data availability

The individual-level dataset is **not included here**. It contains potentially identifying
clinical information from people with HIV and cannot be released publicly. It is available from
the corresponding author on reasonable request and with institutional approval.

The code is provided so that the analysis can be inspected, checked and re-run by anyone who
obtains the dataset through that route.

## Requirements

```bash
pip install -r requirements.txt
```

Verified on Python 3.10.12 (pandas 2.3.3, NumPy 2.2.6, SciPy 1.15.3, statsmodels 0.15.0,
Matplotlib 3.10.9, matplotlib-venn 1.1.2, openpyxl 3.1.5). The numerical steps (`01`, `02`,
`06`, `07`, `08`, `09`, `11`, `12`, `14`) were additionally re-run on Python 3.13.9 (pandas
2.3.3, NumPy 2.3.5, SciPy 1.16.3, statsmodels 0.14.5) and gave identical values.

The patient flow chart additionally requires the Graphviz `dot` binary (2.43.0):

```bash
brew install graphviz      # macOS
sudo apt install graphviz  # Debian/Ubuntu
```

## Usage

Place the dataset files in the parent directory (see `config.py` for the expected filenames),
then:

```bash
python run_all.py
```

## Pipeline

| Script | Purpose |
|---|---|
| `config.py` | Single source of truth: paths, assay thresholds, reference values, figure specification |
| `figstyle.py` | Journal figure specification (85/170 mm width, embedded fonts, line width > 0.25 pt; 300 dpi, raised to 600 dpi for the composed line-art figure) |
| `00_extract_hav_vaccine_history.py` | Derives HAV vaccination history from font-colour encoding in the source spreadsheet |
| `01_derive_and_validate.py` | Re-derives all serological flags from raw assay values using `config.THRESHOLDS`; validates against stored flags and reference values |
| `02_compute_numbers.py` | Table 1 (baseline characteristics as median and IQR; prevalence), counts quoted in the text, Venn regions, dual-infection patterns, co-infection burden profile |
| `03_figure_patient_flow.py` | Figure 2 panel A: patient flow chart (Graphviz `.dot` generated from the data, not hand-written) |
| `05_figure_coinfection_venn.py` | Figure 1: three-set Venn diagram (HAV natural infection / HBV / syphilis) |
| `06_table4_coinfection_burden.py` | Supplementary Table 1C: baseline characteristics by infection burden, with Kruskal–Wallis tests |
| `07_map_table2_to_imsid.py` | Links the published case numbering in Table 3 to the study dataset |
| `08_supple_figure1_antiHBc_and_itact.py` | Supplementary Figure 1 A/B/C: anti-HBc titres by iTACT-HBcrAg status (Mann–Whitney U), and correlations of iTACT-HBcrAg with anti-HBc and HBsAg (Spearman) |
| `09_figure2B_itact_bands.py` | Figure 2 panel B: iTACT-HBcrAg positivity by serological subgroup (one dot per participant) |
| `11_supple_table1_profiles.py` | Supplementary Table 1A: infection profiles |
| `12_table2_hav_by_hbv_syphilis.py` | Table 2 and Supplementary Table 1B: naturally acquired HAV infection by HBV and syphilis status, with age-adjusted logistic regression, test for trend, and sensitivity of the estimate to the handling of age |
| `13_figure2_flow_and_bands.py` | Composes Figure 2 from panels A and B |
| `14_itact_levels_and_characteristics.py` | iTACT-HBcrAg levels among positive individuals, and comparison of age, CD4 count and ALT between iTACT-HBcrAg-positive and -negative individuals (Mann–Whitney U) |
| `run_all.py` | Runs the full pipeline; halts on any validation failure |
| `verify_in_stata.do` | Optional independent re-computation of the test statistics and logistic regression models in Stata |

## Design notes

**Flags are re-derived, not trusted.** The dataset carries pre-computed positivity flags, but
`01` recomputes each one from the raw assay value using the thresholds declared in
`config.THRESHOLDS` and stops if any row disagrees. This makes it impossible for the thresholds
stated in the Methods to drift apart from the thresholds actually applied.

**Anti-HBc threshold.** Positivity is defined as ≥ 1.0 S/CO. A boundary case at exactly 1.0
exists, so `>` and `≥` differ by one participant; `01` reports this difference on every run.

**No hand-entered counts.** Every number in the figures — including the patient flow chart —
is derived from the data. The flow chart's `.dot` source is generated by `03` rather than
maintained by hand, and internal consistency (e.g. chronic + isolated + resolved = anti-HBc
positive; positive + negative = tested) is asserted each run.

**HAV natural infection.** The HAV set in the Venn diagram is restricted to serologically
confirmed natural infection; vaccine-induced immunity is excluded. Defining the set by anti-HAV
IgG positivity instead would count immunity as infection.

**Exploratory framing.** The iTACT-HBcrAg–positive group is small (n = 19). No adjustment for
multiple comparisons is applied and all such analyses are exploratory; this is stated in the
figures and in the article.

## Statistical methods

Description uses median (IQR) and n (%); quartiles use linear interpolation (the pandas default). Non-parametric methods are used for group comparison:
Mann–Whitney U for two groups, Kruskal–Wallis for the three infection burden groups, Fisher's
exact test for proportions, and Spearman's rank correlation. Odds ratios for naturally acquired
HAV infection by HBV and syphilis status come from logistic regression with age as a continuous
covariate, with a test for trend over the number of markers present (0, 1, or 2). Robustness of
that estimate to the handling of age — unadjusted, linear, quadratic and categorical age models,
and restriction to participants aged under 70 and under 60 years — is reported in full by `12`.
All tests two-tailed, α = 0.05.

## Licence

MIT — see `LICENSE`.

## Version history

- 2026-12-14: added the Table 1 baseline characteristics and the counts quoted in the text
  (`02`), the categorical age model of Supplementary Table S1B (`12`), and the iTACT-HBcrAg
  level summary and positive-versus-negative comparison (`14`); updated the Figure 2 layout
  (`03`, `09`); extended the Stata verification to the logistic regression models.
- 2026-09-08: first public release.
