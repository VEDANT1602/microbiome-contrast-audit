# Planning equivalence audits for synthetic microbiome data: two dietary contrasts in American Gut

Vedant Thaker · Independent researcher · GitHub preprint · December 2026

[Paper (PDF)](manuscript.pdf) · [Paper (Markdown)](manuscript.md) · [Technical-report catalog](https://github.com/VEDANT1602/research-library/blob/main/CATALOG.md) · [Methods supplement](METHODS.md) · [Changes since v1](REVISION_NOTES.md) · [Versioned source and results](https://github.com/VEDANT1602/microbiome-contrast-audit/tree/preprint-v2.0)

The high-plant-variety group averaged 0.274 bits more Shannon diversity than the low-variety group among 2,676 American Gut participants. The source contained 703 high-variety and 1,973 low-variety donors. To study a larger balanced design, the experiment sampled 1,400 observations per group **with replacement**. At a tolerance of 0.10 bits, all 4,000 simulated panels flagged complete erasure of the observed association. If half the association remained, 1,134 of 4,000 flagged the discrepancy. The paper also tests fitted count models on held-out donors and repeats the dietary analysis for daily versus no whole-grain consumption.

The fitted Dirichlet–multinomial passed the dietary equivalence audit in 63 of 500 overlapping fits. A classifier distinguished real profiles from this model's generated profiles with 98–99% accuracy across two evaluations. The simplest baseline, which draws from the same donor pool for both diets, gave both groups exactly the same expected diversity. The classifier scored about 50% on that baseline.

![Probability of confirming equivalence, flagging a discrepancy or leaving the audit inconclusive as the synthetic contrast changes](results/operating_curve.png)

## Results and code

| Question | Where to look |
|---|---|
| How were donors selected? | [Cohort flow](data/cohort_flow.json) and [observed contrasts](results/observed.csv) |
| What enrollment does a specified margin require? | [Calculator](planner.py), [examples](results/planning_examples.csv) and [empirical decision curves](results/operating_curve.csv) |
| What happened at this cohort's observed high/low ratio? | [Original audit](results/audit.csv) and [100,000-panel recheck](results/observed_mix_summary.csv) |
| Which fitted models preserved the Shannon contrast? | [500 fits per model](results/validation_fits.csv), [summary by model](results/validation_summary.csv) and [training-size comparison](results/validation_training_sensitivity.csv) |
| Does the result extend to whole grains or to complete count profiles? | [Dietary contrasts](results/exposure_shannon.csv), [Hellinger analyses](results/exposure_hellinger.csv) and [held-out projections](results/exposure_validation.csv) |
| Did a classifier recognize generated profiles? | [Two donor-disjoint evaluations](results/discriminator.csv) |

The calculator takes the two group standard deviations and a proposed tolerance in the same units. With equal group sizes, the example below gives 1,372 per group for 80% approximate power when the synthetic contrast matches exactly. The total of 2,744 is a prospective enrollment estimate. The archive contains 703 high-variety donors.

```text
python planner.py --sd-low 0.913284815 --sd-high 0.876201200 --margin 0.10
```

## Reproduce the study

Use Python 3.11. To obtain the version cited in the paper, clone the tag, enter the repository and create a virtual environment.

```text
git clone --branch preprint-v2.0 https://github.com/VEDANT1602/microbiome-contrast-audit.git
cd microbiome-contrast-audit
python -m venv .venv
```

Activate it with `source .venv/bin/activate` on macOS or Linux, or `.\.venv\Scripts\Activate.ps1` in PowerShell. Install the pinned dependencies with `python -m pip install -r requirements.txt`. Run the remaining commands from the repository root.

**Quick check of the released tables.** This downloads the original metadata, rebuilds the local participant file, then checks the observed contrasts, the original profile tables and the v2 profile summaries.

```text
python fetch_data.py
python verify.py --profiles
python check_profile_validation.py
python test_diagnostics.py
```

**Full rebuild over HTTPS.** These commands reconstruct the tables and figures, rerun the independent checks and render the PDF. The repeated five-fold analysis fits five models on each of 500 train/test splits. The donor-level working file stays in the checkout and is excluded from Git.

```text
python fetch_data.py
python analyze.py
python profile_audit.py
python figure.py
python operating_curve.py
python profile_validation.py
python training_size_sensitivity.py
python exposure_audit.py
python discriminator.py
python verify.py --sources --profiles --independent
python check_profile_validation.py
python -m unittest test_planning test_diagnostics
python build_pdf.py
```

**Reuse a local source cache.** For repeated runs, save the three files below in a directory named `american-gut-1250` beside the checkout. In the full sequence, substitute the seven commands below for their downloading counterparts. All other commands and output paths stay the same. Source readers verify SHA-256 before using the data.

| Source file | Role |
|---|---|
| [ag_map_with_alpha.txt](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/ag_map_with_alpha.txt) | Survey responses, donor linkage and archived diversity means |
| [deblur_125nt_no_blooms_rare.biom](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/deblur_125nt_no_blooms_rare.biom) | One rarefaction of 1,250 reads per sample across 27,248 numeric features |
| [collated_alpha.txt](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/collated_alpha.txt) | Ten rarefactions for checking the archived diversity means |

```text
python fetch_data.py --source ../american-gut-1250/ag_map_with_alpha.txt
python profile_audit.py --source-dir ../american-gut-1250
python profile_validation.py --source-dir ../american-gut-1250
python training_size_sensitivity.py --source-dir ../american-gut-1250
python exposure_audit.py --source-dir ../american-gut-1250
python discriminator.py --source-dir ../american-gut-1250
python verify.py --source-dir ../american-gut-1250 --profiles --independent
```

The repository distributes aggregate results. The original American Gut investigators document recruitment, survey design and processing in their article. The collated diversity measurements also have a versioned Figshare deposit. [American Gut study](https://doi.org/10.1128/mSystems.00031-18) · [Archived measurements](https://doi.org/10.6084/m9.figshare.6137312.v1)

## Author contributions

Vedant Thaker is the sole author. He chose the research direction, directed the project and specified the scientific and editorial checks. Following his instructions and under his ongoing supervision, OpenAI Codex wrote and ran the analysis code. He also used Codex to develop the audit design, interpret its outputs, and draft and revise the manuscript.
