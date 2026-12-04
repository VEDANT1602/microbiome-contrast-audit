# Detecting loss and confirming equivalence in an American Gut synthetic-data audit

Vedant Thaker · Preprint · December 2026

[Read the paper](manuscript.pdf) · [Read the Markdown edition](manuscript.md) · [Browse the numerical results](results/)

At a budget of 700 real participants split equally between two diet groups, 3,318 of 4,000 simulated audits detected complete loss of the observed diet–diversity association. At that same budget, zero of 4,000 established that a perfectly matched synthetic contrast was within 0.10 bits. Both decisions used the same participants and uncertainty interval in each simulated panel.

The underlying data comprise 1,973 low- and 703 high-plant-variety participants from the 2018 American Gut archive. A separate held-out experiment fits four simple count-profile models on these donors. The group-mean multinomial model overestimated mean Shannon diversity by 2.55 bits in the low group and 2.37 bits in the high group on the primary split. Subtracting these errors made a much smaller discrepancy visible in the between-group contrast. The results apply to this endpoint and cohort.

![Two panels showing different sample sizes for confirming a preserved contrast and detecting erasure](results/validation.png)

## Reproduction

Run the following commands from the repository root with Python 3.11 in a new virtual environment. The data steps use the public [American Gut manuscript archive](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/). Each download is checked against the study's SHA-256 fingerprint. Participant-level working files stay local.

```text
python -m pip install -r requirements.txt
python fetch_data.py
python analyze.py
python profile_audit.py
python figure.py
python verify.py --profiles --sources --independent
python build_pdf.py
```

For a quick smoke test, run `python fetch_data.py` followed by `python verify.py --profiles` on a checkout containing the published results. This checks the cohort and decision tables. The full verification above also reads the original rarefaction replicates, recalculates count-model expectations directly from the BIOM file, and tests decision frequencies under a second random number generator. The final command rebuilds a readable PDF from the Markdown source and figure. The released PDF has also undergone a metadata cleanup.

| File | Contents |
|---|---|
| [Cohort flow](data/cohort_flow.json) | Response categories, exclusions, group counts and source checksum |
| [Observed contrasts](results/observed.csv) | Group means, standard deviations and 95% Welch intervals |
| [Audit decisions](results/audit.csv) | Equivalent, outside and inconclusive decisions for 192 combinations of budget, allocation, margin and synthetic contrast |
| [Count-table comparison](results/profile_cohort.csv) | Single-rarefaction entropy versus the mean of ten rarefactions |
| [Profile means](results/profile_means.csv) | Held-out donors, exact model expectations and Monte Carlo checks |
| [Profile contrasts](results/profile_contrasts.csv) | Fitted-minus-real error, conditional 90% intervals and both sensitivity splits |

The full grid uses 4,000 panels per design, reusing each panel across candidate contrasts and tolerances. A row with zero equivalence decisions records an observed simulation count. Audit sizes above the available high-group count are prospective resampling scenarios. The two profile splits share participants and therefore measure sensitivity to the partition.

The [source study](https://doi.org/10.1128/mSystems.00031-18) documents recruitment, sample processing and survey limitations. The [separate collated diversity file](https://doi.org/10.6084/m9.figshare.6137312.v1) supports independent checks of the ten-rarefaction means. The paper's contribution statement records Vedant Thaker's direction of the project and the assistance used in its analysis and writing.
