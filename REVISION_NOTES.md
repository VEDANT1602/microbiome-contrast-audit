# Revision notes for preprint v2.0

Vedant Thaker · December 2026

The review reproduced the main arithmetic of the first edition and asked whether the audit could judge a fitted generator. This revision tests five models, repeats the evaluation on new partitions of the donors and adds a second dietary exposure. [Tagged edition](https://github.com/VEDANT1602/microbiome-contrast-audit/tree/preprint-v2.0) · [Reproduction instructions](README.md)

### 1. Fit a generator to the data

The new model fits a Dirichlet–multinomial separately to each diet group's count profiles. The fit estimates the mean composition and an overdispersion parameter from training donors. On the first five-fold partition, its first fit predicted a Shannon contrast of 0.226 bits against 0.288 in held-out donors. Its discrepancy interval, −0.134 to +0.011 bits, crossed the lower equivalence limit. Direct draws of 8,192 profiles per group checked the calculated means on this fit. The four original baselines remain available for comparison. Xu and colleagues' flow model provides context for the study. [First-fit means and simulation checks](results/validation_fixed_mc.csv) · [All fitted contrasts](results/validation_fits.csv)

### 2. Make the sample-size calculation reusable

The calculator accepts both group standard deviations, the fraction allocated to the high group, the tolerance and the target power. With a balanced allocation and a 0.10-bit margin, the observed standard deviations give 2,743.54 people before rounding, or 1,372 per arm. Five separately reported contrasts with Bonferroni error control and 80% target power for each require 4,172 under the same planning assumptions. Joint power for all five decisions is a separate option. These are normal approximations for an exactly matched, fixed synthetic contrast. [Calculator and options](planner.py) · [Planning examples](results/planning_examples.csv)

### 3. Give an accurate generator a chance to pass

In the original 70% training split, the real holdout supplied 592 low-variety and 211 high-variety donors. Its 90% interval half-width of 0.115 bits made a ±0.10-bit equivalence decision impossible. The revised design trains on one fifth and evaluates on the other four fifths. Every donor serves as a holdout four times per five-fit partition. The first fit has 1,578 low and 562 high test donors, with half-width 0.072 bits. The four-fifths training sensitivity uses the complementary allocation on the same donor partitions. Fold-level tests use only their own held-out observations. [Original intervals](results/profile_contrasts.csv) · [Training-size sensitivity](results/validation_training_sensitivity.csv)

### 4. Measure sensitivity to the donor split

One hundred stratified partitions give 500 evaluations per model. The Dirichlet–multinomial met the 0.10-bit equivalence criterion in 63, fell outside it in 111 and was inconclusive in 326. Its 2.5th and 97.5th percentiles of signed error were −0.302 and +0.221 bits. The pooled donor baseline was outside tolerance on every fit. Because fits reuse donors, these frequencies describe sensitivity to the partition of this cohort. The release also records weighted held-out errors for each complete partition. [Fold summary](results/validation_summary.csv) · [Partition results](results/validation_partitions.csv)

### 5. Put the margin in context

The 0.10-bit allowance is 0.112 times the root-mean-square of the two observed group standard deviations, and 36.5% of their 0.274-bit contrast. In effective-diversity units it permits a factor of about 1.072 in the ratio of geometric means. The study also reports 0.05- and 0.20-bit margins. Choosing a substantively acceptable error for a new use still requires domain judgment. [Observed means and standard deviations](results/observed.csv) · [Results at all three margins](results/audit.csv)

### 6. Show all three decisions across discrepancies

The new curves vary the signed discrepancy from −0.30 to +0.30 bits in 0.005-bit increments and include the exact half-loss and complete-loss values. At 2,800 balanced participants and a 0.10-bit margin, 1,134 of 4,000 panels flagged half loss, 11 declared equivalence and 2,855 were inconclusive. At the positive boundary, 207 declared equivalence and 190 flagged a discrepancy. The corresponding counts at the negative boundary were 190 and 207. The same simulated real panel is reused across candidate values. [Operating curves](results/operating_curve.csv)

### 7. Add another exposure and a multivariate outcome

The archived mean Shannon difference was 0.154 bits for daily versus no whole-grain consumption (1,141 versus 810 donors, 95% CI 0.072–0.235). These groups shared 448 donors with the plant-variety analysis. Whole-grain frequency explained 0.457% of the variation in Hellinger-transformed complete count profiles. Plant variety explained 0.279%. Within-group dispersions also differed. An additional held-out comparison estimated each dietary contrast along a full-profile direction chosen only from training donors. All four diet-conditional generators reproduce their own fitted mean composition along that direction. The pooled donor model erases the difference. Both dietary analyses use the same volunteer archive. [Whole-grain and plant groups](results/exposure_shannon.csv) · [Hellinger results](results/exposure_hellinger.csv) · [Held-out comparisons](results/exposure_validation.csv)

### 8. Compare a classifier with the dietary audit

A classifier learned to recognize generated profiles from within-sample richness and ranked feature abundances. Its training and test sets draw on disjoint banks of generator donors and disjoint sets of real holdouts. Diet-group counts match across classes. In one evaluation, it labeled 634 of 802 real or donor-multinomial profiles correctly. Against the Dirichlet–multinomial it scored 793 of 802. Its accuracy for the pooled donor baseline was 403 of 802, despite that model's complete loss of the dietary contrast. The real–real control scored 404 of 802. The release gives both test directions, exact within-diet label tests, multiplicity correction and interval estimates. A chance-level result is specific to this classifier and its rank features. [Classifier results](results/discriminator.csv)

### Arithmetic, source records and presentation

- At the original diet allocation and a total of 2,800, v1 counted 2,652 equivalence decisions in 4,000 panels. The reviewer's normal simulation counted 2,737. Two fresh seeds totaling 100,000 empirical panels gave 67.418% with 736 high-variety recruits. The central 95% predictive range for another 4,000-panel count was 2,638–2,755, which covers both earlier counts. Recruiting 735 instead gave 67.358%. The check supports ordinary Monte Carlo variation as a sufficient explanation for the original difference. [Empirical and normal checks](results/observed_mix_summary.csv) · [Paired rounding comparison](results/observed_mix_rounding.csv)
- Differences and interval bounds use unrounded values. The abstract connects the sample-size calculation to the held-out audits. The paper includes a limitations section, a conclusion and a proof that mixing each group's profiles with the overall pool multiplies its mean contrast by 1 − q.
- The version tag identifies the code and tables used for this preprint. To obtain its commit hash in a clone, run `git rev-list -n 1 preprint-v2.0`. The references identify the versioned methods papers and the original study records. [Xu et al., v2](https://arxiv.org/abs/2510.25507v2) · [Awaya et al., v5](https://arxiv.org/abs/2508.03059v5) · [American Gut source files](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/) · [Collated diversity measurements](https://doi.org/10.6084/m9.figshare.6137312.v1)
- Vedant Thaker lists his affiliation as independent researcher and reports no external funding and no competing interests. The study reuses public American Gut observations. The repository distributes aggregate results and code to rebuild donor-level inputs locally. The paper and README identify the author's role and the assistance used in preparing the work.
