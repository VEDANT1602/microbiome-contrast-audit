# Planning equivalence audits for synthetic microbiome data: two dietary contrasts in American Gut

Vedant Thaker

Independent researcher

## Abstract

A synthetic stool profile can look plausible even when the diet label attached to it carries no information. I asked how much real data an investigator would need to detect that loss, and what a profile-level diagnostic would add. Among 2,676 American Gut participants with contrasting weekly plant intakes, the high-variety group averaged 0.274 more bits of Shannon diversity (95% interval 0.198 to 0.351). I resampled these donors to evaluate a tolerance of ±0.10 bits. At 2,800 donors, equally divided between groups, all 4,000 panels detected complete erasure of the association. Only 1,134 of 4,000 detected a loss of half the association. I then fitted a Dirichlet–multinomial generator and tested it on 2,140 held-out donors. It underestimated the two group means by 0.791 and 0.853 bits. Most of those errors canceled in the contrast, leaving an error of −0.062 bits (90% interval −0.134 to 0.011), too uncertain to establish equivalence. On separate donor banks, a classifier correctly labeled 793 of 802 real or Dirichlet–multinomial profiles. When pooled resampling erased the association, it labeled only 403 of 802 correctly. A second diet measure, whole-grain frequency, also yielded an inconclusive equivalence test for the fitted generator. Reporting the group means, their contrast and the audit’s power reveals failures that any one of these checks can miss.

## Which result would a synthetic study need to recover?

McDonald and colleagues reported that gut microbial diversity varied with the number of different plants participants said they ate [3]. A lab using synthetic data to study that finding needs to know whether high- and low-variety groups still differ, by how much, and how precisely a sample of real participants can settle the comparison.

Xu, Wei and Ma used relative density ratios to locate discrepancies between real and generated American Gut profiles [1]. Awaya, Xu and Ma developed a tree-based approach to estimating density ratios and their uncertainty [2]. Sankaran and colleagues discuss how the choice of a downstream analysis shapes the assessment of microbiome simulations [7]. Here I specify a result a researcher might draw from those profiles, then quantify how far that result can move before a validation study notices. The distribution-level comparator in this study is a held-out classifier. All fitted-generator results below come from models trained for this study.

<!-- pagebreak -->

## Two diet questions in the same cohort

The fixed American Gut archive contains 9,511 stool samples, one per donor, each rarefied to 1,250 reads [3, 4]. For plant variety I combined the literal responses “Less than 5” and “6 to 10” and compared them with “More than 30.” The survey has no separate response for exactly five. I excluded 3,368 intermediate and 3,467 unspecified responses. For whole-grain consumption I compared “Daily” with “Never,” excluding the other 7,560 responses. Four hundred forty-eight people contributed to both comparisons. Eligibility included all ages, which differs from the original paper’s restricted healthy-adult analysis.

Shannon diversity in bits is the sum of −p log₂(p) over microbial features with positive relative abundance p. The descriptive contrasts and planning simulations use the archive’s mean of ten rarefactions. I recomputed diversity from the one archived count profile per person for the fitted-model tests, so that real and generated profiles have the same read depth [4, 5].

| Exposure and groups | Donors, low / high | Low mean | High mean | High − low (95% CI) |
|---|---:|---:|---:|---|
| Weekly plant variety | 1,973 / 703 | 4.729 | 5.004 | 0.274 (0.198, 0.351) |
| Whole grains, never / daily | 810 / 1,141 | 4.875 | 5.029 | 0.154 (0.072, 0.235) |

Table 1. Ten-rarefaction Shannon diversity, in bits. Intervals use separate group variances (Welch). All differences and intervals in this paper were calculated before rounding.

The primary plant gap was 0.277 bits for US collections (1,512 low, 511 high) and 0.229 bits for UK collections (304 low, 150 high). Comparing the extreme response groups limits the target population. No estimate here describes the change a person could expect after changing their diet.

## What counts as close enough?

I defined error as the generated high-minus-low contrast minus the corresponding real contrast. A negative error means the generator gives a smaller contrast. I used a working tolerance of 0.10 bits in either direction. That is 0.112 times the root-mean-square within-group standard deviation, or 36.5% of the observed plant contrast. On the effective-diversity scale, 0.10 bits corresponds to a factor of 2 raised to 0.10, about 1.072, in the ratio of geometric group means.

These translations make the cost of the choice visible. An investigator who wants to preserve all but 10% of the observed gap would need a much tighter margin. The study has no independently elicited threshold for a biologically meaningful difference. I therefore give results at 0.05 and 0.20 bits as well.

<!-- pagebreak -->

## Detecting partial loss requires more donors

For each allocation I drew 4,000 panels with replacement from the observed group-specific distributions. Each panel supplied a two-sided 90% Welch interval for the real contrast. Subtracting its endpoints, in reverse order, from a fixed generated contrast gives an interval for error. An interval strictly inside the tolerance establishes equivalence by two one-sided tests at level 0.05 [6]. An interval wholly below or above the band flags an error outside tolerance. All remaining results are inconclusive.

![Probability of each audit decision across signed discrepancies for balanced panels of 700 and 2,800 donors](results/operating_curve.png)

Figure 1. Decision rates at a tolerance of ±0.10 bits. The square marks loss of half the plant gap and the circle marks complete erasure. Points along a curve reuse panels. They trace the effect of changing the true discrepancy under a fixed empirical population.

With 2,800 donors equally divided, reducing the plant gap by half produced an error of −0.137 bits, only 0.037 beyond the lower limit. The audit flagged it in 1,134 of 4,000 panels (28.4%), declared equivalence in 11 and was inconclusive in 2,855. Complete erasure was much easier to detect. At just 700 donors, 3,318 of 4,000 panels flagged erasure, compared with 505 of 4,000 for a half-sized loss. At 2,800 donors all 4,000 flagged erasure.

At exactly −0.10 bits, 190 of 4,000 panels declared equivalence and 207 flagged an outside error. At +0.10 bits the counts reversed. At each boundary 3,603 panels were inconclusive. A study designed around spectacular failures can therefore give little guidance about a generator that attenuates a real association by half.

<!-- pagebreak -->

## Planning a validation sample in the units of the study

For an exactly matching generator, equivalence requires the estimated error and its interval to fit inside the margin. Under a normal approximation with known group variances, the probability of this event is 2Φ(m/SE − z) − 1 when m/SE exceeds z, and zero otherwise. Here m is the margin and z is the one-sided critical value. At level 0.05 and target power 0.80, the required margin is about 1.645 + 1.282 standard errors wide. This is the usual equivalence-power calculation [6].

For equal groups, let s be the square root of the mean of the two group variances and write d = m/s. The total sample size is approximately 4[(1.645 + 1.282)/d]². With the observed standard deviations (0.913 and 0.876 bits), this gives 2,743.54 donors, or 1,372 in each group after rounding up. In 4,000 balanced empirical panels of size 2,800, equivalence was confirmed 3,243 times (81.1%). Narrowing the margin to 0.05 bits yielded only 1,397 confirmations in 4,000 panels even at 5,600 donors. Widening it to 0.20 bits yielded 3,281 in 4,000 at 700 donors.

| What the study must establish | Error control | Power target | Planned total |
|---|---|---|---:|
| One matching contrast, balanced | 0.05 | 80% | 2,744 |
| One matching contrast, observed allocation | 0.05 | 80% | 3,472 |
| All five matching contrasts in one claim | 0.05 per test | ≥80% jointly | 4,384 |
| Five separately reportable claims | 0.01 per test | 80% each | 4,172 |
| Five separately reportable claims | 0.01 per test | ≥80% jointly | 6,148 |

Table 2. Normal-approximation examples at ±0.10 bits. The five-contrast examples assume equal margins and variances across contrasts and balanced groups. The planning calculator accepts other group SDs, margins and allocations.

For a single claim that all five contrasts meet tolerance, every component must pass. Testing each at level 0.05 controls the error rate of that joint claim. If each positive conclusion can be reported separately, the calculator uses Bonferroni’s 0.05/5. To target at least 80% probability that all five pass, it asks for at least 96% power on each test by the union bound, without assuming independent outcomes. Both the variance assumptions and the expectation of exact agreement belong in a prospective sample-size justification.

<!-- pagebreak -->

## An audit of a fitted count generator

I fitted one Dirichlet–multinomial distribution per diet group. Its center is the training group’s mean relative abundance vector across 27,248 microbial features. Its concentration is estimated by matching the frequency of two reads sharing a feature within the same donor and across different donors. To generate a stool profile, the model draws a composition for one person and samples 1,250 reads from it. This uses a well-established family of microbial count models [8]. The model can vary counts between people while using only one dispersion parameter per group.

The first edition’s 70/30 plant split left 592 low- and 211 high-variety donors for testing. Its 90% interval had a half-width of 0.115 bits. Even a fitted contrast exactly at the center could never be declared equivalent within 0.10. I changed the allocation. The designated first fit trained on 395 low and 141 high donors and reserved 1,578 low and 562 high donors for validation. Its half-width was 0.072 bits. The held-out means were 4.730 and 5.018 bits, a difference of 0.288.

| Generator fitted on training donors | Low mean | High mean | Contrast error (90% CI), bits |
|---|---:|---:|---|
| Resample within diet | 4.723 | 4.942 | −0.068 (−0.141, 0.004) |
| Resample pooled donors | 4.781 | 4.781 | −0.288 (−0.360, −0.215) |
| Multinomial within a donor | 4.657 | 4.868 | −0.077 (−0.149, −0.004) |
| Multinomial at group mean | 7.205 | 7.220 | −0.273 (−0.345, −0.200) |
| Fitted Dirichlet–multinomial | 3.939 | 4.165 | −0.062 (−0.134, 0.011) |

Table 3. Plant variety. Each row conditions on one trained model. Generated means are expectations over new profiles. Welch intervals quantify uncertainty from the held-out real donors.

The fitted count generator underestimated diversity in both plant groups. The difference between its means, 0.226 bits, came closer to the observed contrast because errors of −0.791 and −0.853 bits largely canceled. The interval still admits a loss greater than 0.10 bits. The pooled donor and group-mean multinomial controls were outside tolerance. For whole grains, training on 162 never and 229 daily consumers left 648 and 912 for validation. The held-out contrast was 0.177 bits and the fitted Dirichlet–multinomial predicted 0.083. Its error of −0.094 bits (90% interval −0.171 to −0.018) also left equivalence unresolved.

<!-- pagebreak -->

## How much does the donor split matter?

I independently repartitioned the plant cohort 100 times within diet group. Each partition comprised five parts. In turn I fitted each model on one part and validated on the other four, so every donor entered validation four times per partition. Training on one fifth reserved enough donors to make an equivalence decision possible. Holding out the conventional one fifth answers a different question about a more extensively trained generator with a smaller validation panel.

| Generator | Median error [2.5%, 97.5%], bits | Equivalent | Outside | Inconclusive |
|---|---|---:|---:|---:|
| Resample within diet | +0.002 [−0.194, +0.188] | 106 | 37 | 357 |
| Resample pooled donors | −0.274 [−0.313, −0.236] | 0 | 500 | 0 |
| Multinomial within a donor | −0.008 [−0.201, +0.175] | 108 | 40 | 352 |
| Multinomial at group mean | −0.222 [−0.401, −0.083] | 2 | 375 | 123 |
| Fitted Dirichlet–multinomial | −0.042 [−0.302, +0.221] | 63 | 111 | 326 |

Table 4. Empirical percentiles of the 500 fit-specific errors and decisions across those fits at ±0.10 bits. Overlapping held-out panels preclude an independent-trial interpretation of the counts.

For the Dirichlet–multinomial, changing the training donors was enough to obtain each of the three decisions. Within each partition I also averaged errors over its five fits, weighting each group by its held-out counts. Across 100 such partition averages, the median contrast error was −0.038 bits and the central 95% ranged from −0.040 to −0.033. This narrower range measures how much the partition average changes when the same donors are rearranged. It cannot predict the sampling variability of the method in a new population.

To separate the size of the training set from the choice of mechanism, I reversed the training and validation sets on the five parts of the first partition. With about 20% for fitting, average errors in the two group means were −0.786 and −0.825 bits. With about 80% for fitting they were −0.784 and −0.818. Adding training donors changed the average contrast error from −0.039 to −0.034 bits. The absolute diversity error persisted at both sizes.

The standard error of the real ten-rarefaction plant contrast using all donors is about 0.039 bits. Reusing those donors for training and validation creates dependence among fitted errors. Applying 0.039 directly to the average error would omit that dependence and the uncertainty in retraining the generator.

<!-- pagebreak -->

## What profile-level checks catch

On the same five mechanisms, I trained a classifier to distinguish real from generated profiles using log-transformed richness and five ranked abundance summaries. These measure the fractions of reads held by its 1, 5, 10, 25 and 50 most abundant features. The logistic classifier used each summary and its square, with separate terms by diet group. Because the features are ranked independently within each sample, the classifier has no information about which organisms occupy those ranks. I used disjoint donor banks for detector training and testing, kept diet counts balanced across real/generated labels, and reversed the two banks [9].

| Source of comparison profiles | Correct, A → B (of 802) | Correct, B → A (of 804) |
|---|---:|---:|
| Real versus real | 404 | 374 |
| Resample within diet | 381 | 396 |
| Resample pooled donors | 403 | 401 |
| Multinomial within a donor | 634 | 643 |
| Multinomial at group mean | 802 | 803 |
| Fitted Dirichlet–multinomial | 793 | 791 |

Table 5. In each direction the detector learns on one donor bank and is locked before testing on the other. Generators are also fitted separately in each bank. Each test has equal numbers of real and comparison profiles. The reversed tests reuse the two banks.

Pooled resampling removed the plant contrast completely. Its classification counts stayed close to half in both directions. With the Dirichlet–multinomial the classifier could label almost every example correctly, even though its point estimate of the plant contrast fell within tolerance on the designated fit in Table 3. Exact tests permuted labels within diet group. In both directions the classifier distinguished each count model after Holm adjustment across 12 tests. Both pooled-control tests had adjusted p = 1. The classifier and Table 3 use different splits of the same cohort.

## Whole-profile differences between diet groups

I tested the associations in the real count profiles using permutation multivariate analysis of variance on Hellinger distances [10]. Plant variety accounted for 0.279% of the variation among 2,676 profiles (pseudo-F = 7.48). Whole-grain frequency accounted for 0.457% among 1,951 (pseudo-F = 8.95). After adjusting for collection country the partial shares were 0.256% and 0.462%. None of 999 permutations equaled or exceeded the observed statistic for any of these four tests (p = 0.001 each, counting the observed arrangement once). These are per-test p-values. Group dispersions also differed descriptively, so the statistics alone do not isolate a shift in group centers.

For a held-out comparison I projected each donor’s relative-abundance vector onto the unit vector joining the two training group means. On held-out plant donors the projected gap was 0.01495 (95% interval 0.01045 to 0.01945), versus 0.03124 predicted by each group-conditional model. For whole grains the corresponding values were 0.02046 (0.01486 to 0.02606) and 0.03254. All four models preserve their training group centers by construction. Their identical predictions illustrate the limited reach of a single projection.

<!-- pagebreak -->

## Limitations

Both diet questions came from the same self-selected American Gut cohort. Survey response, age and other dietary habits could contribute to the contrasts. The 448 shared donors further limit any replication claim for the second exposure. Country adjustment uses the site of sample collection. It cannot resolve unmeasured confounding or turn either association into a dietary intervention effect.

A fixed 1,250-read library gives a common depth for comparison, but a feature absent at that depth can still be present in a person. The fitted Dirichlet–multinomial allows one dispersion parameter per diet group, has zero mass on features absent from training, and cannot represent all patterns of co-occurrence. Its results apply to this fit and these count controls. A flow model, a mixture, or a generator trained in a different cohort would require its own validation.

The sample-size projections draw people with replacement from observed outcomes. Recruiting 1,400 distinct high-variety donors, as in a balanced 2,800-person study, would exceed the 703 high-variety donors in this archive. A new recruitment population could have different variances or a different association altogether. The calculated sample sizes also assume an effectively known synthetic contrast. A study that estimates this contrast from a small synthetic sample or generalizes across model fits needs to account for those additional sources of uncertainty.

## Conclusion

The audit often missed a controlled loss of half the observed plant association. Even with 2,800 validation donors, the planned audit detected that loss in 28.4% of panels. Reporting both group means showed why the fitted contrast error was only 0.06 bits. The generator underestimated diversity in each group by about 0.8 bits, and subtraction hid most of that error. A validation report can put those results side by side by stating the tolerable loss in the units of the scientific question, showing both group means, and giving the probability of detecting a loss near that tolerance.

## Appendix. Erasing a contrast while preserving the profile distribution

Let G denote diet group, with probabilities w₀ and w₁. Let P₀ and P₁ denote the conditional profile laws and let P = w₀P₀ + w₁P₁. Given G = g, draw a profile from Qg = (1 − q)Pg + qP, where 0 ≤ q ≤ 1 and the group probabilities stay fixed. Then the marginal profile law is P. For every integrable profile summary h, the high-minus-low difference in its expectation under Q is (1 − q) times the difference under P₁ and P₀.

Proof. Averaging Qg over the groups gives (1 − q)P + qP = P. Within group g the expected summary is (1 − q) times the mean of h under Pg plus q times its mean under P. On subtracting the low-group mean from the high-group mean, the common pooled term cancels. At q = 1 the two groups are indistinguishable in expectation for every such summary, while the pooled profile law is preserved exactly.

<!-- pagebreak -->

## Replication files

The release contains executable analysis, machine-readable aggregate results, a sample-size calculator and supplementary methods. The verification script records the SHA-256 fingerprints of all three original input files. The scripts reconstruct participant-level inputs locally. Analysis and numerical tables are pinned to Git commit [685cd145cc3b0aeb5db5ef362846f00ed1d64688](https://github.com/VEDANT1602/microbiome-contrast-audit/commit/685cd145cc3b0aeb5db5ef362846f00ed1d64688). The paper and code are archived together under release [preprint-v2.0](https://github.com/VEDANT1602/microbiome-contrast-audit/releases/tag/preprint-v2.0). The repository is at [github.com/VEDANT1602/microbiome-contrast-audit](https://github.com/VEDANT1602/microbiome-contrast-audit).

Independent numerical checks used the ten rarefactions from a separate archive file, the opposite orientation of the count matrix, and a second identity for expected entropy. For the designated plant fit, simulation checked the analytical expectations against 8,192 profiles per group per model. For the planning calculations I reran the observed-allocation case with a different random number generator, and checked the corresponding Gaussian case by numerical integration over the group variances.

The original observed-allocation result was 2,652 confirmations in 4,000 panels of size 2,800 (2,064 low, 736 high). An independent 100,000-panel empirical run gave 67,418 confirmations, or 67.42% (95% Monte Carlo interval 67.13% to 67.71%). The plug-in 95% prediction range for a fresh set of 4,000 runs was 2,638 to 2,755. A Gaussian simulation using the empirical standard deviations gave 67,584 of 100,000, and moving one recruit from high to low changed the empirical rate by 0.06 percentage points. Both independent 4,000-panel counts, 2,652 and 2,737, fall within the predictive range. Ordinary simulation variation suffices to explain the discrepancy. These intervals quantify randomness in the numerical experiment.

## Declarations

Vedant Thaker is an independent researcher. This study received no external funding. The author declares no competing interests.

This secondary analysis used publicly released American Gut study files. The author enrolled no participants and made no contact with donors. The original investigators describe recruitment and consent [3]. The replication repository distributes aggregate results and code.

## Author contributions

Vedant Thaker is the sole author. He chose the research direction, directed the project and specified the scientific and editorial checks. Following his instructions and under his ongoing supervision, OpenAI Codex wrote and ran the analysis code. He also used Codex to develop the audit design, interpret its outputs, and draft and revise the manuscript.

<!-- pagebreak -->

## References

[1] Xu Y, Wei Y, Ma L. Distributional evaluation of generative models via relative density ratio. arXiv preprint, version 2, 2025. [arxiv.org/abs/2510.25507v2](https://arxiv.org/abs/2510.25507v2). [doi.org/10.48550/arXiv.2510.25507](https://doi.org/10.48550/arXiv.2510.25507).

[2] Awaya N, Xu Y, Ma L. Two-sample comparison through additive tree models for density ratios. arXiv preprint, version 5, 2026. [arxiv.org/abs/2508.03059v5](https://arxiv.org/abs/2508.03059v5).

[3] McDonald D, Hyde E, Debelius JW, et al. American Gut: an open platform for citizen science microbiome research. mSystems. 2018, 3(3), e00031-18. [doi.org/10.1128/mSystems.00031-18](https://doi.org/10.1128/mSystems.00031-18).

[4] American Gut Project. Manuscript package, one fecal sample per participant at 1,250 reads. [ftp.microbio.me/AmericanGut/manuscript-package/1250/](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/). [Archive documentation](https://ftp.microbio.me/AmericanGut/manuscript-package/readme.txt).

[5] McDonald D, Robbins-Pianka A, Mann AE, et al. American Gut collated alpha diversities. Figshare, version 1, 2018. [doi.org/10.6084/m9.figshare.6137312.v1](https://doi.org/10.6084/m9.figshare.6137312.v1).

[6] Lakens D. Equivalence tests: a practical primer for t tests, correlations, and meta-analyses. Social Psychological and Personality Science. 2017, 8(4), 355–362. [doi.org/10.1177/1948550617697177](https://doi.org/10.1177/1948550617697177).

[7] Sankaran K, Kodikara S, Li JJ, Lê Cao K-A. Semisynthetic simulation for microbiome data analysis. Briefings in Bioinformatics. 2025, 26(1), bbaf051. [doi.org/10.1093/bib/bbaf051](https://doi.org/10.1093/bib/bbaf051).

[8] Holmes I, Harris K, Quince C. Dirichlet multinomial mixtures: generative models for microbial metagenomics. PLoS ONE. 2012, 7(2), e30126. [doi.org/10.1371/journal.pone.0030126](https://doi.org/10.1371/journal.pone.0030126).

[9] Lopez-Paz D, Oquab M. Revisiting classifier two-sample tests. ICLR, 2017. [arxiv.org/abs/1610.06545](https://arxiv.org/abs/1610.06545).

[10] Anderson MJ. A new method for non-parametric multivariate analysis of variance. Austral Ecology. 2001, 26(1), 32–46. [doi.org/10.1111/j.1442-9993.2001.01070.pp.x](https://doi.org/10.1111/j.1442-9993.2001.01070.pp.x).
