# Detecting loss and confirming equivalence in an American Gut synthetic-data audit

Vedant Thaker

## Abstract

How many real participants does a lab need to judge whether a synthetic cohort preserves a dietary association? In the American Gut Project, mean gut microbial Shannon diversity differed by 0.274 bits between 703 participants reporting high weekly plant variety and 1,973 reporting low variety (95% confidence interval 0.198 to 0.351). I treated the two observed distributions as a population for planning repeated audits. With 700 participants split equally and a tolerance of 0.10 bits, 3,318 of 4,000 audits detected an erased contrast. At the same budget, zero of 4,000 established equivalence for a synthetic contrast that matched exactly. At 2,800 participants, 3,243 of 4,000 established equivalence. In a separate held-out test, a count model that pooled profiles within each diet group overestimated mean diversity by 2.55 and 2.37 bits, while its error in the difference between groups was −0.175 bits. The amount of real data needed depends on what the audit must establish and how much error the analysis can tolerate.

## Which conclusion should a generator preserve?

An investigator using a synthetic cohort to study diet needs an answer in the units of the analysis. If two diet groups differ in microbial diversity in the observed cohort, how much of that difference survives in the synthetic one? And if the estimated difference looks about right, how much real evidence supports that judgment?

Xu, Wei and Ma compared 2,611 American Gut test profiles with as many profiles from a flow-based generator. Common diversity plots looked similar. Their relative-density-ratio analysis nevertheless found that the generator put much of its mass in regions sparsely represented among observed profiles [1]. Awaya, Xu and Ma also developed a tree-based estimate that quantifies uncertainty in the density ratio [2]. Those methods ask where two distributions differ. Here the object of inference is a single difference of means. Its error has a direction, units, and a tolerance that the investigator can set before looking at a candidate generator.

McDonald and colleagues reported an association between the variety of plants people ate and the diversity of their gut microbiomes [3]. I use their archived observations to ask when a study can detect the loss of this association and when it can affirm that a specified synthetic contrast agrees closely enough. This is an outcome-specific evaluation in the sense of Sankaran and colleagues [7]. The study concerns an association among volunteers; estimating a dietary intervention effect would require a different study design.

<!-- pagebreak -->

## The participants and the contrast

The 2018 manuscript archive includes one stool sample per participant at a sequencing depth of 1,250 reads [4]. All 9,511 sample and donor identifiers in that file were distinct. The low-variety group combines the two literal survey responses “Less than 5” and “6 to 10”; the high-variety group selected “More than 30.” The archive gives no separate category for exactly five. I excluded 3,368 middle-category responses and 3,467 unspecified responses. All 2,676 remaining records had both diversity measures. This includes eligible respondents across ages. The original study's restricted healthy-adult cohort was a different analysis population.

Shannon diversity measures both the number of observed microbial features and how evenly their counts are distributed. With base-two logarithms, it equals minus the sum of p log₂(p) across features of positive relative abundance p. The primary outcome is the authors' mean Shannon diversity over ten rarefactions to 1,250 reads [3, 5]. I subtract the low-group mean from the high-group mean. A Welch interval allows the two groups to have different variances.

| Source population and measure | Low / high, n | Low mean | High mean | Difference (95% CI) |
|---|---:|---:|---:|---|
| All, Shannon (bits) | 1,973 / 703 | 4.729 | 5.004 | 0.274 (0.198, 0.351) |
| US collection, Shannon (bits) | 1,512 / 511 | 4.674 | 4.951 | 0.277 (0.190, 0.363) |
| UK collection, Shannon (bits) | 304 / 150 | 4.965 | 5.194 | 0.229 (0.048, 0.410) |
| All, Faith's phylogenetic diversity | 1,973 / 703 | 12.684 | 14.064 | 1.379 (1.080, 1.679) |

Table 1. Country refers to sample collection. Faith's measure sums phylogenetic branch lengths and uses a different scale. Each interval is for its own contrast.

The association had the same sign in the US and UK collection subsets. The wider UK interval spans values near zero as well as the overall estimate. A second diversity measure also gave a positive contrast. Neither check controls for age, diet reporting, or other characteristics that can differ between people choosing the two survey responses.

## A control that preserves every profile

Imagine drawing a diet label at its observed frequency, then drawing a profile from that diet group. With probability q, replace this second draw with a profile from the pooled cohort. Averaging over diet groups gives the original profile distribution for every q. But the difference between the conditional means is multiplied by (1 − q), because the pooled contribution is identical in both groups. An analysis of pooled profiles alone therefore cannot separate these mechanisms, even with unlimited generated samples.

The audit tests three resulting synthetic contrasts: the observed difference, half of it, and zero. These are known reference values for evaluating the audit procedure. The fitted count models later in the paper face a separate held-out test.

<!-- pagebreak -->

## How much real data can settle the comparison?

For each design, I drew 4,000 audit panels with replacement from the empirical distributions of high- and low-variety participants. Each panel produced a 90% Welch interval for the real contrast. Subtracting that interval from a fixed synthetic contrast gives an interval for the discrepancy. I called the two contrasts equivalent when the entire interval lay inside ±0.10 bits, following the two one-sided tests approach [6], and flagged a discrepancy when it lay wholly beyond either limit. All other panels were inconclusive. Because effective diversity is 2 raised to the Shannon index in bits, a 0.10-bit error changes the ratio of group geometric means on that scale by a factor of about 1.072. The margin is illustrative.

![Audit decision rates](results/validation.png)

Figure 1. Each point represents 4,000 panels. The left panel counts declarations of equivalence when the synthetic contrast matches exactly. The right counts detections when the synthetic contrast is zero. The dotted line marks 80% of panels. The original mix allocates 703 of every 2,676 participants to the high group, up to integer rounding.

| Total real participants | Confirm exact match, equal groups | Detect erasure, equal groups | Confirm exact match, original mix |
|---|---:|---:|---:|
| 400 | 0 | 2,462 | 0 |
| 700 | 0 | 3,318 | 0 |
| 1,400 | 1,365 | 3,897 | 667 |
| 2,800 | 3,243 | 4,000 | 2,652 |
| 5,600 | 3,955 | 4,000 | 3,871 |

Table 2. Counts out of 4,000 panels in each cell. Each row gives the total budget across both diet groups. Counts for all eight budgets and three tolerances are in the replication files.

At 700 participants, equal allocation leaves 350 per group. Using the observed group variances, a typical 90% interval at that budget extends about 0.11 bits on either side of the estimate. That already exceeds the entire allowance on one side. At 2,800 participants the corresponding half-width is about 0.056 bits. Both numbers concern uncertainty in the real audit panel; drawing more synthetic records cannot narrow it.

<!-- pagebreak -->

## What happens to the group means in generated profiles?

To check the audit on profiles a fitted model actually produces, I used the archive's sparse table of 27,248 microbial features. Each specimen has one rarefaction of 1,250 reads. Its Shannon value need not equal the archived ten-rarefaction mean used in Table 1. Recomputing Shannon from the single count vectors gave full-cohort group means of 4.729 and 5.003 bits. I split participants within each group, fitting on 1,381 low- and 492 high-variety donors and holding out the remaining 592 and 211.

Two empirical references draw one complete training profile, either within the requested diet group or from all 1,873 training donors. Two multinomial models generate fresh count vectors. The donor model first selects a donor within the requested group, then draws 1,250 reads using that donor's feature proportions. The group-mean model draws the same number of reads from one vector of feature proportions averaged over the whole training group. Neither model is Xu and colleagues' flow-matching generator.

| Source of count profiles | Low mean | High mean | High − low | Error in contrast (bits) |
|---|---:|---:|---:|---:|
| Real held-out participants | 4.731 | 4.968 | 0.236 | — |
| Resample a donor within group | 4.727 | 5.018 | 0.290 | +0.054 |
| Resample a donor from the pool | 4.804 | 4.804 | 0.000 | −0.236 |
| Multinomial within a donor | 4.661 | 4.941 | 0.280 | +0.043 |
| Multinomial at group mean | 7.280 | 7.341 | 0.062 | −0.175 |

Table 3. Shannon diversity in bits, primary split. Fitted values are exact model expectations, conditional on the training set. Signed error is fitted minus held-out. Rounding precedes display only.

The group-mean model mixed features carried by different people into one population of reads. Its generated profiles were unusually diverse and unusually alike: in the low group, the simulated standard deviation was 0.072 bits versus 0.906 among held-out donors. Subtracting the two elevated means concealed most of the error. The donor-level model retained between-person variation. Its contrast error was 0.043 bits on this split but 0.130 on a second split of the same donors. For the group-mean model that second error was −0.132 bits, with both group means again overestimated by more than two bits.

The primary held-out contrast had a standard error of 0.070 bits. None of the four models established equivalence within 0.10 bits. The 90% error interval for the pooled donor reference (−0.352 to −0.121) fell wholly outside tolerance. For the donor multinomial, the interval (−0.072 to +0.158) allowed both close agreement and meaningful error. All four decisions were inconclusive on the second split.

For a multinomial draw, each feature's marginal count follows a binomial law. Summing its expected contributions to Shannon gives the exact expected diversity without assuming independent feature counts. I checked the expectations by drawing 8,192 profiles per diet group, model and split. The second split checks sensitivity to the partition and shares donors with the first.

<!-- pagebreak -->

## Reading the sample-size result

At 2,800 participants, balanced panels confirmed an exact match in 3,243 of 4,000 runs (81.1%, Monte Carlo 95% Wilson interval 79.8% to 82.3%). Panels with the original group mix confirmed 2,652 of 4,000 (66.3%). The groups had similar standard deviations (0.913 and 0.876 bits), so moving participants to the smaller group bought precision. Balanced enrollment at this budget would require 1,400 distinct high-variety participants in a new cohort. The archive contains only 703. Resampling projects what new enrollment might achieve if the source distributions hold.

Changing the margin changes the answer materially. With equal allocation and a 0.20-bit margin, 3,281 of 4,000 panels confirmed exact agreement at 700 participants. At a 0.05-bit margin, only 1,397 of 4,000 did so even at 5,600. Partial attenuation was harder to detect than complete erasure: at 2,800 and a 0.10-bit margin, 1,134 of 4,000 balanced panels flagged a halved contrast as outside tolerance. Its true discrepancy in the resampling population was 0.137 bits, just 0.037 beyond the limit.

A normal approximation provides a check on the scale of the result. With equally sized groups and total enrollment N, the variance of the estimated contrast is approximately 2 times the sum of the group variances divided by N. For an exactly matched contrast to pass the equivalence rule about 80% of the time, the 0.10-bit margin must span approximately 1.645 + 1.282 standard errors. Substituting the observed standard deviations gives about 2,744 participants, close to the 2,800-person design. This is a continuous approximation, not an observed minimum.

A calibration check put the synthetic contrast exactly at the upper equivalence boundary. At 2,800 participants with balanced allocation, 207 of 4,000 panels called that boundary equivalent. With 4,000 simulations, the largest possible Monte Carlo standard error of a decision rate is 0.8 percentage points. This measures simulation noise. Uncertainty about transporting the source distributions to a new cohort remains.

The planning experiment conditions on the observed outcome distributions and a fixed synthetic contrast. A deployment study would also need to account for generator training variation, selective survey response, recruitment and any dependence among participants. The two training groups have different sizes. The fitted-model comparison therefore does not isolate the effect of training size. A density diagnostic can pick up shifts outside this diet contrast. For the dietary analysis itself, Table 3 shows why it is worth reporting both group means alongside the uncertainty in their difference.

<!-- pagebreak -->

## Data and code

The [replication repository](https://github.com/VEDANT1602/microbiome-contrast-audit) contains the analysis, aggregate results, source checksums and instructions for rebuilding the tables. The scripts download the original study files and rebuild intermediate participant records locally. The public repository distributes aggregate results.

The independent check reads the separate collated rarefaction file and reconstructs the archived diversity means. It checks count-profile calculations from the opposite orientation of the sparse count matrix, evaluates the multinomial entropy expectations through a second binomial identity, and reruns selected planning scenarios with a different random number generator. The profile analysis uses seeds 20261204 and 20261205. Each seed assigns distinct donors to training and testing within that split.

## Author contributions

Vedant Thaker is the sole author. He chose the research direction, directed the project and specified the scientific and editorial checks. Following his instructions and under his ongoing supervision, OpenAI Codex wrote and ran the analysis code. He also used Codex to develop the audit design, interpret its outputs, and draft and revise the manuscript.

## References

[1] Xu Y, Wei Y, Ma L. Distributional Evaluation of Generative Models via Relative Density Ratio. Preprint, revised 2025. [Manuscript and American Gut results](https://arxiv.org/html/2510.25507v2).

[2] Awaya N, Xu Y, Ma L. Two-sample comparison through additive tree models for density ratios. Preprint, revised 2026. [arXiv:2508.03059v5](https://arxiv.org/abs/2508.03059v5).

[3] McDonald D, Hyde E, Debelius JW, et al. American Gut: an Open Platform for Citizen Science Microbiome Research. mSystems. 2018;3:e00031-18. [Original article](https://doi.org/10.1128/mSystems.00031-18).

[4] American Gut Project. American Gut manuscript file sets. One fecal sample per participant, filtered at 1,250 reads. [Archive documentation](https://ftp.microbio.me/AmericanGut/manuscript-package/readme.txt). [Data directory](https://ftp.microbio.me/AmericanGut/manuscript-package/1250/).

[5] McDonald D and colleagues. American Gut collated alpha diversities. Figshare, version 1, 2018. [Versioned data record](https://doi.org/10.6084/m9.figshare.6137312.v1).

[6] Lakens D. Equivalence Tests: A Practical Primer for t Tests, Correlations, and Meta-Analyses. Social Psychological and Personality Science. 2017;8:355–362. [Original article](https://doi.org/10.1177/1948550617697177).

[7] Kris Sankaran, Saritha Kodikara, Jingyi Jessica Li, Kim-Anh Lê Cao. Semisynthetic simulation for microbiome data analysis. Briefings in Bioinformatics. January 2025 issue, 26(1), bbaf051. [Original article](https://doi.org/10.1093/bib/bbaf051).
