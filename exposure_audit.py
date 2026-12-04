"""Dietary contrasts in archived Shannon diversity and in complete numeric compositions."""

import argparse
import csv
import io
from pathlib import Path

import numpy as np
from scipy.stats import ttest_ind

from fetch_data import GROUP, ROOT, SOURCE, country_group, load_source, write_atomic
from profile_audit import BIOM_NAME, GROUPS, READS, entropy_terms, expected_terms, load_profiles
from profile_validation import SEED as FOLD_SEED, evaluate_fold, stratified_folds


EXPOSURES = (
    ("plant_variety", "types_of_plants", GROUP),
    ("whole_grain_frequency", "whole_grain_frequency", {"Never": "low", "Daily": "high"}),
)
PERMUTATIONS = 999
SEED = 260413


def csv_output(path, rows):
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.9f}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()})
    write_atomic(path, stream.getvalue().encode("utf8"))


def read_cohorts(raw, ids):
    location = {sample: i for i, sample in enumerate(ids)}
    cohorts = {name: [] for name, _, _ in EXPOSURES}
    seen, donors = set(), set()
    stream = io.TextIOWrapper(io.BytesIO(raw), encoding="utf8", newline="")
    for row in csv.DictReader(stream, delimiter="\t"):
        sample, donor = row["#SampleID"], row["host_subject_id"]
        if sample in seen or donor in donors or row["body_site"] != "UBERON:feces" or row["host_taxid"] != "9606":
            raise ValueError("Expected one stool sample per distinct human donor.")
        seen.add(sample)
        donors.add(donor)
        for name, field, labels in EXPOSURES:
            if row[field] in labels:
                cohorts[name].append((location[sample], labels[row[field]], country_group(row["country"]),
                                      float(row["shannon_1250"])))
    if seen != location.keys() or len(donors) != 9511:
        raise ValueError("Metadata and BIOM participants differ.")
    return cohorts


def score_group(matrix, labels, strata, rng, permutations):
    # Euclidean distance after square-rooting relative abundance is proportional
    # to Hellinger distance. Partial regression sums of squares are therefore
    # identical to a distance-based PERMANOVA with the same design.
    n = len(labels)
    strata_rows = [np.flatnonzero(strata == s) for s in np.unique(strata)]
    fractions = np.empty(n)
    ss_residual = float(n)  # every row has squared norm one
    for idx in strata_rows:
        fractions[idx] = labels[idx].mean()
        center = np.asarray(matrix[idx].sum(axis=0)).ravel()
        ss_residual -= center @ center / len(idx)
    residual = labels - fractions
    norm_sq = residual @ residual
    if norm_sq <= 0:
        raise ValueError("No within-stratum contrast.")
    sums = matrix.T @ residual
    ss_group = sums @ sums / norm_sq
    # The observed high count within each stratum stays fixed in every draw.
    extremes = 0
    for start in range(0, permutations, 32):
        width = min(32, permutations - start)
        perm = np.empty((n, width))
        for j in range(width):
            for idx in strata_rows:
                perm[idx, j] = rng.permutation(labels[idx]) - fractions[idx]
        projected = matrix.T @ perm
        values = np.einsum("ij,ij->j", projected, projected) / norm_sq
        extremes += np.count_nonzero(values >= ss_group)
    df = n - len(strata_rows) - 1
    return dict(strata=len(strata_rows), numerator_df=1, denominator_df=df,
                partial_r2=ss_group / ss_residual, pseudo_f=ss_group / ((ss_residual - ss_group) / df),
                permutations=permutations, permutations_at_or_above=extremes,
                permutation_p=(1 + extremes) / (1 + permutations))


def calculate(raw, ids, profiles, permutations):
    cohorts = read_cohorts(raw, ids)
    overlap = len(set(r[0] for r in cohorts["plant_variety"]) & set(r[0] for r in cohorts["whole_grain_frequency"]))
    summary, perma, validation = [], [], []
    terms = entropy_terms()
    donor_terms = expected_terms(np.arange(READS+1) / READS, terms)
    shannon = np.add.reduceat(terms[profiles.data], profiles.indptr[:-1])
    donor_shannon = np.add.reduceat(donor_terms[profiles.data], profiles.indptr[:-1])
    for j, (exposure, _, _) in enumerate(EXPOSURES):
        rows = cohorts[exposure]
        indexes = np.array([r[0] for r in rows])
        g = np.array([r[1] == "high" for r in rows])
        country = np.array([r[2] for r in rows])
        h = np.array([r[3] for r in rows])
        if not np.isfinite(h).all():
            raise ValueError("Missing archived Shannon in the selected cohort.")
        high, low = h[g], h[~g]
        ci = ttest_ind(high, low, equal_var=False).confidence_interval(.95)
        summary.append(dict(exposure=exposure, selected=len(h), excluded=9511-len(h), n_low=len(low),
                            n_high=len(high), participants_in_both_cohorts=overlap, low_mean_bits=low.mean(),
                            high_mean_bits=high.mean(), difference_bits=high.mean()-low.mean(),
                            welch_lower95_bits=ci.low, welch_upper95_bits=ci.high))
        matrix = profiles[indexes].astype(float)
        matrix.data = np.sqrt(matrix.data / READS)
        # Mean over distinct within-group pairs of Hellinger distance squared.
        # Unit-length rows let us recover it from the centroid and the donor count.
        for label, mask in (("low", ~g), ("high", g)):
            n = np.count_nonzero(mask)
            center = np.asarray(matrix[mask].mean(axis=0)).ravel()
            summary[-1][label + "_within_pair_mean_hellinger_sq"] = n * (1.-center @ center) / (n-1)
        for k, (name, strata) in enumerate((("unadjusted", np.zeros(len(g))), ("collection_country", country))):
            rng = np.random.Generator(np.random.Philox([SEED, j, k]))
            perma.append(dict(exposure=exposure, adjustment=name, n=len(g),
                              **score_group(matrix, g, strata, rng, permutations)))
        selected = {label: sorted((ids[i], i, archived) for i, name, _, archived in rows if name == label)
                    for label in GROUPS}
        fold = stratified_folds(selected, FOLD_SEED)[0]
        controls, _ = evaluate_fold(profiles, shannon, donor_shannon, terms, donor_terms, fold, 0, 0, False)
        fit_means = [np.asarray(profiles[fold[label][0]].mean(axis=0)).ravel()/READS for label in GROUPS]
        direction = fit_means[1] - fit_means[0]
        strength = np.linalg.norm(direction)
        direction /= strength
        # Fix a direction using only training donors. Each held-out donor has
        # one score. The 95% interval concerns differences in these scores.
        low, high = [profiles[fold[label][1]] @ direction / READS for label in GROUPS]
        ci = ttest_ind(high, low, equal_var=False).confidence_interval(.95)
        real_score = high.mean() - low.mean()
        for row in controls:
            # Four conditional generators retain their training group's exact
            # mean composition; the pooled donor returns the same center to both.
            predicted = 0. if row["model"] == "pooled_donor" else strength
            validation.append(dict(exposure=exposure, **{k:v for k,v in row.items() if k not in
                ("repeat", "fold", "concentration_low", "concentration_high")},
                heldout_projection=real_score, heldout_projection_lower95=ci.low,
                heldout_projection_upper95=ci.high, generated_projection=predicted))
    return summary, perma, validation


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--permutations", type=int, default=PERMUTATIONS)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("At least one permutation is required.")
    src = args.source_dir
    raw = load_source(src / SOURCE.rsplit("/", 1)[1] if src else None)
    ids, profiles = load_profiles(src / BIOM_NAME if src else None)
    summary, perma, validation = calculate(raw, ids, profiles, args.permutations)
    args.output_dir.mkdir(exist_ok=True, parents=True)
    csv_output(args.output_dir / "exposure_shannon.csv", summary)
    csv_output(args.output_dir / "exposure_hellinger.csv", perma)
    csv_output(args.output_dir / "exposure_validation.csv", validation)
    print(f"{len(summary)} dietary contrasts and {len(perma)} complete-profile comparisons.")


if __name__ == "__main__":
    main()
