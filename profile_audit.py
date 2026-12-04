"""Compare held-out Shannon diversity with four training-only count-profile models."""

import argparse
import csv
import hashlib
import io
import math
from pathlib import Path
from urllib.request import Request, urlopen

import h5py
import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import binom, t

from analyze import welch
from fetch_data import GROUP, ROOT, SOURCE, load_source, preprocess, write_atomic


BIOM_NAME = "deblur_125nt_no_blooms_rare.biom"
BIOM_URL = SOURCE.rsplit("/", 1)[0] + "/" + BIOM_NAME
BIOM_BYTES = 14_181_198
BIOM_SHA256 = "13bee9e932db740d2f37ac41ef0ecc0fc343445a0dd653743ec46692b87eb1b4"
READS = 1250
SPLITS = (20261204, 20261205)
GROUPS = ("low", "high")
MC_PROFILES = 8192
MODELS = ("group_donor", "pooled_donor", "donor_multinomial", "group_mean_multinomial")


def load_profiles(path):
    if path is None:
        request = Request(BIOM_URL, headers={"User-Agent": "American-Gut-manuscript-reanalysis/1.0"})
        with urlopen(request, timeout=120) as stream:
            raw = stream.read(BIOM_BYTES + 1)
    else:
        raw = path.read_bytes()
    if len(raw) != BIOM_BYTES or hashlib.sha256(raw).hexdigest() != BIOM_SHA256:
        raise ValueError("BIOM content differs from the fixed 2018 American Gut manuscript snapshot.")
    with h5py.File(io.BytesIO(raw), "r") as table:
        n_features, n_samples = map(int, table.attrs["shape"])
        ids = list(table["sample/ids"].asstr()[:])
        sparse = table["sample/matrix"]
        values = sparse["data"][:]
        if not np.all(np.isfinite(values) & (values >= 0) & (values == np.floor(values))):
            raise ValueError("Expected nonnegative integer counts in the sparse count matrix.")
        profiles = csr_matrix((values.astype(np.int64), sparse["indices"][:], sparse["indptr"][:]),
                              shape=(n_samples, n_features))
    if (len(set(ids)) != n_samples or (n_samples, n_features) != (9511, 27248)
            or not profiles.has_canonical_format or not np.all(profiles.sum(axis=1).A1 == READS)):
        raise ValueError("Unexpected sample IDs, feature count, sparse indices or sequencing depth.")
    profiles.eliminate_zeros()
    return ids, profiles


def select(metadata, ids):
    # Run the same donor/site/endpoint checks as the separate diversity-only audit.
    _, flow = preprocess(metadata)
    index = {s: i for i, s in enumerate(ids)}
    selected = {g: [] for g in GROUPS}
    seen = set()
    with io.TextIOWrapper(io.BytesIO(metadata), encoding="utf8", newline="") as text:
        for row in csv.DictReader(text, delimiter="\t"):
            sample = row["#SampleID"]
            seen.add(sample)
            g = GROUP.get(row["types_of_plants"])
            if g and all(math.isfinite(float(row[k])) for k in ("shannon_1250", "faiths_pd_1250")):
                selected[g].append((sample, index[sample], float(row["shannon_1250"])))
    if seen != set(ids) or {g: len(v) for g, v in selected.items()} != flow["groups"]:
        raise ValueError("The profile/metadata ID join or cohort disagrees with the source audit.")
    return {g: sorted(values) for g, values in selected.items()}


def entropy_terms():
    p = np.arange(READS + 1, dtype=float) / READS
    terms = np.zeros_like(p)
    terms[1:] = -p[1:] * np.log2(p[1:])
    return terms


def expected_terms(probabilities, terms):
    """Expected per-feature contribution to Shannon after a multinomial draw.

    Every feature's marginal count is Binomial(1250, p), including when different
    feature counts are dependent. Linearity of expectation permits the sum.
    """
    p, inverse = np.unique(probabilities, return_inverse=True)
    counts = np.arange(READS + 1)
    means = np.zeros(len(p))
    for start in range(0, len(p), 128):
        chunk = p[start:start + 128]
        means[start:start + len(chunk)] = (binom.pmf(counts[:, None], READS, chunk) * terms[:, None]).sum(axis=0)
    return means[inverse].reshape(probabilities.shape)


def split_group(records, seed, group_index):
    # Input sorted by sample ID. Each source donor appears exactly once.
    rng = np.random.default_rng(np.random.SeedSequence([seed, group_index]))
    permutation = rng.permutation(len(records))
    n_train = (7 * len(records)) // 10
    rows = np.array([r[1] for r in records], dtype=int)
    return rows[permutation[:n_train]], rows[permutation[n_train:]]


def grouped_model(model, training, full_training, donor_entropy_expectations, terms, rng, samples):
    entropy = np.add.reduceat(terms[training.data], training.indptr[:-1])
    if model in ("group_donor", "pooled_donor"):
        if model == "pooled_donor":
            entropy = full_training
        draws = rng.choice(entropy, size=samples)
        return entropy.mean(), draws
    if model == "donor_multinomial":
        # Sparse feature labels do not affect Shannon. Each vector of occupied features
        # is a full profile when zero-padded back to the donor's original feature indices.
        expected = np.add.reduceat(donor_entropy_expectations[training.data], training.indptr[:-1]).mean()
        draws = np.empty(samples)
        for i, donor in enumerate(rng.integers(training.shape[0], size=samples)):
            a, b = training.indptr[donor:donor + 2]
            counts = rng.multinomial(READS, training.data[a:b] / READS)
            draws[i] = terms[counts].sum()
        return expected, draws
    frequency = np.asarray(training.sum(axis=0)).ravel()
    p = frequency[frequency > 0] / (READS * training.shape[0])
    mean = expected_terms(p, terms).sum()
    draws = np.empty(samples)
    for start in range(0, samples, 32):
        counts = rng.multinomial(READS, p, size=min(32, samples - start))
        draws[start:start + len(counts)] = terms[counts].sum(axis=1)
    return mean, draws


def calculate(profiles, selected, samples):
    terms = entropy_terms()
    real_entropy = np.add.reduceat(terms[profiles.data], profiles.indptr[:-1])
    donor_terms = expected_terms(np.arange(READS + 1, dtype=float) / READS, terms)
    cohort, means, contrasts = [], [], []
    for group in GROUPS:
        rows = selected[group]
        current = real_entropy[[r[1] for r in rows]]
        published = np.array([r[2] for r in rows])
        cohort.append(dict(group=group, n=len(rows), single_rarefaction_mean_bits=current.mean(),
                           archived_metadata_mean_bits=published.mean(),
                           mean_absolute_paired_difference_bits=np.abs(current - published).mean(),
                           correlation=np.corrcoef(current, published)[0, 1]))
    for seed in SPLITS:
        partition = {g: split_group(selected[g], seed, i) for i, g in enumerate(GROUPS)}
        train_values = np.concatenate([real_entropy[part[0]] for part in partition.values()])
        references = {g: real_entropy[test] for g, (_, test) in partition.items()}
        ref_delta = references["high"].mean() - references["low"].mean()
        low, high = references["low"], references["high"]
        ref_se, ref_df = welch(low.var(ddof=1), len(low), high.var(ddof=1), len(high))
        half_width = t.ppf(.95, ref_df) * ref_se
        for j, model in enumerate(MODELS):
            expectations, draws_by_group = {}, {}
            for i, group in enumerate(GROUPS):
                train, test = partition[group]
                reference = references[group]
                rng = np.random.default_rng(np.random.SeedSequence([seed, 123, j, i]))
                expected, draws = grouped_model(model, profiles[train], train_values, donor_terms, terms, rng, samples)
                se = draws.std(ddof=1) / np.sqrt(samples)
                error = expected - reference.mean()
                expectations[group], draws_by_group[group] = expected, draws
                pool_size = len(train_values) if model == "pooled_donor" else len(train)
                means.append(dict(split_seed=seed, model=model, group=group, n_train_group=len(train),
                                  n_train_model_pool=pool_size, n_test=len(test),
                                  heldout_mean_bits=reference.mean(), heldout_sd_bits=reference.std(ddof=1),
                                  exact_model_mean_bits=expected, signed_error_bits=error, abs_error_bits=abs(error),
                                  mc_n=samples, mc_mean_bits=draws.mean(), mc_sd_bits=draws.std(ddof=1), mc_se_bits=se))
            delta = expectations["high"] - expectations["low"]
            group_errors = [expectations[g] - references[g].mean() for g in GROUPS]
            mc_delta = draws_by_group["high"].mean() - draws_by_group["low"].mean()
            mc_se = np.hypot(*(d.std(ddof=1) / np.sqrt(samples) for d in draws_by_group.values()))
            error = delta - ref_delta
            decision = "inconclusive"
            if abs(error) + half_width < .10:
                decision = "equivalent"
            elif abs(error) - half_width > .10:
                decision = "outside"
            contrasts.append(dict(split_seed=seed, model=model, heldout_high_minus_low_bits=ref_delta,
                                  heldout_contrast_se_bits=ref_se, exact_model_high_minus_low_bits=delta,
                                  signed_contrast_error_bits=error, abs_contrast_error_bits=abs(error),
                                  conditional_error_lower90_bits=error-half_width,
                                  conditional_error_upper90_bits=error+half_width, decision_0_1=decision,
                                  larger_abs_group_error_bits=max(map(abs, group_errors)),
                                  mc_high_minus_low_bits=mc_delta, mc_contrast_se_bits=mc_se))
        if any(abs(m["mc_mean_bits"]-m["exact_model_mean_bits"]) > 7*m["mc_se_bits"] + 1e-12
               for m in means if m["split_seed"] == seed):
            raise ValueError("Simulated profile mean differs from the exact model expectation by more than seven MC SEs.")
    return {"profile_cohort": cohort, "profile_means": means, "profile_contrasts": contrasts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="private folder containing both pinned source files")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    parser.add_argument("--mc-profiles", type=int, default=MC_PROFILES,
                        help="independent draws per group, model and split for the Monte Carlo cross-check")
    args = parser.parse_args()
    if args.mc_profiles < 100:
        raise ValueError("Use at least 100 Monte Carlo draws per combination.")
    meta = load_source(args.source_dir / SOURCE.rsplit("/", 1)[1] if args.source_dir else None)
    ids, profiles = load_profiles(args.source_dir / BIOM_NAME if args.source_dir else None)
    output = calculate(profiles, select(meta, ids), args.mc_profiles)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in output.items():
        buffer = io.StringIO(newline="")
        writer = csv.DictWriter(buffer, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: f"{v:.9f}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()})
        write_atomic(args.output_dir / (name + ".csv"), buffer.getvalue().encode())
    print(f"Matched {profiles.shape[0]} profiles, each with {READS} reads. "
          f"Evaluated two splits and {len(MODELS)} models at {args.mc_profiles} draws per group.")


if __name__ == "__main__":
    main()
