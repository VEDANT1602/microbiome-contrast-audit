"""Two-fold real-versus-generated classification with disjoint source donors."""

import argparse
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import beta, hypergeom, rankdata

from exposure_audit import csv_output
from fetch_data import ROOT, SOURCE, load_source
from profile_audit import BIOM_NAME, GROUPS, MODELS, READS, load_profiles, select, split_group
from profile_validation import DM, fit_dm, sample_dm


SEED = 20261204
ARMS = ("real_real", *MODELS, DM)
RANKS = (1, 5, 10, 25, 50)


def rank_features(counts):
    """Summaries independent of feature IDs. Counts sum to the single sequencing depth."""
    nz = np.sort(counts[counts > 0])[::-1]
    if nz.sum() != READS:
        raise ValueError("Unexpected read depth.")
    total = nz.cumsum()
    return np.r_[np.log1p(nz.size), [total[min(k, nz.size)-1] / READS for k in RANKS]]


def observed_features(matrix):
    return np.array([rank_features(matrix.data[a:b]) for a, b in zip(matrix.indptr[:-1], matrix.indptr[1:])])


def donor_banks(selected):
    # Start with the paper's first 70:30 split, then make two disjoint halves
    # of both banks. A detector trained on A never encounters an A donor in B.
    banks = [{}, {}]
    used = set()
    for j, group in enumerate(GROUPS):
        train, holdout = split_group(selected[group], SEED, j)
        rng = np.random.default_rng([SEED, 97521, j])
        source = np.array_split(rng.permutation(train), 2)
        reals = np.array_split(rng.permutation(holdout), 2)
        for t in range(2):
            banks[t][group] = source[t], reals[t]
            for bucket in (source[t], reals[t]):
                if used.intersection(bucket):
                    raise ValueError("Donor overlap between classifier or generator partitions.")
                used.update(bucket)
    if len(used) != 2676:
        raise ValueError("Missing donor in partition.")
    return banks


def make_examples(matrix, bank, arm, bank_index):
    pool = np.concatenate([bank[g][0] for g in GROUPS])
    features, outcomes, diet = [], [], []
    source_draws = []
    for j, group in enumerate(GROUPS):
        fit, held = bank[group]
        real = observed_features(matrix[held])
        n = len(held)
        rng = np.random.default_rng([SEED, 8307, bank_index, ARMS.index(arm), j])
        if arm in ("real_real", "group_donor", "pooled_donor", "donor_multinomial"):
            selected = rng.choice(pool if arm == "pooled_donor" else fit, size=n, replace=arm != "real_real")
            source_draws.extend(selected.tolist())
            sampled = matrix[selected]
            if arm == "donor_multinomial":
                generated = np.array([
                    rank_features(rng.multinomial(READS, sampled.data[a:b] / READS))
                    for a,b in zip(sampled.indptr[:-1], sampled.indptr[1:])])
            else:
                generated = observed_features(sampled)
        elif arm == "group_mean_multinomial":
            p = np.asarray(matrix[fit].sum(axis=0)).ravel() / (len(fit) * READS)
            p = p[p > 0]
            generated = np.array([rank_features(rng.multinomial(READS, p)) for _ in range(n)])
        elif arm == DM:
            p, concentration = fit_dm(matrix[fit])
            generated = observed_features(sample_dm(rng, p, concentration, n))
        else:
            raise ValueError(arm)
        features.extend((real, generated))
        outcomes.extend((np.zeros(n, dtype=int), np.ones(n, dtype=int)))
        diet.extend((np.full(n, j), np.full(n, j)))
    return np.vstack(features), np.concatenate(outcomes), np.concatenate(diet), len(set(source_draws))


def expanded(x, diet, center, scale):
    z = (x-center) / scale
    basic = np.column_stack((z, z*z))
    g = diet - .5
    return np.column_stack((np.ones(diet.size), g, basic, g[:, None]*basic))


def train_scores(training, testing):
    x, y, g, _ = training
    real_or_generated, _, diet, _ = testing
    center, scale = x.mean(axis=0), x.std(axis=0)
    if np.any(scale == 0):
        raise ValueError("A rank feature had zero training variance.")
    a = expanded(x, g, center, scale)
    b = expanded(real_or_generated, diet, center, scale)
    def objective(w):
        logit = a @ w
        loss = np.logaddexp(0., logit).sum() - y @ logit + .5 * (w[1:] @ w[1:])
        grad = a.T @ (expit(logit) - y)
        grad[1:] += w[1:]
        return loss, grad
    fit = minimize(objective, np.zeros(a.shape[1]), jac=True, method="L-BFGS-B",
                   options={"maxiter": 1000, "ftol": 1e-11})
    if not fit.success:
        raise RuntimeError(f"Detector fit failed: {fit.message}")
    return b @ fit.x


def binomial_limits(k, n, size):
    return (0. if k == 0 else beta.ppf(size/2, k, n-k+1),
            1. if k == n else beta.ppf(1-size/2, k+1, n-k))


def evaluate(scores, testing):
    _, outcome, groups, source_n = testing
    pred = scores >= 0
    lower = upper = auc = 0.
    total_tp, total_right = 0, 0
    mass = np.array([1.])
    for group in range(2):
        take = groups == group
        y, decision = outcome[take], pred[take]
        n = int(y.sum())
        if len(y) != 2*n:
            raise ValueError("Different real and generated diet allocations.")
        tp = np.count_nonzero(decision & (y == 1))
        tn = np.count_nonzero(~decision & (y == 0))
        total_tp += tp
        total_right += tp + tn
        for rate_count in (tp, tn):
            lo, hi = binomial_limits(rate_count, n, .05/4)
            lower += n*lo / len(outcome)
            upper += n*hi / len(outcome)
        ranks = rankdata(scores[take])
        auc += (ranks[y == 1].sum()-n*(n+1)/2)/n**2 * (2*n/len(outcome))
        # Exact right tail for the locked binary classifier under within-diet
        # label permutations. Ties preserve the positive count in each stratum.
        pmf = hypergeom.pmf(np.arange(n+1), 2*n, int(decision.sum()), n)
        mass = np.convolve(mass, pmf)
    return dict(test_examples=len(outcome), n_correct=int(total_right), balanced_accuracy=total_right/len(outcome),
                conservative_lower95=lower, conservative_upper95=upper, within_diet_auc=auc,
                label_permutation_p=min(float(mass[total_tp:].sum()), 1.),
                unique_generated_templates=source_n if source_n else "")


def calculate(matrix, selected):
    banks = donor_banks(selected)
    rows = []
    for arm in ARMS:
        examples = [make_examples(matrix, bank, arm, i) for i,bank in enumerate(banks)]
        for test in (1,0):
            other = 1-test
            rows.append(dict(model=arm, train_detector_bank="AB"[other], test_detector_bank="AB"[test],
                             test_generator_fit_low=len(banks[test]["low"][0]),
                             test_generator_fit_high=len(banks[test]["high"][0]),
                             test_real_low=len(banks[test]["low"][1]), test_real_high=len(banks[test]["high"][1]),
                             **evaluate(train_scores(examples[other], examples[test]), examples[test])))
    order = sorted(range(len(rows)), key=lambda j: rows[j]["label_permutation_p"])
    adjusted = 0.
    for i,j in enumerate(order):
        adjusted = max(adjusted, min(1., (len(rows)-i)*rows[j]["label_permutation_p"]))
        rows[j]["holm_p_12_tests"] = adjusted
    # Use scientific notation to preserve very small tail probabilities.
    for row in rows:
        for key in ("label_permutation_p", "holm_p_12_tests"):
            row[key] = format(row[key], ".8g")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    src = args.source_dir
    raw = load_source(src / SOURCE.rsplit("/", 1)[1] if src else None)
    ids, profiles = load_profiles(src / BIOM_NAME if src else None)
    rows = calculate(profiles, select(raw, ids))
    args.output_dir.mkdir(exist_ok=True, parents=True)
    csv_output(args.output_dir / "discriminator.csv", rows)
    print(f"{len(ARMS)} comparisons evaluated in both donor-disjoint directions.")


if __name__ == "__main__":
    main()
