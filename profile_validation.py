"""Held-out validation of four controls and a fitted Dirichlet–multinomial."""

import argparse
import csv
import io
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.special import betaln
from scipy.stats import t

from analyze import welch
from fetch_data import ROOT, SOURCE, load_source, write_atomic
from profile_audit import (BIOM_NAME, GROUPS, MODELS, READS, entropy_terms,
                           expected_terms, grouped_model, load_profiles, select)


DM = "dirichlet_multinomial"
ALL_MODELS = (*MODELS, DM)
SEED = 20261206
REPEATS = 100
FOLDS = 5
MARGIN = .10
MC_N = 8192


def stratified_folds(selected, seed=SEED):
    """Five disjoint training folds. The other four folds form each holdout."""
    groups = {}
    for j, g in enumerate(GROUPS):
        indices = np.array([r[1] for r in sorted(selected[g])], dtype=int)
        rng = np.random.default_rng(np.random.SeedSequence([seed, j]))
        groups[g] = np.array_split(rng.permutation(indices), FOLDS)
    folds = []
    for i in range(FOLDS):
        partition = {}
        for g, pieces in groups.items():
            partition[g] = pieces[i], np.concatenate([p for j, p in enumerate(pieces) if j != i])
        folds.append(partition)
    return folds


def fit_dm(training):
    """Fit the center and concentration from between- and within-donor read collisions."""
    n = training.shape[0]
    if n < 2:
        raise ValueError("Need at least two independent donor profiles.")
    counts = np.asarray(training.sum(axis=0)).ravel().astype(float)
    observed_squares = np.square(training.data, dtype=float).sum()
    within = (observed_squares - n * READS) / (n * READS * (READS - 1))
    between = (np.square(counts).sum() - observed_squares) / (n * (n - 1) * READS**2)
    rho = (within - between) / (1 - between)
    if not 0 < rho < 1:
        raise ValueError("The Dirichlet–multinomial moment fit has no finite positive concentration.")
    return counts / (n * READS), 1 / rho - 1


def sample_dm(rng, p, concentration, n):
    """Sample complete count vectors, with implicit zeros for absent training features."""
    support = np.flatnonzero(p > 0)
    alpha = concentration * p[support]
    values, indices, indptr = [], [], [0]
    for _ in range(n):
        probabilities = rng.dirichlet(alpha)
        counts = rng.multinomial(READS, probabilities)
        nz = np.flatnonzero(counts)
        indices.extend(support[nz])
        values.extend(counts[nz])
        indptr.append(len(values))
    return sparse.csr_matrix((values, indices, indptr), shape=(n, len(p)), dtype=int)


def expected_shannon(p, concentration=None):
    """Expected Shannon in bits for a multinomial or a Dirichlet–multinomial.

    Under size-bias, the contribution of feature i equals p_i times
    log2(N) - E log2(1 + Y_i). For a multinomial Y_i ~ Bin(N-1,p_i);
    for the DM Y_i ~ BetaBin(N-1, 1+a*p_i, a*(1-p_i)). Repeated probabilities
    share one sum. Accumulate an unnormalized PMF by successive ratios.
    """
    values, multiplicities = np.unique(p[p > 0], return_counts=True)
    if len(values) == 1 and abs(values[0]-1) < 1e-12:
        return 0.
    m = READS - 1
    k = np.arange(1, m + 1)[:, None]
    base = (m + 1 - k) / k
    log_k_plus_one = np.log2(np.arange(1, READS + 1))[:, None]
    total = 0.
    for start in range(0, len(values), 128):
        q = values[start:start+128]
        if concentration is None:
            ratio = base * (q / (1 - q))
            first_log_mass = m * np.log1p(-q)
        else:
            aa, bb = 1 + concentration*q, concentration*(1-q)
            ratio = base * ((k - 1 + aa) / (m - k + bb))
            first_log_mass = betaln(aa, bb + m) - betaln(aa, bb)
        # Anchor at a maximum rather than k=0 to support strongly concentrated profiles.
        logpmf = np.empty((READS, len(q)))
        logpmf[0] = first_log_mass
        logpmf[1:] = first_log_mass + np.cumsum(np.log(ratio), axis=0)
        logpmf -= logpmf.max(axis=0)
        mass = np.exp(logpmf)
        expected_log = (mass * log_k_plus_one).sum(axis=0) / mass.sum(axis=0)
        total += np.sum(multiplicities[start:start+len(q)] * q * (np.log2(READS) - expected_log))
    return total


def interval_decision(error, half):
    if abs(error) + half < MARGIN:
        return "equivalent"
    if abs(error) - half > MARGIN:
        return "outside"
    return "inconclusive"


def evaluate_fold(profiles, entropy, donor_expected, terms, donor_terms, fold, rep, fold_index, do_mc):
    reference, trained, counts, mc = {}, {}, {}, []
    pooled = np.concatenate([entropy[fold[g][0]] for g in GROUPS])
    concentrations = {}
    for j, g in enumerate(GROUPS):
        train, test = fold[g]
        matrix = profiles[train]
        real = entropy[test]
        counts[g] = len(train), len(test)
        reference[g] = real.mean(), real.var(ddof=1)
        p, a = fit_dm(matrix)
        concentrations[g] = a
        trained[g] = dict(group_donor=entropy[train].mean(), pooled_donor=pooled.mean(),
                          donor_multinomial=donor_expected[train].mean(),
                          group_mean_multinomial=expected_shannon(p), dirichlet_multinomial=expected_shannon(p, a))
        if do_mc:
            for mi, model in enumerate(ALL_MODELS):
                rng = np.random.default_rng([SEED, 987, j, mi])
                if model == DM:
                    draws = sample_dm(rng, p, a, MC_N)
                    if not np.all(draws.sum(axis=1).A1 == READS):
                        raise ValueError("Generated profiles do not have the specified read depth.")
                    values = np.add.reduceat(terms[draws.data], draws.indptr[:-1])
                else:
                    _, values = grouped_model(model, matrix, pooled, donor_terms, terms, rng, MC_N)
                se = values.std(ddof=1) / np.sqrt(MC_N)
                exact = trained[g][model]
                if abs(values.mean() - exact) > 6 * se + 1e-10:
                    raise ValueError("Exact entropy disagrees with the direct simulation check.")
                mc.append(dict(model=model, group=g, independent_draws=MC_N, exact_mean_bits=exact,
                               simulated_mean_bits=values.mean(), simulated_sd_bits=values.std(ddof=1),
                               simulation_mean_se_bits=se))
    real_contrast = reference["high"][0] - reference["low"][0]
    se, df = welch(reference["low"][1], counts["low"][1], reference["high"][1], counts["high"][1])
    half = t.ppf(.95, df) * se
    rows = []
    for model in ALL_MODELS:
        low, high = (trained[g][model] for g in GROUPS)
        error = high - low - real_contrast
        rows.append(dict(repeat=rep+1, fold=fold_index+1, model=model, n_train_low=counts["low"][0],
                         n_train_high=counts["high"][0], n_test_low=counts["low"][1], n_test_high=counts["high"][1],
                         concentration_low=concentrations["low"] if model == DM else "",
                         concentration_high=concentrations["high"] if model == DM else "",
                         reference_low=reference["low"][0], reference_high=reference["high"][0],
                         generated_low=low, generated_high=high, reference_contrast=real_contrast,
                         generated_contrast=high-low, error=error, conditional_lower90=error-half,
                         conditional_upper90=error+half, decision_0_1=interval_decision(error, half)))
    return rows, mc


def partition_diagnostics(partition):
    # Every donor is tested four times. Weight folds by held-out group size
    # for each group separately so each donor has identical reference weight.
    rows = []
    for model in ALL_MODELS:
        current = [r for r in partition if r["model"] == model]
        errors = {}
        for g in GROUPS:
            errors[g] = np.average([r["generated_"+g]-r["reference_"+g] for r in current],
                                   weights=[r["n_test_"+g] for r in current])
        rows.append(dict(repeat=current[0]["repeat"], model=model, mean_oof_low_error=errors["low"],
                         mean_oof_high_error=errors["high"], mean_oof_contrast_error=errors["high"]-errors["low"]))
    return rows


def summaries(fits, partitions):
    summaries = []
    for model in ALL_MODELS:
        rows = [r for r in fits if r["model"] == model]
        errors = [r["error"] for r in rows]
        crossfit = [r["mean_oof_contrast_error"] for r in partitions if r["model"] == model]
        lo, med, hi = np.quantile(errors, [.025,.5,.975])
        xlo, xmed, xhi = np.quantile(crossfit, [.025,.5,.975])
        summaries.append(dict(model=model, n_fits=len(rows), n_partitions=len(crossfit),
                              fold_error_q025=lo, fold_error_median=med, fold_error_q975=hi,
                              equivalent=sum(r["decision_0_1"] == "equivalent" for r in rows),
                              outside=sum(r["decision_0_1"] == "outside" for r in rows),
                              inconclusive=sum(r["decision_0_1"] == "inconclusive" for r in rows),
                              oof_error_q025=xlo, oof_error_median=xmed, oof_error_q975=xhi))
    return summaries


def write_table(path, rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.9f}" if isinstance(v,(float,np.floating)) else v for k,v in row.items()})
    write_atomic(path, out.getvalue().encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"results")
    parser.add_argument("--repeats", type=int, default=REPEATS)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    meta = load_source(args.source_dir / SOURCE.rsplit("/",1)[1] if args.source_dir else None)
    ids, profiles = load_profiles(args.source_dir / BIOM_NAME if args.source_dir else None)
    selected = select(meta, ids)
    terms = entropy_terms()
    real = np.add.reduceat(terms[profiles.data], profiles.indptr[:-1])
    donor_terms = expected_terms(np.arange(READS + 1)/READS, terms)
    donor_expected = np.add.reduceat(donor_terms[profiles.data], profiles.indptr[:-1])
    fits, mc, partitions = [], [], []
    for rep in range(args.repeats):
        current = []
        for fold_index, fold in enumerate(stratified_folds(selected, SEED+rep)):
            rows, checks = evaluate_fold(profiles, real, donor_expected, terms, donor_terms, fold, rep,
                                          fold_index, rep == fold_index == 0)
            current.extend(rows)
            mc.extend(checks)
        fits.extend(current)
        partitions.extend(partition_diagnostics(current))
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, rows in (("fits",fits), ("partitions",partitions), ("summary",summaries(fits,partitions)), ("fixed_mc",mc)):
        write_table(args.output_dir / ("validation_"+name+".csv"), rows)
    print(f"Analyzed {args.repeats} stratified five-fold partitions, {len(fits)} model fits, "
          f"and {len(mc)*MC_N} independent Monte Carlo profiles on the locked first fit.")


if __name__ == "__main__":
    main()
