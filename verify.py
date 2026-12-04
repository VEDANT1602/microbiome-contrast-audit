"""Independent checks of the archived contrast and its simulated equivalence decisions."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
import io
import json
from math import hypot, isclose, sqrt
from pathlib import Path
from statistics import mean, stdev
from urllib.request import Request, urlopen

import numpy as np
from scipy.stats import norm, ttest_ind, ttest_ind_from_stats


ROOT = Path(__file__).resolve().parent
BASE = "https://ftp.microbio.me/AmericanGut/manuscript-package/1250/"
METADATA = "ag_map_with_alpha.txt"
COLLATED = "collated_alpha.txt"
COUNTS = "deblur_125nt_no_blooms_rare.biom"
HASHES = {
    METADATA: "fd57acc7287c1d051b003a63b5919976ce11c2395f8af0f2212896fc2c04a03c",
    COLLATED: "870d728c0664e45204d5fd13466210abea57f3f65ddde3c6dcabc764c87b6f82",
    COUNTS: "13bee9e932db740d2f37ac41ef0ecc0fc343445a0dd653743ec46692b87eb1b4",
}
PARTICIPANTS_SHA = "7153cb23bf840b5c3bf2ab500feae00b6f65ae16e7bd3351c34a20762dfe8c7c"
GROUPS = ("low", "high")
BUDGETS = (50, 100, 200, 400, 700, 1400, 2800, 5600)
MARGINS = (.05, .10, .20)
CASES = ("matched", "half_contrast", "erased", "upper_boundary")


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def close(actual, expected, tolerance=6e-9):
    if not isclose(float(actual), float(expected), abs_tol=tolerance, rel_tol=0):
        raise ValueError(f"{actual} differs from independent value {expected}")


def input_rows(folder):
    path = folder / "participants.csv"
    assert sha256(path.read_bytes()).hexdigest() == PARTICIPANTS_SHA
    data = read(path)
    assert tuple(data[0]) == ("group", "shannon", "country", "faith_pd")
    assert Counter(r["group"] for r in data) == {"low": 1973, "high": 703}
    flow = json.loads((folder / "cohort_flow.json").read_bytes())
    assert flow["participants_csv_sha256"] == PARTICIPANTS_SHA and flow["sha256"] == HASHES[METADATA]
    assert flow["deidentified_donors"] == flow["human_fecal_samples"] == 9511
    assert flow["excluded_middle_categories"] + flow["excluded_unspecified"] + len(data) == 9511
    assert flow["excluded_missing_either_diversity_measure_in_extreme_groups"] == 0
    return data


def check_summaries(data, results):
    summaries = read(results / "observed.csv")
    by_key = {(r["cohort"], r["measure"]): r for r in summaries}
    assert len(summaries) == len(by_key) == 4
    for label, metric in (("all", "shannon"), ("all", "faith_pd"), ("US", "shannon"), ("UK", "shannon")):
        row = by_key[label, metric]
        low, high = [[float(r[metric]) for r in data if r["group"] == group
                      and (label == "all" or r["country"] == label)] for group in GROUPS]
        interval = ttest_ind(high, low, equal_var=False).confidence_interval(.95)
        for name, numbers in zip(GROUPS, (low, high)):
            assert int(row["n_" + name]) == len(numbers)
            close(row["mean_" + name], mean(numbers))
            close(row["sd_" + name], stdev(numbers))
        close(row["difference"], mean(high) - mean(low))
        close(row["lower95"], interval.low)
        close(row["upper95"], interval.high)
    return mean(float(r["shannon"]) for r in data if r["group"] == "high") - mean(
        float(r["shannon"]) for r in data if r["group"] == "low")


def alternatives(target, margin):
    return dict(matched=target, half_contrast=target / 2, erased=0., upper_boundary=target + margin)


def check_grid(results, target):
    rows = read(results / "audit.csv")
    keyed = {(int(r["total"]), r["allocation"], float(r["tolerance"]), r["scenario"]): r for r in rows}
    assert len(rows) == len(keyed) == 192
    for n in BUDGETS:
        for design in ("balanced", "observed_mix"):
            n_high = round(n * (.5 if design == "balanced" else 703 / 2676))
            for m in MARGINS:
                for scenario, value in alternatives(target, m).items():
                    r = keyed[n, design, m, scenario]
                    assert int(r["n_low"]) == n - n_high and int(r["n_high"]) == n_high
                    close(r["reference"], target)
                    close(r["generated"], value)
                    rates = [int(r[x]) for x in ("equivalent", "outside", "inconclusive")]
                    assert min(rates) >= 0 and sum(rates) == int(r["replicates"]) == 4000
            # The same audit draws are reused across margins. Fixed candidates must give nested events.
            for case in CASES[:3]:
                eq = [int(keyed[n, design, m, case]["equivalent"]) for m in MARGINS]
                out = [int(keyed[n, design, m, case]["outside"]) for m in MARGINS]
                assert eq == sorted(eq) and out == sorted(out, reverse=True)
    return keyed


def resampling_check(data, grid, target):
    # Different bit generator, independently seeded stream and SciPy two-sample intervals.
    # Cover small audits, the transition in matched equivalence, and the largest audit.
    source = {g: np.array([float(r["shannon"]) for r in data if r["group"] == g]) for g in GROUPS}
    reps = 4000
    largest_gap = 0.
    for n, design in ((200, "balanced"), (1400, "balanced"), (2800, "observed_mix"), (5600, "balanced")):
        row = grid[n, design, .1, "matched"]
        sizes = [int(row["n_" + g]) for g in GROUPS]
        rng = np.random.Generator(np.random.Philox([39917, n]))
        bounds = []
        for first in range(0, reps, 64):
            k = min(64, reps - first)
            low, high = [rng.choice(source[g], size=(k, size)) for g, size in zip(GROUPS, sizes)]
            ci = ttest_ind(high, low, axis=1, equal_var=False).confidence_interval(.90)
            bounds.append(np.column_stack((ci.low, ci.high)))
        lo, hi = np.vstack(bounds).T
        for margin in MARGINS:
            for scenario, candidate in alternatives(target, margin).items():
                lo_bound, hi_bound = candidate - margin, candidate + margin
                decisions = ((lo > lo_bound) & (hi < hi_bound), (hi < lo_bound) | (lo > hi_bound))
                r = grid[n, design, margin, scenario]
                for name, events in zip(("equivalent", "outside"), decisions):
                    p, q = int(r[name]) / int(r["replicates"]), np.mean(events)
                    pooled = (p + q) / 2
                    noise = sqrt(2 * pooled * (1 - pooled) / reps)
                    assert abs(p - q) <= 6 * noise + 3 / reps, (n, design, margin, scenario, name)
                    largest_gap = max(largest_gap, abs(p - q))
    return largest_gap


def asymptotic_check(data, grid, target):
    # Fixed-variance Gaussian approximation, distinct from the random-width Welch rule.
    # At N=2800 and 5600 the matched decision is well away from the zero-width transition.
    variances = [np.var([float(r["shannon"]) for r in data if r["group"] == g]) for g in GROUPS]
    for n in (2800, 5600):
        for design in ("balanced", "observed_mix"):
            r = grid[n, design, .1, "matched"]
            se = sqrt(sum(v / int(r["n_" + g]) for v, g in zip(variances, GROUPS)))
            half = norm.ppf(.95) * se
            for name, candidate in alternatives(target, .1).items():
                low = (candidate - .1 + half - target) / se
                high = (candidate + .1 - half - target) / se
                normal_rate = max(0., norm.cdf(high) - norm.cdf(low))
                stored = int(grid[n, design, .1, name]["equivalent"]) / 4000
                # This is a diagnostic, not a confidence bound for the bootstrap.
                assert abs(stored - normal_rate) < .04, (n, design, name, normal_rate, stored)
    print("Large-budget equivalence rates agree with the Gaussian approximation within 4 percentage points.")


def get_source(name, directory):
    if directory is None:
        req = Request(BASE + name, headers={"User-Agent": "AG-contrast-verification/1.0"})
        with urlopen(req, timeout=120) as response:
            contents = response.read()
    else:
        contents = (directory / name).read_bytes()
    assert sha256(contents).hexdigest() == HASHES[name], name
    return contents


def check_source(data, directory):
    with ThreadPoolExecutor(2) as pool:
        raw, alpha = pool.map(lambda name: get_source(name, directory), (METADATA, COLLATED))
    meta = csv.DictReader(io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8", newline=""), delimiter="\t")
    donor_ids, mapped, selected, grouped_samples = set(), {}, Counter(), {}
    low_answers = {"Less than 5", "6 to 10"}
    for r in meta:
        sid, donor = r["#SampleID"], r["host_subject_id"]
        assert r["body_site"] == "UBERON:feces" and r["host_taxid"] == "9606"
        assert sid not in mapped and donor not in donor_ids
        donor_ids.add(donor)
        mapped[sid] = (float(r["shannon_1250"]), float(r["faiths_pd_1250"]))
        if r["types_of_plants"] in low_answers | {"More than 30"}:
            g = "low" if r["types_of_plants"] in low_answers else "high"
            grouped_samples[sid] = g
            site = {"USA": "US", "United Kingdom": "UK", "not applicable": "unknown",
                    "Unspecified": "unknown"}.get(r["country"], "other")
            selected[g, site, *mapped[sid]] += 1
    assert len(donor_ids) == len(mapped) == 9511
    assert selected == Counter((r["group"], r["country"], float(r["shannon"]), float(r["faith_pd"])) for r in data)
    rr = csv.reader(io.TextIOWrapper(io.BytesIO(alpha), encoding="utf-8", newline=""), delimiter="\t")
    fields = next(rr)
    columns = [[i for i, f in enumerate(fields) if f.startswith("shannon_1250_")],
               [i for i, f in enumerate(fields) if f == "faith_pd"]]
    assert all(len(ix) == 10 for ix in columns)
    seen = set()
    for row in rr:
        sid = row[0]
        assert sid not in seen
        seen.add(sid)
        for k, ix in enumerate(columns):
            close(mean(float(row[i]) for i in ix), mapped[sid][k], 1e-11)
    assert seen == mapped.keys()
    print("Verified both stored diversity means against ten separate rarefactions for all 9,511 donors.")
    return grouped_samples, mapped


def check_profiles(results):
    means = {(int(r["split_seed"]), r["model"], r["group"]): r for r in read(results / "profile_means.csv")}
    contrasts = read(results / "profile_contrasts.csv")
    assert len(means) == 16 and len(contrasts) == 8
    models = {"group_donor", "pooled_donor", "donor_multinomial", "group_mean_multinomial"}
    assert {(int(r["split_seed"]), r["model"]) for r in contrasts} == {
        (seed, m) for seed in (20261204, 20261205) for m in models}
    for row in contrasts:
        g = [means[int(row["split_seed"]), row["model"], name] for name in GROUPS]
        expected, actual, mc = [[float(x[col]) for x in g] for col in
                                ("exact_model_mean_bits", "heldout_mean_bits", "mc_mean_bits")]
        for part, n, nt, predicted, observed, simulated in zip(g, (1381, 492), (592, 211), expected, actual, mc):
            assert int(part["n_train_group"]) == n and int(part["n_test"]) == nt
            assert int(part["n_train_model_pool"]) == (1873 if row["model"] == "pooled_donor" else n)
            error = predicted - observed
            close(part["signed_error_bits"], error)
            close(part["abs_error_bits"], abs(error))
            mc_se = float(part["mc_sd_bits"]) / sqrt(int(part["mc_n"]))
            close(part["mc_se_bits"], mc_se)
            assert abs(simulated - predicted) <= 7 * mc_se
        observed_gap, predicted_gap = actual[1] - actual[0], expected[1] - expected[0]
        assert all(int(x["mc_n"]) == 8192 for x in g)
        # Invert a two-sample test at each reported endpoint. A 90% two-sided
        # confidence endpoint has absolute 0.10 two-sided p-value, up to rounding.
        lower = float(row["conditional_error_lower90_bits"])
        upper = float(row["conditional_error_upper90_bits"])
        assert lower < predicted_gap - observed_gap < upper
        for endpoint in (lower, upper):
            result = ttest_ind_from_stats(
                mean1=actual[1] - predicted_gap + endpoint, std1=float(g[1]["heldout_sd_bits"]),
                nobs1=int(g[1]["n_test"]), mean2=actual[0], std2=float(g[0]["heldout_sd_bits"]),
                nobs2=int(g[0]["n_test"]), equal_var=False)
            close(result.pvalue, .10, tolerance=1e-8)
        status = ("equivalent" if -.10 < lower < upper < .10 else
                  "outside" if upper < -.10 or lower > .10 else "inconclusive")
        assert row["decision_0_1"] == status
        close(row["heldout_high_minus_low_bits"], observed_gap)
        close(row["exact_model_high_minus_low_bits"], predicted_gap)
        close(row["signed_contrast_error_bits"], predicted_gap - observed_gap)
        close(row["abs_contrast_error_bits"], abs(predicted_gap - observed_gap))
        close(row["larger_abs_group_error_bits"], max(abs(p-a) for p,a in zip(expected, actual)))
        close(row["mc_high_minus_low_bits"], mc[1] - mc[0])
        close(row["heldout_contrast_se_bits"],
              hypot(*(float(x["heldout_sd_bits"]) / sqrt(int(x["n_test"])) for x in g)))
        close(row["mc_contrast_se_bits"], hypot(*(float(x["mc_se_bits"]) for x in g)))
        if row["model"] == "pooled_donor":
            close(expected[0], expected[1])
    return means


def expected_entropy(probabilities, frequency):
    # For X~Bin(N,p), E[X log X] = N*p*E[log(1+Y)] with Y~Bin(N-1,p).
    # This uses a different identity from the direct N-trial sum in the main analysis.
    from scipy.stats import binom
    ans = 0.
    counts = np.arange(1250)[:, None]
    for first in range(0, len(probabilities), 80):
        p = probabilities[first:first+80]
        mean_log = np.log2(1 + counts[:, 0]) @ binom.pmf(counts, 1249, p)
        ans += np.dot(frequency[first:first+80], p * (np.log2(1250) - mean_log))
    return ans


def check_profile_source(results, directory, groups, archived_values, means):
    import h5py
    from scipy.sparse import csr_matrix
    raw = get_source(COUNTS, directory)
    with h5py.File(io.BytesIO(raw), "r") as table:
        ids = list(table["sample/ids"].asstr()[:])
        shape = tuple(map(int, table.attrs["shape"]))
        # The primary analysis uses sample/matrix. Load the feature-oriented copy.
        ix = table["observation/matrix"]
        by_feature = csr_matrix((ix["data"][:], ix["indices"][:], ix["indptr"][:]), shape=shape)
    assert shape == (27248, 9511) and set(ids) == archived_values.keys()
    assert np.all(np.asarray(by_feature.sum(axis=0)) == 1250)
    samples = by_feature.T.tocsr()
    samples.eliminate_zeros()
    x = samples.data.astype(np.float64, copy=False)
    logmass = np.add.reduceat(x * np.log2(x), samples.indptr[:-1])
    h = np.log2(1250) - logmass / 1250
    location = {s: i for i, s in enumerate(ids)}
    ordered = {g: np.array([location[s] for s in sorted(groups) if groups[s] == g]) for g in GROUPS}
    for row in read(results / "profile_cohort.csv"):
        g = row["group"]
        idx = ordered[g]
        a = np.array([archived_values[ids[i]][0] for i in idx])
        close(row["single_rarefaction_mean_bits"], np.mean(h[idx]))
        close(row["archived_metadata_mean_bits"], np.mean(a))
        close(row["mean_absolute_paired_difference_bits"], np.mean(np.abs(h[idx]-a)))
        close(row["correlation"], np.corrcoef(h[idx], a)[0,1])
    tests = {}
    for seed in (20261204, 20261205):
        train, test = {}, {}
        for j, g in enumerate(GROUPS):
            ranks = np.random.default_rng([seed, j]).permutation(len(ordered[g]))
            n = 7*len(ranks)//10
            train[g], test[g] = ordered[g][ranks[:n]], ordered[g][ranks[n:]]
            assert not set(train[g]) & set(test[g])
        tests[seed] = set(np.r_[test["high"], test["low"]])
        pooled = h[np.r_[train["high"], train["low"]]].mean()
        for g in GROUPS:
            source = samples[train[g]]
            counts, frequency = np.unique(source.data, return_counts=True)
            donor_multi = expected_entropy(counts / 1250., frequency) / len(train[g])
            sums = np.asarray(source.sum(axis=0)).ravel()
            counts, frequency = np.unique(sums[sums>0], return_counts=True)
            centroid_multi = expected_entropy(counts / (1250. * len(train[g])), frequency)
            for model, value in (("group_donor", h[train[g]].mean()), ("pooled_donor", pooled),
                                 ("donor_multinomial", donor_multi), ("group_mean_multinomial", centroid_multi)):
                row = means[seed, model, g]
                close(row["heldout_mean_bits"], h[test[g]].mean())
                close(row["heldout_sd_bits"], h[test[g]].std(ddof=1))
                close(row["exact_model_mean_bits"], value)
    overlap = len(tests[20261204] & tests[20261205])
    print(f"Verified all 16 exact profile-model means from count data. The two held-out sets share {overlap} donors.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=ROOT / "data")
    parser.add_argument("--results", type=Path, default=ROOT / "results")
    parser.add_argument("--sources", action="store_true", help="also check the original metadata and alpha tables")
    parser.add_argument("--source-dir", type=Path, help="read source files locally instead of using HTTPS")
    parser.add_argument("--independent", action="store_true", help="repeat four designs with SciPy and a second PRNG")
    parser.add_argument("--profiles", action="store_true", help="check the profile model estimates and split summaries")
    args = parser.parse_args()
    data = input_rows(args.data)
    target = check_summaries(data, args.results)
    grid = check_grid(args.results, target)
    asymptotic_check(data, grid, target)
    if args.profiles:
        means = check_profiles(args.results)
    if args.sources or args.source_dir:
        groups, archived_values = check_source(data, args.source_dir)
        if args.profiles:
            check_profile_source(args.results, args.source_dir, groups, archived_values, means)
    if args.independent:
        gap = resampling_check(data, grid, target)
        print(f"Second-generator check: 96 decision probabilities passed, largest absolute difference {gap:.4f}.")
    print("Observed estimates and intervals, cohort integrity, and all 192 design rows passed.")


if __name__ == "__main__":
    main()
