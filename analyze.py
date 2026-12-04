"""Real-data contrast and repeated validation audits using the frozen American Gut cohort."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.stats import t


ROOT = Path(__file__).resolve().parent
BUDGETS = (50, 100, 200, 400, 700, 1400, 2800, 5600)
MARGINS = (0.05, 0.10, 0.20)
REPLICATES = 4000
SEED = 20261204


def write_csv(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.9f}" if isinstance(v, (float, np.floating)) else v)
                             for k, v in row.items()})


def observations(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        rows = list(csv.DictReader(stream))
    if not rows or set(r["group"] for r in rows) != {"low", "high"}:
        raise ValueError("Expected both diet groups in the frozen input.")
    return rows


def groups(rows, field):
    return [np.sort(np.array([float(r[field]) for r in rows if r["group"] == group]))
            for group in ("low", "high")]


def welch(var_low, n_low, var_high, n_high):
    a, b = var_low / n_low, var_high / n_high
    se = np.sqrt(a + b)
    df = (a + b) ** 2 / (a ** 2 / (n_low - 1) + b ** 2 / (n_high - 1))
    return se, df


def summary(rows, field, label):
    low, high = groups(rows, field)
    difference = high.mean() - low.mean()
    se, df = welch(low.var(ddof=1), len(low), high.var(ddof=1), len(high))
    half = t.ppf(.975, df) * se
    return dict(cohort=label, measure=field, n_low=len(low), n_high=len(high),
                mean_low=low.mean(), mean_high=high.mean(), sd_low=low.std(ddof=1),
                sd_high=high.std(ddof=1), difference=difference,
                lower95=difference-half, upper95=difference+half)


def sample_moments(rng, values, size, n):
    x = values[rng.integers(len(values), size=(size,n))]
    return x.mean(axis=1), x.var(axis=1, ddof=1)


def simulate(low, high, n_low, n_high, replicates, seed):
    rng = np.random.default_rng(seed)
    deltas, halves = [], []
    for start in range(0, replicates, 100):
        size = min(100, replicates - start)
        ml, vl = sample_moments(rng, low, size, n_low)
        mh, vh = sample_moments(rng, high, size, n_high)
        se, df = welch(vl, n_low, vh, n_high)
        deltas.append(mh - ml)
        halves.append(t.ppf(.95, df) * se)
    return np.concatenate(deltas), np.concatenate(halves)


def audit(rows, replicates, seed):
    low, high = groups(rows, "shannon")
    target = high.mean() - low.mean()
    answers = []
    for budget in BUDGETS:
        for allocation, share in (("balanced", .5), ("observed_mix", len(high) / len(rows))):
            n_high = round(budget * share)
            n_low = budget - n_high
            draws, half = simulate(low, high, n_low, n_high, replicates,
                                   [seed, budget, n_high])
            for margin in MARGINS:
                cases = {"matched": target, "half_contrast": target / 2,
                         "erased": 0., "upper_boundary": target + margin}
                for name, generated in cases.items():
                    error = generated - draws
                    equivalent = int(np.count_nonzero(np.abs(error) + half < margin))
                    outside = int(np.count_nonzero(np.abs(error) - half > margin))
                    answers.append(dict(total=budget, n_low=n_low, n_high=n_high,
                                        allocation=allocation, tolerance=margin, scenario=name,
                                        generated=generated, reference=target, equivalent=equivalent,
                                        outside=outside, inconclusive=replicates-equivalent-outside,
                                        replicates=replicates))
    return answers


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=ROOT / "data/participants.csv")
    parser.add_argument("--output", type=Path, default=ROOT / "results")
    parser.add_argument("--replicates", type=int, default=REPLICATES)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    rows = observations(args.input)
    args.output.mkdir(parents=True, exist_ok=True)
    summaries = [summary(rows, field, "all") for field in ("shannon", "faith_pd")]
    country_labels = {r["country"] for r in rows}
    for country in ("US", "UK"):
        if country not in country_labels:
            raise ValueError(f"No records for requested country: {country}")
        cohort = [r for r in rows if r["country"] == country]
        summaries.append(summary(cohort, "shannon", country))
    write_csv(args.output / "observed.csv", summaries)
    write_csv(args.output / "audit.csv", audit(rows, args.replicates, args.seed))
    print(f"Analyzed {len(rows)} participant records; {args.replicates} audits per design.")


if __name__ == "__main__":
    main()
