"""Plan an exact-match equivalence audit with two independently recruited groups."""
import argparse
import json
from math import ceil, hypot, isfinite, sqrt
from statistics import NormalDist

NORMAL = NormalDist()


def plan(sd_low, sd_high, margin, share_high=.5, power=.8, alpha=.05,
         contrasts=1, claim="conjunction", power_scope="per-contrast"):
    """Known-SD normal approximation for a fixed, exactly matching synthetic contrast.

    For separate claims Bonferroni controls familywise error. A conjunction requires
    every test to pass. Joint power uses a union bound on missed contrasts. For
    different contrast variances/margins, plan each one and use the largest design
    with a common allocation. Integer arm sizes round each continuous arm up.
    """
    if not all(isfinite(x) and x > 0 for x in (sd_low, sd_high, margin)):
        raise ValueError("Both standard deviations and the margin must be positive and finite.")
    if not (0 < share_high < 1 and 0 < power < 1 and 0 < alpha < .5):
        raise ValueError("Specify 0 < share_high,power < 1 and 0 < alpha < 0.5.")
    if not isinstance(contrasts, int) or contrasts < 1:
        raise ValueError("The number of contrasts must be a positive integer.")
    if claim not in {"conjunction","separate"} or power_scope not in {"per-contrast","all"}:
        raise ValueError("Unknown claim or power scope.")
    local_alpha = alpha / contrasts if claim == "separate" else alpha
    local_power = 1 - (1 - power)/contrasts if power_scope == "all" else power
    rms = hypot(sd_low, sd_high) / sqrt(2)
    variance_factor = (sd_low**2/(1-share_high) + sd_high**2/share_high) / margin**2
    n = variance_factor * (NORMAL.inv_cdf(1-local_alpha) + NORMAL.inv_cdf((1+local_power)/2))**2
    n_low, n_high = max(2,ceil(n*(1-share_high))), max(2,ceil(n*share_high))
    se = hypot(sd_low/sqrt(n_low), sd_high/sqrt(n_high))
    attained = max(0., 2*NORMAL.cdf(margin/se-NORMAL.inv_cdf(1-local_alpha))-1)
    return dict(sd_low=sd_low, sd_high=sd_high, margin=margin, margin_over_rms_sd=margin/rms,
                share_high=share_high, contrasts=contrasts, claim=claim, alpha=alpha,
                alpha_per_contrast=local_alpha, power_scope=power_scope, target_power=power,
                required_power_per_contrast=local_power, continuous_total=n,
                n_low=n_low, n_high=n_high, integer_total=n_low+n_high,
                approx_power_per_contrast=attained)


def main():
    parser = argparse.ArgumentParser(description=__doc__, epilog=plan.__doc__)
    for name in ("sd-low", "sd-high", "margin"):
        parser.add_argument("--"+name, type=float, required=True)
    parser.add_argument("--share-high", type=float, default=.5)
    parser.add_argument("--alpha", type=float, default=.05)
    parser.add_argument("--power", type=float, default=.8)
    parser.add_argument("--contrasts", type=int, default=1)
    parser.add_argument("--claim", choices=("conjunction","separate"), default="conjunction")
    parser.add_argument("--power-scope", choices=("per-contrast","all"), default="per-contrast")
    args = parser.parse_args()
    try:
        result = plan(**vars(args))
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
