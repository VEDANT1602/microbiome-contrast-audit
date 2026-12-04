"""Build local, ID-free analysis inputs from the fixed 2018 American Gut manuscript file."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
SOURCE = "https://ftp.microbio.me/AmericanGut/manuscript-package/1250/ag_map_with_alpha.txt"
SOURCE_BYTES = 60_754_973
SOURCE_SHA256 = "fd57acc7287c1d051b003a63b5919976ce11c2395f8af0f2212896fc2c04a03c"
GROUP = {"Less than 5": "low", "6 to 10": "low", "More than 30": "high"}
MIDDLE = {"11 to 20", "21 to 30"}
UNKNOWN = {"", "unspecified", "not applicable", "not provided", "unknown"}
FIELDS = ("group", "shannon", "country", "faith_pd")


def load_source(path):
    if path is None:
        req = Request(SOURCE, headers={"User-Agent": "American-Gut-manuscript-reanalysis/1.0"})
        with urlopen(req, timeout=120) as response:
            raw = response.read(SOURCE_BYTES + 1)
    else:
        raw = path.read_bytes()
    if len(raw) != SOURCE_BYTES or hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("Source file differs from the fixed American Gut manuscript snapshot.")
    return raw


def country_group(value):
    if value.casefold() in UNKNOWN:
        return "unknown"
    return {"USA": "US", "United Kingdom": "UK"}.get(value, "other")


def preprocess(raw):
    records = csv.DictReader(io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8", newline=""), delimiter="\t")
    required = {"#SampleID", "host_subject_id", "host_taxid", "body_site", "types_of_plants",
                "country", "shannon_1250", "faiths_pd_1250"}
    if not required.issubset(records.fieldnames or []):
        raise ValueError("The required donor, diet, sampling-site or outcome columns are missing.")
    sample_ids, donor_ids = set(), set()
    answers, sites = Counter(), Counter()
    absent_outcome = 0
    selected = []
    for r in records:
        sample, donor = r["#SampleID"], r["host_subject_id"]
        if (not sample or donor.casefold() in UNKNOWN or sample in sample_ids or donor in donor_ids):
            raise ValueError("Expected a single specimen with a distinct sample and donor identifier per row.")
        sample_ids.add(sample)
        donor_ids.add(donor)
        if r["host_taxid"] != "9606" or r["body_site"] != "UBERON:feces":
            raise ValueError("The fixed manuscript cohort should contain only human stool.")
        answer = r["types_of_plants"]
        answers[answer] += 1
        if answer in MIDDLE or answer == "Unspecified":
            continue
        group = GROUP[answer]
        shannon, pd = r["shannon_1250"], r["faiths_pd_1250"]
        try:
            finite = all(math.isfinite(float(v)) for v in (shannon, pd))
        except ValueError:
            finite = False
        if not finite:
            absent_outcome += 1
            continue
        site = country_group(r["country"])
        sites[group, site] += 1
        selected.append((group, shannon, site, pd))
    selected.sort(key=lambda t: (t[0] != "low", float(t[1]), t[2], float(t[3])))
    flow = {
        "source": SOURCE,
        "sha256": SOURCE_SHA256,
        "source_bytes": len(raw),
        "deidentified_donors": len(donor_ids),
        "human_fecal_samples": len(sample_ids),
        "weekly_plant_answers": dict(sorted(answers.items())),
        "excluded_unspecified": answers["Unspecified"],
        "excluded_middle_categories": sum(answers[a] for a in MIDDLE),
        "excluded_missing_either_diversity_measure_in_extreme_groups": absent_outcome,
        "selected": len(selected),
        "groups": {g: sum(n for (key, _), n in sites.items() if key == g) for g in ("low", "high")},
        "sample_collection_country": {g: {s: sites[g, s] for s in ("US", "UK", "other", "unknown")}
                                      for g in ("low", "high")},
    }
    if (len(donor_ids) != 9511 or flow["groups"] != {"low": 1973, "high": 703}
            or len(selected) + absent_outcome + flow["excluded_middle_categories"]
            + flow["excluded_unspecified"] != len(sample_ids)):
        raise ValueError("Cohort flow differs from the verified 2018 snapshot.")
    return selected, flow


def write_atomic(path, data):
    with NamedTemporaryFile(mode="wb", dir=path.parent, prefix=path.name + ".", delete=False) as staging:
        tmp = Path(staging.name)
        staging.write(data)
    try:
        tmp.replace(path)
    finally:
        tmp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="read a local copy of the exact fixed TSV")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "data")
    args = parser.parse_args()
    rows, flow = preprocess(load_source(args.source))
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows)
    table = out.getvalue().encode()
    flow["participants_csv_sha256"] = hashlib.sha256(table).hexdigest()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    write_atomic(args.output_dir / "participants.csv", table)
    write_atomic(args.output_dir / "cohort_flow.json", (json.dumps(flow, indent=2) + "\n").encode())
    print(f"{flow['selected']} donors: {flow['groups']['low']} low, {flow['groups']['high']} high.")
    print("Country denotes where the sample was collected.")


if __name__ == "__main__":
    main()
