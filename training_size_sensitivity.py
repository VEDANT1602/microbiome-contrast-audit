"""Conventional five-fold cross-fitting on the locked first donor partition."""

import argparse
from pathlib import Path

import numpy as np

from fetch_data import ROOT, SOURCE, load_source
from profile_audit import BIOM_NAME, GROUPS, READS, entropy_terms, expected_terms, load_profiles, select
from profile_validation import ALL_MODELS, SEED, evaluate_fold, partition_diagnostics, stratified_folds, write_table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"results")
    args = parser.parse_args()
    metadata = load_source(args.source_dir/SOURCE.rsplit("/",1)[1] if args.source_dir else None)
    ids, profiles = load_profiles(args.source_dir/BIOM_NAME if args.source_dir else None)
    selected = select(metadata, ids)
    terms = entropy_terms()
    entropy = np.add.reduceat(terms[profiles.data], profiles.indptr[:-1])
    donor_terms = expected_terms(np.arange(READS+1)/READS, terms)
    expected = np.add.reduceat(donor_terms[profiles.data], profiles.indptr[:-1])
    folds = stratified_folds(selected, SEED)
    comparisons = []
    for policy in ("train_one_fifth", "train_four_fifths"):
        fits = []
        for i, original in enumerate(folds):
            candidate = original if policy == "train_one_fifth" else {g:(test, train) for g,(train,test) in original.items()}
            rows, _ = evaluate_fold(profiles,entropy,expected,terms,donor_terms,candidate,0,i,False)
            fits.extend(rows)
        for diagnostic in partition_diagnostics(fits):
            model = diagnostic["model"]
            rows = [r for r in fits if r["model"]==model]
            result = dict(training_policy=policy, model=model)
            for group in GROUPS:
                n = [r["n_train_"+group] for r in rows]
                result["min_train_"+group], result["max_train_"+group] = min(n), max(n)
                result["oof_mean_"+group+"_error"] = diagnostic["mean_oof_"+group+"_error"]
            result["oof_mean_contrast_error"] = diagnostic["mean_oof_contrast_error"]
            result["folds_equivalent"] = sum(r["decision_0_1"]=="equivalent" for r in rows)
            result["folds_outside"] = sum(r["decision_0_1"]=="outside" for r in rows)
            result["folds_inconclusive"] = sum(r["decision_0_1"]=="inconclusive" for r in rows)
            comparisons.append(result)
    if len(comparisons) != len(ALL_MODELS)*2:
        raise AssertionError("Incomplete training-size comparison.")
    args.output_dir.mkdir(parents=True,exist_ok=True)
    write_table(args.output_dir/"validation_training_sensitivity.csv",comparisons)
    print("Compared the two complementary training sizes on identical fold memberships.")


if __name__ == "__main__":
    main()
