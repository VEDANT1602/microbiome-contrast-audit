"""Check the count model independently and compare the two published validation summaries."""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import betabinom, binom

from fetch_data import ROOT
from profile_validation import (ALL_MODELS, DM, FOLDS, MC_N, READS, REPEATS, SEED,
                                expected_shannon, fit_dm, interval_decision, sample_dm,
                                stratified_folds)


def direct_mean(p, concentration):
    # Independently use the original count marginal instead of the size-biased marginal.
    counts = np.arange(1, READS+1)
    weight = -(counts/READS) * np.log2(counts/READS)
    expected = 0.
    for mass in p:
        if mass == 0 or mass == 1:
            continue
        pmf = (binom.pmf(counts, READS, mass) if concentration is None else
               betabinom.pmf(counts, READS, concentration*mass, concentration*(1-mass)))
        expected += np.dot(pmf, weight)
    return expected


def check_moments():
    for p in (np.array([.95,.04,.01,0]), np.array([.5,.125,.125,.125,.125])):
        for a in (None, .15, 11., 500.):
            assert abs(expected_shannon(p, a) - direct_mean(p, a)) < 1e-10
    sample = np.array([[950,300,0], [300,950,0], [700,550,0]])
    fitted, a = fit_dm(csr_matrix(sample))
    within = np.mean([sum(c*(c-1) for c in row)/(READS*(READS-1)) for row in sample])
    between = np.mean([np.dot(x,y)/READS**2 for i,x in enumerate(sample) for j,y in enumerate(sample) if i!=j])
    assert abs(within-(between+(1-between)/(1+a))) < 1e-12
    generated = sample_dm(np.random.default_rng(1), fitted, a, 100)
    assert np.all(generated.sum(axis=1).A1 == READS) and generated[:,2].nnz == 0
    splits = stratified_folds({g:[(str(i),i,0.) for i in range(n)] for g,n in (("low",22),("high",13))}, SEED)
    for group,n in (("low",22),("high",13)):
        times_tested = np.zeros(n,int)
        for split in splits:
            train,test = split[group]
            assert not set(train) & set(test) and len(train)+len(test)==n
            times_tested[test] += 1
        assert np.all(times_tested == FOLDS-1)


def load(directory, name):
    with (directory/("validation_"+name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def check_tables(directory, repeats):
    fits, partitions, summary, mc = (load(directory,k) for k in ("fits","partitions","summary","fixed_mc"))
    assert len(fits)==len(ALL_MODELS)*FOLDS*repeats and len(partitions)==len(ALL_MODELS)*repeats
    assert len(summary)==len(ALL_MODELS) and len(mc)==len(ALL_MODELS)*2
    for row in mc:
        assert int(row["independent_draws"]) == MC_N
        assert abs(float(row["exact_mean_bits"])-float(row["simulated_mean_bits"])) < 6*float(row["simulation_mean_se_bits"])
    for row in fits:
        error = float(row["generated_high"])-float(row["generated_low"])-float(row["reference_high"])+float(row["reference_low"])
        lo,hi = float(row["conditional_lower90"]),float(row["conditional_upper90"])
        assert abs(float(row["error"])-error)<3e-9 and abs((lo+hi)/2-error)<3e-9
        assert interval_decision(error,(hi-lo)/2)==row["decision_0_1"]
        assert int(row["n_train_low"])+int(row["n_test_low"])==1973
        assert int(row["n_train_high"])+int(row["n_test_high"])==703
        if row["model"] == DM:
            assert min(float(row["concentration_"+g]) for g in ("low","high")) > 0
    for summary_row in summary:
        model=summary_row["model"]
        current=[r for r in fits if r["model"]==model]
        folded=[r for r in partitions if r["model"]==model]
        for decision in ("outside","equivalent","inconclusive"):
            assert sum(r["decision_0_1"]==decision for r in current)==int(summary_row[decision])
        q=np.quantile([float(r["error"]) for r in current],[.025,.5,.975])
        qo=np.quantile([float(r["mean_oof_contrast_error"]) for r in folded],[.025,.5,.975])
        for val,po,suffix in zip(q,qo,("q025","median","q975")):
            assert abs(val-float(summary_row["fold_error_"+suffix])) < 2e-9
            assert abs(po-float(summary_row["oof_error_"+suffix])) < 2e-9
        for block in folded:
            fold_rows=[r for r in current if r["repeat"]==block["repeat"]]
            assert len(fold_rows)==FOLDS
            for group in ("low","high"):
                # Direct sum of all held-out donor prediction errors over the five fits.
                n=sum(int(r["n_test_"+group]) for r in fold_rows)
                total=sum(int(r["n_test_"+group])*(float(r["generated_"+group])-float(r["reference_"+group]))
                          for r in fold_rows)
                assert abs(total/n-float(block["mean_oof_"+group+"_error"]))<2e-9


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results",type=Path,default=ROOT/"results")
    parser.add_argument("--repeats",type=int,default=REPEATS)
    args=parser.parse_args()
    check_moments()
    check_tables(args.results,args.repeats)
    print("Passed count moments, direct entropy marginals, support, partition weights, intervals and decision counts.")
