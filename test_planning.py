"""Check the calculator against independent power integration and the curves against Welch CIs."""
import csv
from math import sqrt
from pathlib import Path
import unittest

import numpy as np
from scipy.stats import chi2, norm, t, ttest_ind

from operating_curve import decisions
from planner import plan

ROOT=Path(__file__).resolve().parent


def read(name):
    with (ROOT/name).open(newline="",encoding="utf-8") as source:
        return list(csv.DictReader(source))


def populations():
    rows=read("data/participants.csv")
    return [np.array([float(r["shannon"]) for r in rows if r["group"]==g]) for g in ("low","high")]


def gaussian_welch_rate(nl,nh,sl,sh,points):
    """Integrate the conditional equivalence probability over two independent sample variances."""
    nodes,weights=np.polynomial.legendre.leggauss(points)
    u=(nodes+1)/2
    a=(sl**2/nl)*chi2.ppf(u,nl-1)[:,None]/(nl-1)
    b=(sh**2/nh)*chi2.ppf(u,nh-1)[None,:]/(nh-1)
    df=(a+b)**2/(a**2/(nl-1)+b**2/(nh-1))
    half=t.ppf(.95,df)*np.sqrt(a+b)
    true_se=sqrt(sl**2/nl+sh**2/nh)
    conditional=np.maximum(0,2*norm.cdf((.10-half)/true_se)-1)
    return weights@conditional@weights/4


class PlanningTests(unittest.TestCase):
    def test_integer_design_reaches_target_and_is_scale_invariant(self):
        for scope in ("per-contrast","all"):
            for claim in ("conjunction","separate"):
                def run(scale):
                    return plan(.9*scale,1.1*scale,.1*scale,.31,.8,.05,5,claim,scope)
                a,b=run(1),run(10)
                self.assertEqual((a["n_low"],a["n_high"]),(b["n_low"],b["n_high"]))
                alpha=.05 if claim=="conjunction" else .01
                se=sqrt(.9**2/a["n_low"]+1.1**2/a["n_high"])
                bound=.1-norm.isf(alpha)*se
                prob=norm.cdf(bound/ se)-norm.cdf(-bound/ se)
                self.assertGreaterEqual(prob,.96 if scope=="all" else .8)
                self.assertAlmostEqual(prob,a["approx_power_per_contrast"],places=13)
                self.assertAlmostEqual(a["continuous_total"],b["continuous_total"])
        self.assertEqual(plan(.913284815,.8762012,.1)["integer_total"],2744)
        self.assertAlmostEqual(plan(1,1,.1)["continuous_total"],4*plan(1,1,.2)["continuous_total"])
        for margin in (0,-1,float("nan")):
            with self.assertRaises(ValueError):
                plan(1,1,margin)

    def test_intervals_touching_limits_stay_inconclusive(self):
        x=np.array([0,0,1.5,1.51,-1.5,-1.51])
        flags=decisions(x,np.array([.9,1,.5,.5,.5,.5]),1)
        np.testing.assert_array_equal(np.array(flags,dtype=int),
                                      [[1,0,0,0,0,0],[0,0,0,0,0,1],[0,0,0,1,0,0]])

    def test_all_cells_and_prespecified_archive_decisions(self):
        rows=read("results/operating_curve.csv")
        self.assertEqual(len(rows),1476)
        primary=read("results/audit.csv")
        archive={(r["total"],r["allocation"],r["tolerance"],r["scenario"]):r for r in primary}
        keys=set()
        for r in rows:
            eq,out,below,above,inc,reps=[int(r[k]) for k in ("equivalent","outside","below","above","inconclusive","replicates")]
            self.assertEqual(reps,eq+out+inc)
            self.assertEqual(out,below+above)
            self.assertGreaterEqual(min(eq,below,above,inc),0)
            key=tuple(r[k] for k in ("total","allocation","tolerance","discrepancy"))
            self.assertNotIn(key,keys)
            keys.add(key)
            if r["scenario"] in ("erased","half_contrast","matched","upper_boundary"):
                ref=archive[(r["total"],r["allocation"],r["tolerance"],r["scenario"])]
                self.assertEqual([r[k] for k in ("equivalent","outside","inconclusive","replicates")],
                                 [ref[k] for k in ("equivalent","outside","inconclusive","replicates")])

    def test_independent_signed_decision_check(self):
        low,high=populations()
        target=high.mean()-low.mean()
        rows=read("results/operating_curve.csv")
        reps=4000
        for n,design in ((700,"balanced"),(2800,"balanced"),(2800,"observed_mix")):
            nh=n//2 if design=="balanced" else round(n*len(high)/(len(low)+len(high)))
            nl=n-nh
            rng=np.random.Generator(np.random.SFC64([293040,n,nh]))
            bounds=[]
            for _ in range(reps//50):
                a=rng.choice(low,size=(50,nl))
                b=rng.choice(high,size=(50,nh))
                raw=ttest_ind(b,a,axis=1,equal_var=False)
                band=raw.confidence_interval(.90)
                bounds.append(np.column_stack((band.low,band.high)))
            lower,upper=np.concatenate(bounds).T
            for r in rows:
                if int(r["total"])!=n or r["allocation"]!=design or r["scenario"]=="grid":
                    continue
                margin=float(r["tolerance"])
                candidate=target+float(r["discrepancy"])
                lo,hi=candidate-upper,candidate-lower
                for key,indicator in (("equivalent",(lo>-margin)&(hi<margin)),
                                      ("below",hi < -margin),("above",lo > margin)):
                    p,q=indicator.mean(),int(r[key])/int(r["replicates"])
                    pooled=(p+q)/2
                    bound=5.5*sqrt(2*pooled*(1-pooled)/reps)+3/reps
                    self.assertLessEqual(abs(p-q),bound,(key,n,r["scenario"],margin))

    def test_reconciliation_against_gaussian_quadrature_and_paired_counts(self):
        low,high=populations()
        bounded={g:[a.std(ddof=0) for a in (low,high)] for g in ("normal_empirical_sd",)}
        bounded["normal_rounded_sd"]=[round(a.std(ddof=1),3) for a in (low,high)]
        repeats=read("results/observed_mix_repeat.csv")
        pairs=read("results/observed_mix_rounding.csv")
        summed=read("results/observed_mix_summary.csv")
        self.assertEqual((len(repeats),len(pairs),len(summed)),(12,6,6))
        for row in pairs:
            data=[r for r in repeats if (r["population"],r["seed"])==(row["population"],row["seed"])]
            counts=[int(r["equivalent"]) for r in sorted(data,key=lambda r:int(r["n_high"]))]
            self.assertEqual(counts[1]-counts[0],int(row["gain"])-int(row["loss"]))
        for row in summed:
            pop,nh=row["population"],int(row["n_high"])
            group=[r for r in repeats if r["population"]==pop and int(r["n_high"])==nh]
            self.assertEqual(len({r["seed"] for r in group}),2)
            self.assertEqual(int(row["equivalent"]),sum(int(r["equivalent"]) for r in group))
            self.assertEqual(int(row["replicates"]),sum(int(r["replicates"]) for r in group))
            if nh==736 and pop=="empirical":
                self.assertLessEqual(int(row["predicted_4000_lower"]),2652)
                self.assertGreaterEqual(int(row["predicted_4000_upper"]),2737)
            if pop in bounded:
                args=(2800-nh,nh,*bounded[pop])
                truth=gaussian_welch_rate(*args,32)
                self.assertLess(abs(truth-gaussian_welch_rate(*args,64)),.000011)
                p=float(row["rate"])
                self.assertLess(abs(p-truth),4*sqrt(truth*(1-truth)/int(row["replicates"])))
                print(f"Gaussian Welch integration: {pop}, n_high={nh}, P(equivalent)={truth:.6f}")


if __name__=="__main__":
    unittest.main()
