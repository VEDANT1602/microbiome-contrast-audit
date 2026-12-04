"""Reproduce the empirical operating curves, planning examples and the observed-mix repeat."""
import argparse
from math import floor, sqrt
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binom, binomtest, t

from analyze import MARGINS, ROOT, SEED, groups, observations, simulate, write_csv
from planner import plan


def decisions(error, width, margin):
    left, right = error-width, error+width
    inside = (left > -margin) & (right < margin)
    below, above = right < -margin, left > margin
    return inside, below, above


def operating_rows(low, high, reps):
    contrast = high.mean() - low.mean()
    rows = []
    for total in (700,2800):
        for alloc, share in (("balanced",.5),("observed_mix",len(high)/(len(low)+len(high)))):
            nh = round(total*share)
            draw, width = simulate(low, high, total-nh, nh, reps, [SEED,total,nh])
            centered = contrast-draw
            for m in MARGINS:
                grid = set(np.round(np.linspace(-.30,.30,121),4))
                anchors = {-contrast:"erased",-contrast/2:"half_contrast",-m:"lower_boundary",
                           0.:"matched",m:"upper_boundary"}
                for d in sorted(grid.union(anchors)):
                    inside, below, above = (int(x.sum()) for x in decisions(centered+d,width,m))
                    outside = below+above
                    rows.append(dict(total=total,n_low=total-nh,n_high=nh,allocation=alloc,
                                     tolerance=m,discrepancy=d,scenario=anchors.get(d,"grid"),
                                     equivalent=inside,outside=outside,below=below,above=above,
                                     inconclusive=reps-inside-outside,replicates=reps))
    return rows


def planning_examples(low, high):
    sd = (low.std(ddof=1),high.std(ddof=1))
    rows = []
    for m in MARGINS:
        for share in (.5,len(high)/(len(low)+len(high))):
            for count,claim,scope in ((1,"conjunction","per-contrast"),(5,"conjunction","all"),
                                      (5,"separate","per-contrast"),(5,"separate","all")):
                rows.append(plan(*sd,m,share_high=share,contrasts=count,claim=claim,power_scope=scope))
    for standardized in (.05,.10,.20,.40):
        rows.append(plan(1.,1.,standardized))
    return rows


def repeat_decisions(low, high, reps, seed, population):
    """Pair n_high=floor and ceil by dropping the last recruit from one arm.

    With normal populations, group means and variances have independent normal and
    scaled chi-squared distributions. Sampling n-1 plus one validates both adjacent
    allocations with common participants. Source variances use ddof=0 in those draws.
    Empirical panels independently resample the two centered fixed distributions.
    """
    total=2800
    small_high = floor(total*len(high)/(len(low)+len(high)))
    counts=(total-small_high, small_high+1)
    rng=np.random.Generator(np.random.Philox(seed))
    centered=(low-low.mean(),high-high.mean())
    SD=[x.std(ddof=0) for x in centered]
    if population=="normal_rounded_sd":
        SD=[round(x.std(ddof=1),3) for x in centered]
    hits=[0,0]
    crossed=[0,0]
    for start in range(0,reps,96):
        size=min(96,reps-start)
        moments=[]
        for values,n,sigma in zip(centered,counts,SD):
            if population=="empirical":
                x=values[rng.integers(0,len(values),size=(size,n))]
                mean=x[:,:-1].mean(axis=1)
                ss=x[:,:-1].var(axis=1,ddof=1)*(n-2)
                last=x[:,-1]
            else:
                mean=rng.normal(0.,sigma/sqrt(n-1),size)
                ss=sigma**2*rng.chisquare(n-2,size)
                last=rng.normal(0.,sigma,size)
            diff=last-mean
            moments.append(((mean,ss/(n-2)),(mean+diff/n,(ss+diff**2*(n-1)/n)/(n-1))))
        events=[]
        for i,nh in enumerate((small_high,small_high+1)):
            nl=total-nh
            ml,vl=moments[0][1-i]
            mh,vh=moments[1][i]
            a,b=vl/nl,vh/nh
            df=(a+b)**2/(a*a/(nl-1)+b*b/(nh-1))
            width=t.isf(.05,df)*np.sqrt(a+b)
            events.append(decisions(ml-mh,width,.10)[0])
            hits[i]+=np.count_nonzero(events[i])
        crossed[0]+=np.count_nonzero(events[0] & ~events[1])
        crossed[1]+=np.count_nonzero(events[1] & ~events[0])
    return hits,crossed


def count_interval(hits, reps):
    limits=binomtest(int(hits),reps).proportion_ci(.95,method="wilson")
    prediction=binom.interval(.95,4000,hits/reps)
    return dict(mc95_lower=limits.low,mc95_upper=limits.high,
                predicted_4000_lower=int(prediction[0]),predicted_4000_upper=int(prediction[1]))


def precision_rows(low,high,reps):
    rows,paired,summary=[],[],[]
    fraction=len(high)/(len(low)+len(high))
    nh0=floor(2800*fraction)
    for method in ("empirical","normal_empirical_sd","normal_rounded_sd"):
        for seed in (864298,401733):
            hits,(lost,gained)=repeat_decisions(low,high,reps,seed,method)
            for i,count in enumerate(hits):
                nh=nh0+i
                p=count/reps
                rows.append(dict(population=method,seed=seed,n_low=2800-nh,n_high=nh,
                                 equivalent=count,replicates=reps,rate=p,
                                 **count_interval(count,reps)))
            difference=(gained-lost)/reps
            se=sqrt(max(0.,((gained+lost)/reps-difference**2)/(reps-1)))
            paired.append(dict(population=method,seed=seed,replicates=reps,
                               smaller_n_high=nh0,larger_n_high=nh0+1,
                               gain=gained,loss=lost,rate_difference=difference,mcse=se))
        for nh in (nh0,nh0+1):
            hits=sum(r["equivalent"] for r in rows if r["population"]==method and r["n_high"]==nh)
            summary.append(dict(population=method,n_low=2800-nh,n_high=nh,
                                equivalent=hits,replicates=2*reps,rate=hits/(2*reps),
                                **count_interval(hits,2*reps)))
    return rows,paired,summary


def draw_figure(rows,path):
    fig,axes=plt.subplots(1,2,figsize=(9.1,3.5),sharex=True,sharey=True)
    series=(("equivalent","Equivalent","#0c7167","-"),("outside","Outside","#a54a1a","--"),
            ("inconclusive","Inconclusive","#485367",":"))
    for ax,total in zip(axes,(700,2800)):
        sel=[r for r in rows if r["total"]==total and r["allocation"]=="balanced" and r["tolerance"]==.1]
        x=[r["discrepancy"] for r in sel]
        ax.axvspan(-.10,.10,color="#e4f1ee",zorder=0)
        for bound in (-.1,.1):
            ax.axvline(bound,color="#7c8d88",linewidth=.75,zorder=0)
        for field,label,color,style in series:
            ax.plot(x,[100*r[field]/r["replicates"] for r in sel],color=color,
                    linestyle=style,linewidth=2.15,label=label)
        for r in sel:
            if r["scenario"] in ("half_contrast","erased"):
                ax.scatter(r["discrepancy"],100*r["outside"]/r["replicates"],color=series[1][2],
                           marker="s" if r["scenario"]=="half_contrast" else "o",s=27,zorder=5)
        ax.set(title=f"{total:,} participants",xlim=(-.305,.305),ylim=(-3,103),
               xticks=(-.3,-.2,-.1,0,.1,.2,.3),yticks=(0,25,50,75,100))
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(labelsize=9)
    axes[0].set_ylabel("Audit panels (%)")
    fig.supxlabel("True discrepancy, synthetic minus reference (bits)",y=.125,fontsize=10)
    from matplotlib.lines import Line2D
    handles,labels=axes[0].get_legend_handles_labels()
    for marker,label in (("o","Erased"),("s","Halved")):
        handles.append(Line2D([],[],color=series[1][2],linestyle="none",marker=marker,markersize=5))
        labels.append(label)
    fig.legend(handles,labels,ncol=5,loc="lower center",frameon=False,fontsize=9,
               columnspacing=1.5,handlelength=2.5)
    fig.subplots_adjust(left=.085,right=.985,top=.91,bottom=.29,wspace=.12)
    fig.savefig(path,dpi=210,facecolor="white")
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input",type=Path,default=ROOT/"data/participants.csv")
    parser.add_argument("--output",type=Path,default=ROOT/"results")
    parser.add_argument("--curve-replicates",type=int,default=4000)
    parser.add_argument("--repeat-replicates",type=int,default=50000,help="Per population and independent seed")
    args=parser.parse_args()
    if min(args.curve_replicates,args.repeat_replicates)<2:
        parser.error("At least two replicates are required.")
    low,high=groups(observations(args.input),"shannon")
    args.output.mkdir(parents=True,exist_ok=True)
    rows=operating_rows(low,high,args.curve_replicates)
    write_csv(args.output/"operating_curve.csv",rows)
    draw_figure(rows,args.output/"operating_curve.png")
    write_csv(args.output/"planning_examples.csv",planning_examples(low,high))
    repeat,paired,summary=precision_rows(low,high,args.repeat_replicates)
    write_csv(args.output/"observed_mix_repeat.csv",repeat)
    write_csv(args.output/"observed_mix_rounding.csv",paired)
    write_csv(args.output/"observed_mix_summary.csv",summary)
    print(f"{len(rows)} curve points, {len(repeat)} independent-seed and allocation cells, {len(paired)} paired rounding estimates.")


if __name__=="__main__":
    main()
