import csv
from collections import defaultdict
from math import expm1, fsum, sqrt
from pathlib import Path
from statistics import stdev

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from scipy.stats import t

out = Path("JIA/revision")
with (out / "plant_p_observations.csv").open(encoding="utf-8", newline="") as handle:
    records = list(csv.DictReader(handle))
for row in records:
    row["study_id"] = int(row["study_id"])
    row["lnRR"] = float(row["lnRR"])
retained = [row for row in records if row["retained"] == "1"]
assert len(records) == 640 and len(retained) == 485

def mean(values):
    return fsum(values)/len(values)

orders = [
    ("全株（按表字段）","Whole plant"),
    ("根","Root"),
    ("地上部","Shoot"),
    ("叶片","Leaf"),
    ("籽粒（按产量估算）","Grain")
]
def analyze(sample, label):
    stats = []
    studies = []
    for organ, display in orders:
        rows = [row for row in sample if row["organ"]==organ]
        blocks = defaultdict(list)
        for row in rows:
            blocks[row["study_id"]].append(row["lnRR"])
        estimates = [mean(y) for y in blocks.values()]
        for study, group in sorted(blocks.items()):
            studies.append(dict(Analysis=label,Organ=display,StudyID=study,Rows=len(group),
                                LnRR=mean(group),Percent=100*expm1(mean(group))))
        k = len(estimates)
        estimate = mean(estimates)
        if k>1:
            half = t.ppf(.975,k-1)*stdev(estimates)/sqrt(k)
            lo,hi = estimate-half,estimate+half
        else:
            lo=hi=None
        stats.append(dict(Analysis=label,Organ=display,Input_rows=sum(row["organ"]==organ for row in records),
                          Retained_rows=len(rows),Studies=k,LnRR=estimate,CI_lower_lnRR=lo,CI_upper_lnRR=hi,
                          Percent=100*expm1(estimate),CI_lower_percent=100*expm1(lo) if lo is not None else None,
                          CI_upper_percent=100*expm1(hi) if hi is not None else None))
    return stats, studies

primary, study_rows = analyze(retained,"Matched cross-endpoint rows counted once")
sensitivity, unfiltered = analyze(records,"All source rows")
study_checks = [(a["Organ"],a["Studies"],b["Studies"]) for a,b in zip(primary,sensitivity)]
assert all(x==y for _,x,y in study_checks)
for name,data in (("Comment_4_P_accumulation_summary.csv",primary+sensitivity),
                  ("Comment_4_P_accumulation_study_means.csv",study_rows+unfiltered)):
    with (out/name).open("w",newline="",encoding="utf-8-sig") as h:
        writer=csv.DictWriter(h,fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)
print("All rows",len(records),"after cross-endpoint match",len(retained))
for a,b in zip(primary,sensitivity):
    print(a,"all-rows estimate",b["Percent"])

plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"pdf.fonttype":42})
fig,ax = plt.subplots(figsize=(9.2,4.25),dpi=180)
fig.subplots_adjust(left=.16,right=.72,top=.78,bottom=.23)
fig.text(.16,.94,"Microbial inoculation and estimated plant P accumulation",
         fontsize=15,fontweight="bold",color="#172C38")
fig.text(.16,.88,"Study-weighted summaries by plant part", fontsize=10.5,color="#465D69")
ax.axvline(0,color="#71818B",ls=(0,(4,3)),lw=1,zorder=1)
ax.set_yticks(range(5),[display for _,display in orders])
ax.invert_yaxis()
ax.set_ylim(4.5,-.5)
ax.set_xlabel("Change in estimated P accumulation")
ax.xaxis.set_major_formatter(PercentFormatter(xmax=100,decimals=0))
ax.grid(axis="x",color="#E5EBEE",lw=.8)
ax.set_axisbelow(True)
ax.tick_params(axis="y",length=0,pad=10)
for side in ("left","right","top"):ax.spines[side].set_visible(False)
ax.spines["bottom"].set_color("#9CAAB1")
intervals=[]
for i,r in enumerate(primary):
    effect=r["Percent"]
    lo,hi=r["CI_lower_percent"],r["CI_upper_percent"]
    color="#216C84"
    if lo is not None:
        ax.errorbar(effect,i,xerr=[[effect-lo],[hi-effect]],fmt="o",markersize=6.8,
                    capsize=3.5,color=color,elinewidth=2,zorder=3)
        label=f"{effect:+.1f}% [{lo:+.1f}%, {hi:+.1f}%]"
        intervals.extend((lo,hi))
    else:
        ax.plot(effect,i,marker="D",markersize=6.2,markerfacecolor="white",
                markeredgecolor=color,markeredgewidth=1.5,zorder=3)
        label=f"{effect:+.1f}% (one study)"
        intervals.append(effect)
    trans=ax.get_yaxis_transform()
    ax.text(1.03,i-.085,label,transform=trans,va="center",fontsize=9.4,color="#213A48")
    ax.text(1.03,i+.21,f'k = {r["Retained_rows"]} ({r["Studies"]})',transform=trans,
            va="center",fontsize=8.8,color="#536C79")
low=min(0,*intervals)
high=max(0,*intervals)
margin=(high-low)*.06
ax.set_xlim(low-margin,high+margin)
ax.text(1.03,1.045,"Mean change [95% CI]",transform=ax.transAxes,fontsize=9.2,
        weight="bold",color="#213A48")
fig.text(.16,.084,"k = retained observations (studies). Intervals use the variation among study means.",
         fontsize=8.7,color="#465D69")
stem=out/"Comment_4_P_accumulation_forest"
fig.savefig(stem.with_suffix(".png"),dpi=300,bbox_inches="tight",pad_inches=.16)
fig.savefig(stem.with_suffix(".pdf"),bbox_inches="tight",pad_inches=.16)
plt.close(fig)
