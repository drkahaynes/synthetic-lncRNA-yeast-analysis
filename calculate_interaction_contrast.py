"""Calculate additive growth-delay interactions and descriptive categories."""
import argparse
import math
from utils import (read_csv, write_csv, out_arg, nonnegative_number, check_unique,
                   group, mean, sd)


def num(row,key):
    v=row.get(key)
    return float(v) if v not in (None,"") else None


def classify(v,cutoff):
    if v is None: return "NE"
    if v>cutoff: return "positive"
    if v<-cutoff: return "negative"
    return "near_zero"


def analyze(summary, replicates, threshold=0.4, cutoff=50, exclude=()):
    rows=[r for r in summary if float(r["threshold"])==threshold]
    if not rows:
        raise ValueError(f"No deltaT results at threshold {threshold}")
    lookup=check_unique(rows,"architecture","RBP")
    architectures=sorted({r["architecture"] for r in rows}-{ "none" })
    proteins=sorted({r["RBP"] for r in rows}-{ "none", *exclude })
    if not architectures or not proteins:
        raise ValueError("Need nonempty RNA and RBP panels for interaction analysis")
    rr=[r for r in replicates if float(r["threshold"])==threshold]
    check_unique(rr,"architecture","RBP","replicate")
    grouped=group(rr,"architecture","RBP")
    detail=[]; reps=[]
    for a in architectures:
        for p in proteins:
            keys=[(a,p),(a,"none"),("none",p),("none","none")]
            control=[lookup.get(k,{}) for k in keys]
            vals=[num(x,"deltaT") for x in control]
            missing=[f"{label}:{row.get('status','absent')}" for label,row,v in zip(
                ["combination","RNA_only","fusion_only","baseline"],control,vals) if v is None]
            expected=vals[1]+vals[2]-vals[3] if all(v is not None for v in vals[1:]) else None
            interaction=vals[0]-expected if expected is not None and vals[0] is not None else None
            approx_se=None
            if interaction is not None:
                terms=[]
                for row in control:
                    for c in ["Glu","Gal"]:
                        s=num(row,c+"_SD"); n=num(row,c+"_crossed")
                        if s is not None and n is not None and n>=2:
                            terms.append(s*s/n)
                if len(terms)==8:
                    approx_se=math.sqrt(sum(terms))
            matched=[]; allgal=[]
            for r in sorted(grouped.get((a,p),[]),key=lambda x:int(x["replicate"])):
                dm,du=num(r,"deltaT_matched"),num(r,"deltaT_mean_glu")
                im=dm-expected if dm is not None and interaction is not None else None
                iu=du-expected if du is not None and interaction is not None else None
                if im is not None: matched.append(im)
                if iu is not None: allgal.append(iu)
                reps.append(dict(architecture=a,RBP=p,threshold=threshold,replicate=int(r["replicate"]),
                                 Glu_time=num(r,"Glu_time"),Gal_time=num(r,"Gal_time"),
                                 Glu_plate=r["Glu_plate"],Gal_plate=r["Gal_plate"],
                                 plate_status=r["plate_status"],deltaT_matched=dm,deltaT_mean_glu=du,
                                 RNA_only=vals[1],fusion_only=vals[2],baseline=vals[3],expected=expected,
                                 I_matched=im,I_mean_glu=iu,
                                 status="; ".join(missing) if missing else "evaluable"))
            detail.append(dict(architecture=a,RBP=p,threshold=threshold,
                               observed=vals[0],RNA_only=vals[1],fusion_only=vals[2],baseline=vals[3],
                               expected=expected,interaction=interaction,
                               status="; ".join(missing) if missing else "evaluable",
                               category=classify(interaction,cutoff),cutoff_min=cutoff,
                               approx_SE=approx_se,n_matched=len(matched),matched_mean=mean(matched),
                               matched_SD=sd(matched),n_mean_glu=len(allgal),mean_glu_mean=mean(allgal)))
    counts=[]
    for a in architectures:
        cats=[x["category"] for x in detail if x["architecture"]==a]
        counts.append(dict(architecture=a,positive=cats.count("positive"),near_zero=cats.count("near_zero"),
                           negative=cats.count("negative"),non_evaluable=cats.count("NE"),total=len(cats),
                           cutoff_min=cutoff))
    return detail,reps,counts,architectures,proteins


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("summary",help="deltaT_summary.csv")
    p.add_argument("replicates",help="deltaT_replicates.csv")
    out_arg(p)
    p.add_argument("--threshold",type=nonnegative_number,default=0.4)
    p.add_argument("--cutoff",type=nonnegative_number,default=50)
    p.add_argument("--exclude-rbp",nargs="*",default=[],help="Exact RBP labels (for screen: ELAVL1 TARDBPRRM1)")
    p.add_argument("--top",type=int,default=10,help="Number of highest strictly positive I values")
    a=p.parse_args()
    if a.top<1: p.error("--top must be positive")
    d,r,c,arches,rbps=analyze(read_csv(a.summary),read_csv(a.replicates),a.threshold,a.cutoff,a.exclude_rbp)
    write_csv(a.out/"interaction_details.csv",d)
    rep_fields=["architecture","RBP","threshold","replicate","Glu_time","Gal_time","Glu_plate","Gal_plate",
                "plate_status","deltaT_matched","deltaT_mean_glu","RNA_only","fusion_only","baseline",
                "expected","I_matched","I_mean_glu","status"]
    write_csv(a.out/"interaction_replicates.csv",r,rep_fields)
    write_csv(a.out/"interaction_counts.csv",c)
    lookup={(x["architecture"],x["RBP"]):x for x in d}
    for field in ["interaction","category","status"]:
        write_csv(a.out/("interaction_matrix.csv" if field=="interaction" else f"interaction_{field}_matrix.csv"),
                  [dict(architecture=arch,**{p:lookup[arch,p][field] for p in rbps}) for arch in arches])
    # Ranking by condition-level interaction (not the potentially different matched mean).
    top=sorted([x for x in d if x["interaction"] is not None and x["interaction"]>0],
               key=lambda x:(-x["interaction"],x["architecture"],x["RBP"]))[:a.top]
    rep_lookup=group(r,"architecture","RBP")
    labels=sorted({x["replicate"] for x in r})
    fields=["architecture","RBP","interaction"]+[f"r{k}" for k in labels]
    for mode in ["matched","mean_glu"]:
        wide=[]
        for x in top:
            by={v["replicate"]:v[f"I_{mode}"] for v in rep_lookup.get((x["architecture"],x["RBP"]),[])}
            wide.append(dict(architecture=x["architecture"],RBP=x["RBP"],interaction=x["interaction"],
                             **{f"r{k}":by.get(k) for k in labels}))
        write_csv(a.out/f"top_positive_I_{mode}.csv",wide,fields)


if __name__=="__main__":
    main()
