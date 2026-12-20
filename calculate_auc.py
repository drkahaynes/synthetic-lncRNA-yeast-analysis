"""Trapezoidal integration and Gal-minus-Glu / double-delta AUC."""
import argparse
from utils import (raw_args, read_curves, write_csv, auc, mean, sd, group)


def analyze(curves):
    # Different integration windows make raw cumulative AUCs incomparable.
    windows={(c.time[0],c.time[-1]) for c in curves if c.status=="complete"}
    if len(windows)>1:
        raise ValueError("Complete curves have different observation windows; harmonize time windows before AUC contrasts.")
    records=[]
    for c in curves:
        v=auc(c.time,c.od) if c.status=="complete" else None
        records.append(dict(**c.identity(),curve_status=c.status,n_readings=sum(x is not None for x in c.od),
                            start_min=c.time[0],end_min=c.time[-1],AUC=v))
    groups=group(records,"architecture","RBP")
    stats={}
    for k,rows in groups.items():
        vals={c:[r["AUC"] for r in rows if r["carbon"]==c and r["AUC"] is not None] for c in ("Glu","Gal")}
        mg,ma=mean(vals["Glu"]),mean(vals["Gal"])
        stats[k]=dict(Glu_n=len(vals["Glu"]),Gal_n=len(vals["Gal"]),Glu_mean=mg,Gal_mean=ma,
                      Glu_SD=sd(vals["Glu"]),Gal_SD=sd(vals["Gal"]),
                      deltaAUC=ma-mg if mg is not None and ma is not None else None)
    baseline=stats.get(("none","none"),{}).get("deltaAUC")
    summary=[]; contrasts=[]
    for (a,p),rows in sorted(groups.items()):
        s=stats[a,p]; d=s["deltaAUC"]
        summary.append(dict(architecture=a,RBP=p,**s,baseline_deltaAUC=baseline,
                            double_deltaAUC=d-baseline if d is not None and baseline is not None else None))
        for r in rows:
            if r["carbon"]!="Gal": continue
            dv=r["AUC"]-s["Glu_mean"] if r["AUC"] is not None and s["Glu_mean"] is not None else None
            contrasts.append(dict(**r,Glu_mean=s["Glu_mean"],deltaAUC=dv,baseline_deltaAUC=baseline,
                                  double_deltaAUC=dv-baseline if dv is not None and baseline is not None else None))
    return records,summary,contrasts


def wide(rows,field,carbons):
    labels=sorted({x["replicate"] for x in rows})
    fields=["architecture","RBP"]+[f"{c}_r{k}" for c in carbons for k in labels]
    data=[]
    for (a,p),g in sorted(group(rows,"architecture","RBP").items()):
        lookup={(x["carbon"],x["replicate"]):x[field] for x in g}
        data.append(dict(architecture=a,RBP=p,**{
            f"{c}_r{k}":lookup.get((c,k)) for c in carbons for k in labels}))
    return data,fields


def main():
    p=argparse.ArgumentParser(description=__doc__)
    raw_args(p)
    a=p.parse_args()
    records,summary,reps=analyze(read_curves(a.inputs,a.time_column,a.plate_row))
    write_csv(a.out/"AUC_replicates.csv",records)
    write_csv(a.out/"AUC_summary.csv",summary)
    fields=list(records[0])+["Glu_mean","deltaAUC","baseline_deltaAUC","double_deltaAUC"]
    write_csv(a.out/"AUC_contrast_replicates.csv",reps,fields)
    if not any(s["baseline_deltaAUC"] is not None for s in summary):
        print("No evaluable none/none control: double-delta AUC values left blank.")
    for name,rows,field,carbons in [
        ("AUC_wide",records,"AUC",("Glu","Gal")),
        ("deltaAUC_wide",reps,"deltaAUC",("Gal",)),
        ("double_deltaAUC_wide",reps,"double_deltaAUC",("Gal",)),
    ]:
        d,f=wide(rows,field,carbons)
        write_csv(a.out/(name+".csv"),d,f)


if __name__=="__main__":
    main()
