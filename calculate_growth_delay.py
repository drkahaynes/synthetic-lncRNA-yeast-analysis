"""Compute Gal minus Glu mean crossing times and replicate-level contrasts."""
import argparse
from utils import (read_csv, write_csv, out_arg, positive_int, group, mean,
                   crossing_values, check_unique, plate_status, sd)


def analyze(rows, min_crossings=2):
    check_unique(rows, "architecture", "RBP", "carbon", "replicate", "threshold")
    for r in rows:
        r["threshold"] = float(r["threshold"])
        r["replicate"] = int(r["replicate"])
    summary, reps = [], []
    for (a, p, q), g in sorted(group(rows, "architecture", "RBP", "threshold").items()):
        by = {c: {r["replicate"]:r for r in g if r["carbon"] == c} for c in ("Glu","Gal")}
        gv = crossing_values(by["Glu"].values())
        av = crossing_values(by["Gal"].values())
        mg, ma = mean(gv), mean(av)
        okg, oka = len(gv) >= min_crossings, len(av) >= min_crossings
        status = "evaluable" if okg and oka else "Gal insufficient" if okg else "Glu insufficient" if oka else "both insufficient"
        delta = ma-mg if okg and oka else None
        matched_values = []
        mean_glu_values = []
        for k in sorted(set(by["Glu"]) | set(by["Gal"])):
            glu, gal = by["Glu"].get(k, {}), by["Gal"].get(k, {})
            tg = float(glu["crossing_time"]) if glu.get("crossing_time") not in (None,"") else None
            ta = float(gal["crossing_time"]) if gal.get("crossing_time") not in (None,"") else None
            dm = ta-tg if delta is not None and tg is not None and ta is not None else None
            du = ta-mg if delta is not None and ta is not None else None
            if dm is not None: matched_values.append(dm)
            if du is not None: mean_glu_values.append(du)
            reps.append(dict(architecture=a,RBP=p,threshold=q,replicate=k,
                             Glu_time=tg,Gal_time=ta,Glu_mean=mg,
                             Glu_status=glu.get("crossing_status","absent"),
                             Gal_status=gal.get("crossing_status","absent"),
                             Glu_plate=glu.get("plate",""),Gal_plate=gal.get("plate",""),
                             plate_status=plate_status(glu.get("plate"),gal.get("plate")),
                             deltaT_matched=dm,deltaT_mean_glu=du,condition_status=status))
        summary.append(dict(architecture=a,RBP=p,threshold=q,
                            Glu_recorded=sum(r["curve_status"]=="complete" for r in by["Glu"].values()),
                            Gal_recorded=sum(r["curve_status"]=="complete" for r in by["Gal"].values()),
                            Glu_crossed=len(gv),Gal_crossed=len(av),Glu_mean=mg,Gal_mean=ma,
                            Glu_SD=sd(gv),Gal_SD=sd(av),deltaT=delta,status=status,
                            n_matched=len(matched_values),matched_mean=mean(matched_values),
                            matched_SD=sd(matched_values),n_mean_glu=len(mean_glu_values)))
    return summary,reps


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",help="threshold_crossings.csv from calculate_threshold_crossing.py")
    out_arg(p)
    p.add_argument("--min-crossings",type=positive_int,default=2)
    a=p.parse_args()
    summary,reps=analyze(read_csv(a.input),a.min_crossings)
    write_csv(a.out/"deltaT_summary.csv",summary)
    write_csv(a.out/"deltaT_replicates.csv",reps)


if __name__=="__main__":
    main()
