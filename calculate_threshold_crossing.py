"""Time to first OD600 threshold crossing; per-replicate and QC tables."""
import argparse
from utils import (DEFAULT_THRESHOLDS, raw_args, read_curves, crossing, write_csv,
                   mean, sd, group, nonnegative_number)


def analyze(curves, thresholds):
    records = []
    for c in curves:
        for q in thresholds:
            t, status = (crossing(c.time, c.od, q) if c.status == "complete"
                         else (None, c.status))
            records.append(dict(**c.identity(), threshold=q, curve_status=c.status,
                                crossing_status=status, crossing_time=t,
                                start_min=c.time[0], end_min=c.time[-1],
                                n_readings=sum(v is not None for v in c.od),
                                initial_OD=c.od[0]))
    summary = []
    for (a, p, carbon, q), rows in sorted(group(records, "architecture", "RBP", "carbon", "threshold").items()):
        times = [r["crossing_time"] for r in rows if r["crossing_time"] is not None]
        ave, std = mean(times), sd(times)
        recorded = sum(r["curve_status"] == "complete" for r in rows)
        summary.append(dict(architecture=a, RBP=p, carbon=carbon, threshold=q,
                            slots=len(rows), recorded=recorded, crossed=len(times),
                            not_reached=recorded-len(times),
                            missing=sum(r["curve_status"] == "missing" for r in rows),
                            incomplete=sum(r["curve_status"] == "incomplete" for r in rows),
                            mean=ave, SD=std, CV_percent=100*std/ave if std is not None and ave else None))
    completeness = []
    for name, selected in [
        ("all", summary),
        ("fusion_only_controls", [r for r in summary if r["architecture"] == "none"]),
        ("RNA_only_controls", [r for r in summary if r["RBP"] == "none"]),
    ]:
        for (carbon, q), rows in sorted(group(selected, "carbon", "threshold").items()):
            n = sum(r["recorded"] for r in rows)
            k = sum(r["crossed"] for r in rows)
            completeness.append(dict(scope=name, carbon=carbon, threshold=q,
                                     slots=sum(r["slots"] for r in rows), recorded=n,
                                     crossed=k, percent_crossed=100*k/n if n else None))
    return records, summary, completeness


def main():
    p = argparse.ArgumentParser(description=__doc__)
    raw_args(p)
    p.add_argument("--thresholds", nargs="+", type=nonnegative_number, default=DEFAULT_THRESHOLDS)
    a = p.parse_args()
    curves = read_curves(a.inputs, a.time_column, a.plate_row)
    records, summary, completeness = analyze(curves, sorted(set(a.thresholds)))
    write_csv(a.out/"threshold_crossings.csv", records)
    write_csv(a.out/"threshold_summary.csv", summary)
    labels = sorted({r["replicate"] for r in records})
    wide = []
    for (arch, rbp, carbon, q), rows in sorted(group(
            records, "architecture", "RBP", "carbon", "threshold").items()):
        values = {r["replicate"]: r["crossing_time"] for r in rows}
        wide.append(dict(architecture=arch, RBP=rbp, carbon=carbon, threshold=q,
                         **{f"r{k}": values.get(k) for k in labels}))
    write_csv(a.out/"threshold_crossings_wide.csv", wide)
    write_csv(a.out/"threshold_completeness.csv", completeness)


if __name__ == "__main__":
    main()
