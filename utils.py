"""Shared input/output and numerical functions for yeast OD600 analysis."""
from __future__ import annotations

import argparse
import csv
import math
import re
import statistics
from dataclasses import dataclass
from pathlib import Path

SAMPLE = re.compile(r"(Glu|Gal)_KSY1([A-Za-z0-9]+)_KSY2([A-Za-z0-9]+)_r([1-9][0-9]*)")
BLANK = re.compile(r"(Glu|Gal)_noyeast_r[1-9][0-9]*")
CARBONS = ("Glu", "Gal")
DEFAULT_THRESHOLDS = [i / 10 for i in range(2, 9)]
IDENTITY = ["architecture", "RBP", "carbon", "replicate", "plate", "sample", "source", "sheet"]


@dataclass
class Curve:
    architecture: str
    RBP: str
    carbon: str
    replicate: int
    plate: str
    sample: str
    source: str
    sheet: str
    time: list[float]
    od: list[float | None]

    @property
    def status(self):
        if all(v is None for v in self.od):
            return "missing"
        return "incomplete" if any(v is None for v in self.od) else "complete"

    def identity(self):
        return {k: getattr(self, k) for k in IDENTITY}


def blank(value):
    return value is None or isinstance(value, str) and not value.strip()


def numeric(value, context):
    if blank(value):
        return None
    try:
        if isinstance(value, bool):
            raise ValueError()
        x = float(value)
        if not math.isfinite(x):
            raise ValueError()
        return x
    except (TypeError, ValueError):
        raise ValueError(f"{context}: expected finite numeric value, got {value!r}") from None


def tables(path):
    """Excel is optional; CSV is supported without third-party libraries."""
    if path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8-sig", newline="") as f:
            yield "", list(csv.reader(f))
    elif path.suffix.lower() == ".xlsx":
        try:
            from openpyxl import load_workbook
        except ImportError:
            raise SystemExit("Excel input requires openpyxl: pip install -r requirements.txt")
        wb = load_workbook(path, read_only=True, data_only=True)
        try:
            for sheet in wb:
                yield sheet.title, list(sheet.values)
        finally:
            wb.close()
    else:
        raise ValueError(f"{path}: use .csv or .xlsx")


def parse_table(rows, source, sheet, time_column=1, plate_row="auto"):
    context = f"{source}:{sheet}" if sheet else source
    while rows and all(blank(v) for v in rows[-1]):
        rows.pop()
    if len(rows) < 3:
        raise ValueError(f"{context}: need a header and at least two time points")
    jtime = time_column - 1
    if jtime < 0 or jtime >= len(rows[0]):
        raise ValueError(f"{context}: invalid time column {time_column}")
    width = max(len(r) for r in rows)
    rows = [list(r) + [None] * (width - len(r)) for r in rows]
    headers = rows[0]
    columns = []
    blanks = 0
    for j in range(jtime + 1, width):
        h = str(headers[j]).strip() if not blank(headers[j]) else ""
        if not h and all(blank(r[j]) for r in rows[1:]):
            continue
        if BLANK.fullmatch(h):
            blanks += 1
            continue
        match = SAMPLE.fullmatch(h)
        if not match:
            raise ValueError(f"{context}: invalid sample header column {j+1}: {h!r}")
        columns.append((j, h, match.groups()))
    if not columns:
        raise ValueError(f"{context}: no yeast sample columns")
    has_plate = plate_row == "yes" or (
        plate_row == "auto" and blank(rows[1][jtime])
        and any(not blank(rows[1][j]) for j, _, _ in columns)
    )
    start = 2 if has_plate else 1
    if has_plate and not blank(rows[1][jtime]):
        raise ValueError(f"{context}: plate row must have a blank time cell")
    t = [numeric(row[jtime], f"{context} row {i+1} time") for i, row in enumerate(rows[start:], start)]
    if len(t) < 2 or any(v is None for v in t):
        raise ValueError(f"{context}: at least two numeric times required; no missing time rows")
    if t[0] < 0 or any(b <= a for a, b in zip(t, t[1:])):
        raise ValueError(f"{context}: times in elapsed minutes must increase strictly and be nonnegative")
    result = []
    for j, h, (carbon, rbp, arch, rep) in columns:
        od = [numeric(row[j], f"{context} row {i+1} {h}") for i, row in enumerate(rows[start:], start)]
        plate = str(rows[1][j]).strip() if has_plate and not blank(rows[1][j]) else ""
        result.append(Curve(arch, rbp, carbon, int(rep), plate, h, source, sheet, t, od))
    return result, blanks


def read_curves(paths, time_column=1, plate_row="auto"):
    curves = []
    seen = set()
    for path in paths:
        path = Path(path)
        for sheet, rows in tables(path):
            items, blanks = parse_table(rows, str(path), sheet, time_column, plate_row)
            if blanks:
                print(f"{path}:{sheet}: ignored {blanks} no-yeast blank columns")
            for curve in items:
                key = (curve.architecture, curve.RBP, curve.carbon, curve.replicate)
                if key in seen:
                    raise ValueError(f"Duplicate sample {curve.sample}; resolve repeated runs before analysis.")
                seen.add(key)
                curves.append(curve)
    if not curves:
        raise ValueError("No input samples.")
    return curves


def crossing(t, y, theta):
    """Return (first crossing time, crossing status); no extrapolation."""
    if y[0] >= theta:
        return t[0], "at_or_above_initial"
    for i in range(1, len(y)):
        if y[i-1] < theta <= y[i]:
            return t[i-1] + (theta-y[i-1])*(t[i]-t[i-1])/(y[i]-y[i-1]), "crossed"
    return None, "not_reached"


def auc(t, y):
    return sum((y[i]+y[i+1])*(t[i+1]-t[i])/2 for i in range(len(t)-1))


def mean(values):
    return statistics.mean(values) if values else None


def sd(values):
    return statistics.stdev(values) if len(values) >= 2 else None


def group(rows, *keys):
    result = {}
    for r in rows:
        result.setdefault(tuple(r[k] for k in keys), []).append(r)
    return result


def write_csv(path, rows, fields=None):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    if fields is None:
        if not rows:
            raise ValueError(f"No output records for {path}")
        fields = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"{path}: {len(rows)} rows")


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def raw_args(parser):
    parser.add_argument("inputs", nargs="+", type=Path, help="CSV or XLSX files from one experiment")
    parser.add_argument("--time-column", type=int, default=1,
                        help="1-based elapsed-minutes column (default 1; legacy screen workbooks: 2)")
    parser.add_argument("--plate-row", choices=["auto", "yes", "no"], default="auto",
                        help="optional plate row beneath header; auto recognizes blank time + plate metadata")
    out_arg(parser)


def out_arg(parser):
    parser.add_argument("--out", type=Path, required=True, help="output directory")


def positive_int(value):
    x = int(value)
    if x < 1:
        raise argparse.ArgumentTypeError("must be at least 1")
    return x


def nonnegative_number(value):
    x = float(value)
    if not math.isfinite(x) or x < 0:
        raise argparse.ArgumentTypeError("must be a finite nonnegative number")
    return x


def crossing_values(rows):
    return [float(r["crossing_time"]) for r in rows if not blank(r["crossing_time"])]


def plate_status(glu, gal):
    if not glu or not gal:
        return "missing_label_or_plate"
    return "same_plate" if glu == gal else "different_plates"


def replicate_number(r):
    return int(r["replicate"])


def strain_pairs(rows, *extra):
    """Return observed strain keys (including empty replicate slots)."""
    return sorted(group(rows, "architecture", "RBP", *extra))


def check_unique(rows, *keys):
    groups = group(rows, *keys)
    if any(len(v) != 1 for v in groups.values()):
        raise ValueError(f"Duplicate input rows for key {keys}")
    return {k: v[0] for k, v in groups.items()}
