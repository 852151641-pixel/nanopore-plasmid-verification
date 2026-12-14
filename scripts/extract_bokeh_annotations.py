#!/usr/bin/env python3
"""Extract the SnapGene-style annotation table embedded in a company Bokeh plasmid map HTML.

Company nanopore batches usually ship `<sample>.1_全质粒图谱.html`. Inside is a Bokeh
`application/json` blob whose ColumnDataSources carry the SnapGene annotation table:
   Feature / Type / qstart / qend / sframe / length / pident / sseqid / Description
Coordinates are **0-based, half-open, and always on the plus strand** of the COMPANY's
reference frame (origin arbitrary, often inside 35S). Verified 2026-11 on TSM<batch-id>:
`length` == qend - qstart for all 24 features (including origin-crossing ones such as
2μ ori 3828..4993 len=1165), and slicing the assembly 0-based half-open matched the design
file 24/24 at 100% identity. Negative-strand features (sframe=-1) still give a PLUS-strand
window -> slice the window, then reverse_complement to get the element sequence.
(An older revision of this docstring claimed 1-based; that was wrong.)

Usage:
    python3 extract_bokeh_annotations.py <map.html> [-o out.json] [--tsv]

Output: {"<sample>": [ {name, type, qstart, qend, sframe, length, pident, sseqid, desc}, ... ]}
Notes:
  * same feature may appear twice (normal + origin-crossing); duplicates are dropped.
  * pident == 100 means SnapGene library hit -> coordinates are trustworthy.
  * `__ndarray__` fields are base64; plain list fields are used as-is.
"""
import argparse
import base64
import glob
import json
import os
import re
import sys

import numpy as np


def decode(v):
    """Bokeh serialises numpy arrays as {'__ndarray__': b64, 'dtype':..., 'shape':...}."""
    if isinstance(v, dict) and "__ndarray__" in v:
        raw = base64.b64decode(v["__ndarray__"])
        return np.frombuffer(raw, dtype=np.dtype(v["dtype"])).reshape(v["shape"]).ravel().tolist()
    return v


def load_bokeh_json(html_path):
    s = open(html_path, encoding="utf-8", errors="replace").read()
    m = re.search(r'<script type="application/json"[^>]*>(.*?)</script>', s, re.S)
    if not m:
        raise SystemExit("no bokeh JSON block found in %s" % html_path)
    doc = json.loads(m.group(1))
    return doc[list(doc.keys())[0]]


def sample_name(html_path):
    base = os.path.basename(html_path)
    return base.split("_")[0] if "_" in base else os.path.splitext(base)[0]


def extract(html_path):
    fig = load_bokeh_json(html_path)
    seen, feats = set(), []
    for ref in fig["roots"]["references"]:
        ds = (ref.get("attributes") or {}).get("data") or {}
        if "Feature" not in ds:
            continue
        names = ds["Feature"]
        n = len(names)
        cols = {}
        for k in ("Type", "qstart", "qend", "sframe", "length", "pident", "sseqid", "Description"):
            if k in ds:
                cols[k] = decode(ds[k])
        for i in range(n):
            rec = dict(
                name=names[i],
                type=(cols.get("Type") or [""] * n)[i],
                qstart=float((cols.get("qstart") or [0] * n)[i]),
                qend=float((cols.get("qend") or [0] * n)[i]),
                sframe=int((cols.get("sframe") or [1] * n)[i]),
                length=int((cols.get("length") or [0] * n)[i]),
                pident=float((cols.get("pident") or [0] * n)[i]),
                sseqid=(cols.get("sseqid") or [""] * n)[i],
                desc=((cols.get("Description") or [""] * n)[i])[:200],
            )
            key = (rec["name"], rec["qstart"], rec["qend"])
            if key in seen:
                continue
            seen.add(key)
            feats.append(rec)
    return feats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("html", nargs="+", help="one or more *_全质粒图谱.html files (globs ok)")
    ap.add_argument("-o", "--out", default="company_features.json")
    ap.add_argument("--tsv", action="store_true", help="also print a TSV table to stdout")
    a = ap.parse_args()

    paths = []
    for pat in a.html:
        hits = glob.glob(pat)
        paths.extend(hits if hits else [pat])

    out = {}
    for p in paths:
        feats = extract(p)
        out[sample_name(p)] = feats
        print("%-10s %d features  (%s)" % (sample_name(p), len(feats), os.path.basename(p)), file=sys.stderr)

    with open(a.out, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print("wrote %s" % a.out, file=sys.stderr)

    if a.tsv:
        for smp, feats in out.items():
            print("#%s" % smp)
            print("name\ttype\tstart\tend\tlen\tstrand\tpident\tdesc")
            for f in sorted(feats, key=lambda x: x["qstart"]):
                print("%s\t%s\t%d\t%d\t%d\t%s\t%.1f\t%s" % (
                    f["name"], f["type"], int(f["qstart"]), int(f["qend"]), f["length"],
                    "+" if f["sframe"] > 0 else "-", f["pident"], f["desc"]))


if __name__ == "__main__":
    main()
