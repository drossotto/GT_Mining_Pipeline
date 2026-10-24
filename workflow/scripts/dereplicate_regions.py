#!/usr/bin/env python3

"""

Outputs: the kept region IDs, and a report with one row per region saying whether it was
kept, which pass removed it, and which region it duplicates.


Usage: dereplicate_regions.py --regions detected_regions.txt --antismash-dir DIR
                              --out regions.txt --report report.tsv
"""
 
import argparse
import glob
import hashlib
import os
import re
import sys
from collections import defaultdict
 
from Bio import SeqIO
 
REGION_RE = re.compile(r"^(?P<acc>.+)\.(?P<ver>\d+)\.region(?P<num>\d+)$")
REFSEQ_RE = re.compile(r"^[A-Z]{2}_")
 
 
def parse(region):
    m = REGION_RE.match(region)
    if not m:
        raise ValueError(f"unrecognised region ID: {region}")
    acc = m["acc"]
    return {"id": region, "acc": acc, "ver": int(m["ver"]), "num": m["num"],
            "refseq": bool(REFSEQ_RE.match(acc)),
            "base": acc[3:] if acc.startswith("NZ_") else acc}
 
 
def prefer(ids, parsed):
    """GenBank over RefSeq, then sorted order."""
    return sorted(ids, key=lambda r: (parsed[r]["refseq"], r))[0]
 
 
def region_files(antismash_dir, regions):
    wanted = set(regions)
    found = {}
    for path in glob.glob(os.path.join(antismash_dir, "*", "*.region*.gbk")):
        rid = os.path.basename(path)[:-4]
        if rid in wanted:
            found.setdefault(rid, path)
    return found
 
 
def fingerprint(path):
    """SHA-1 of the region's nucleotide sequence, strand-independent."""
    rec = next(SeqIO.parse(path, "genbank"))
    fwd = str(rec.seq).upper()
    rev = str(rec.seq.reverse_complement()).upper()
    return hashlib.sha1(min(fwd, rev).encode()).hexdigest()
 
 
def content_key(path):
    rec = next(SeqIO.parse(path, "genbank"))
    organism = rec.annotations.get("organism", "")
    products = sorted(f.qualifiers.get("product", [""])[0]
                      for f in rec.features if f.type == "CDS")
    return (organism, len(products), tuple(products))
 
 
def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--regions", required=True)
    ap.add_argument("--antismash-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--report", required=True)
    args = ap.parse_args()
 
    with open(args.regions) as fh:
        regions = sorted({l.strip() for l in fh if l.strip()})
    parsed = {r: parse(r) for r in regions}
    removed = {}  # region -> (pass, kept representative)
 
    def alive():
        return [r for r in regions if r not in removed]
 
    # Pass 1: GenBank/RefSeq pairs by accession
    groups = defaultdict(list)
    for r in alive():
        p = parsed[r]
        groups[(p["base"], p["ver"], p["num"])].append(r)
    for ids in groups.values():
        if len(ids) > 1 and any(parsed[i]["refseq"] for i in ids) \
                and not all(parsed[i]["refseq"] for i in ids):
            keep = prefer(ids, parsed)
            for i in ids:
                if i != keep:
                    removed[i] = ("genbank_refseq_pair", keep)
 
    # Pass 2: sequence versions
    groups = defaultdict(list)
    for r in alive():
        p = parsed[r]
        groups[(p["acc"], p["num"])].append(r)
    for ids in groups.values():
        if len(ids) > 1:
            keep = max(ids, key=lambda i: parsed[i]["ver"])
            for i in ids:
                if i != keep:
                    removed[i] = ("older_version", keep)
 
    # Pass 3: identical sequence
    files = region_files(args.antismash_dir, regions)
    missing = [r for r in regions if r not in files]
    if missing:
        sys.exit(f"{len(missing)} region GenBank files not found, e.g. {missing[:3]}")
    groups = defaultdict(list)
    for r in alive():
        groups[fingerprint(files[r])].append(r)
    for ids in groups.values():
        if len(ids) > 1:
            keep = prefer(ids, parsed)
            for i in ids:
                if i != keep:
                    removed[i] = ("identical_sequence", keep)
 
    # Residual check
    flags = {}
    groups = defaultdict(list)
    for r in alive():
        groups[content_key(files[r])].append(r)
    for ids in groups.values():
        if len(ids) > 1:
            for i in ids:
                flags[i] = ",".join(j for j in ids if j != i)
 
    kept = alive()
    with open(args.out, "w") as fh:
        fh.write("".join(f"{r}\n" for r in kept))
    with open(args.report, "w") as fh:
        fh.write("region\tstatus\tpass\tduplicate_of\tpossible_duplicates\n")
        for r in regions:
            step, rep = removed.get(r, ("", ""))
            fh.write(f"{r}\t{'removed' if r in removed else 'kept'}\t{step}\t{rep}\t"
                     f"{flags.get(r, '')}\n")
 
    n = lambda s: sum(1 for v in removed.values() if v[0] == s)
    print(f"detected regions:              {len(regions)}")
    print(f"pass 1 GenBank/RefSeq pairs:  -{n('genbank_refseq_pair')}")
    print(f"pass 2 older versions:        -{n('older_version')}")
    print(f"pass 3 identical sequence:    -{n('identical_sequence')}")
    print(f"kept:                          {len(kept)}")
    print(f"flagged by residual check:     {len(flags)}")
 
 
if __name__ == "__main__":
    main()