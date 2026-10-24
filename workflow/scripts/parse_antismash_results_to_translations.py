#!/usr/bin/env python3

import os
import glob
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

"""
Extract all 'translation' sequences from CDS features in antiSMASH region GenBank files.

For each antiSMASH genome result directory, creates a FASTA file containing protein sequences
from all its .region*.gbk files. Headers are formatted as:
>protein_id|locus_tag|gene|region_acc|genome_acc|region_label
"""

def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract CDS translations from antiSMASH region GenBank files."
    )
    parser.add_argument(
        "--antismash_dir",
        required=True,
        help="Directory containing one or more antiSMASH genome result directories."
    )
    parser.add_argument(
        "--out_dir",
        default=None,
        help="Output directory for the resulting FASTA files. Defaults to the input directory."
    )
    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Print detailed messages for debugging."
    )
    return parser.parse_args()

def extract_translations_from_region(region_gbk, region_acc, genome_acc, verbose=False):
    proteins = []

    try:
        records = list(SeqIO.parse(region_gbk, "genbank"))
    except Exception as e:
        print(f"ERROR: Could not parse {region_gbk}: {e}")
        return proteins

    for rec in records:
        for feat in rec.features:
            if feat.type != "CDS":
                continue
            translation = feat.qualifiers.get("translation", [""])[0]
            if not translation:
                continue

            protein_id = feat.qualifiers.get("protein_id", [""])[0]
            locus_tag = feat.qualifiers.get("locus_tag", [""])[0]
            gene_name = feat.qualifiers.get("gene", [""])[0]
            product = feat.qualifiers.get("product", [""])[0]

            region_label = f"{region_acc}.gbk_region_{int(region_acc[-3:])}"

            header = "|".join([
                protein_id,
                locus_tag,
                gene_name,
                region_acc,
                genome_acc,
                region_label
            ])

            proteins.append(SeqRecord(Seq(translation), id=header, description=product))

    if verbose:
        print(f"  Parsed {len(proteins)} proteins from {region_gbk}")

    return proteins

def main():
    args = parse_args()
    in_dir = os.path.realpath(args.antismash_dir)
    out_dir = args.out_dir or in_dir

    if not os.path.exists(out_dir):
        os.makedirs(out_dir)

    result_dirs = sorted(glob.glob(os.path.join(in_dir, "*")))
    print(f"Found {len(result_dirs)} antiSMASH genome result directories")

    for i, result_dir in enumerate(result_dirs, start=1):
        genome_acc = os.path.basename(result_dir)
        region_gbks = sorted(glob.glob(os.path.join(result_dir, "*.region*.gbk")))
        if args.verbose:
            print(f"({i}/{len(result_dirs)}) {genome_acc}: {len(region_gbks)} region files")

        all_proteins = []
        for region_gbk in region_gbks:
            region_acc = os.path.basename(region_gbk).replace(".gbk", "")
            proteins = extract_translations_from_region(region_gbk, region_acc, genome_acc, args.verbose)
            all_proteins.extend(proteins)

        outfile = os.path.join(out_dir, f"{genome_acc}.asmash.faa")

        if all_proteins:
            SeqIO.write(all_proteins, outfile, "fasta")
            print(f"Wrote {len(all_proteins)} proteins to {outfile}")
        else:
            print(f"WARNING: {genome_acc} produced 0 protein translations — possibly no CDS or translation fields.")

    print("Done.")

if __name__ == "__main__":
    main()
