#!/usr/bin/env python

"""
Usage:
    uniprot_to_ncbi_assemblies.py --prot-map uniprot_to_genbank_prot.tsv \
        --ipg FAMILY_ipg.tsv --seeds seed_uniprot_ids.txt -o uniprot_to_assembly.tsv
"""
 
import argparse
import logging
import sys
 
import pandas as pd
 
IPG_COLUMNS = [
    "Id", "Source", "Nucleotide Accession", "Start", "Stop", "Strand",
    "Protein", "Protein Name", "Organism", "Strain", "Assembly",
]
OUT_COLUMNS = [
    "uniprot_id", "Protein", "Id", "Source", "Assembly",
    "Nucleotide Accession", "Start", "Stop", "Strand",
]
 
 
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--prot-map", required=True,
                        help="TSV from the UniProt ID mapping: uniprot_id, genbank_prot_id")
    parser.add_argument("--ipg", required=True, help="IPG table from efetch -db ipg")
    parser.add_argument("--seeds", required=True, help="Seed UniProt IDs, one per line")
    parser.add_argument("-o", "--outfile", required=True, help="Output TSV")
    args = parser.parse_args()
 
    logging.basicConfig(level=logging.INFO, stream=sys.stderr,
                        format="[%(levelname)s] %(message)s")
    log = logging.getLogger("uniprot_to_ncbi_assemblies")
 
    with open(args.seeds) as fh:
        seeds = {line.strip() for line in fh if line.strip()}
 
    prot_map = pd.read_csv(args.prot_map, sep="\t", header=None,
                           names=["uniprot_id", "genbank_prot_id"], dtype=str)
 
    # efetch is called in batches, and each batch repeats the header line.
    ipg = pd.read_csv(args.ipg, sep="\t", header=None, names=IPG_COLUMNS, dtype=str)
    ipg = ipg[ipg["Id"] != "Id"]
 
    # IPG group -> UniProt ID, then every row of those groups becomes a candidate.
    group_to_uniprot = (
        prot_map.merge(ipg, left_on="genbank_prot_id", right_on="Protein")
        [["Id", "uniprot_id"]].drop_duplicates()
    )
    candidates = ipg.merge(group_to_uniprot, on="Id").dropna(subset=["Assembly"])
 
    # One row per UniProt ID: RefSeq first, then lowest assembly accession.
    candidates["_not_refseq"] = (candidates["Source"] != "RefSeq").astype(int)
    chosen = (
        candidates.sort_values(["uniprot_id", "_not_refseq", "Assembly"], kind="mergesort")
        .drop_duplicates("uniprot_id", keep="first")
    )[OUT_COLUMNS]
 
    chosen.to_csv(args.outfile, sep="\t", index=False)
 
    n_mapped_cds = prot_map["uniprot_id"].nunique()
    n_in_ipg = group_to_uniprot["uniprot_id"].nunique()
    log.info(f"Seed UniProt IDs:                     {len(seeds)}")
    log.info(f"  mapped to >=1 GenBank CDS:          {n_mapped_cds}")
    log.info(f"  found in an IPG group:              {n_in_ipg}")
    log.info(f"  assigned an assembly:               {len(chosen)}")
    log.info(f"    of which RefSeq (GCF):            {(chosen['Source'] == 'RefSeq').sum()}")
    log.info(f"Distinct assemblies selected:         {chosen['Assembly'].nunique()}")
    log.info(f"Wrote {args.outfile}")
 
 
if __name__ == "__main__":
    main()