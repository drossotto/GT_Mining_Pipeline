# rules/ncbi_download.smk
# Choose one assembly per seed UniProt ID, download those assemblies from
# NCBI with the `datasets` CLI, and lay out each genome's FASTA + GFF3 for antiSMASH.

# config keys used here: family, assemblies_list (optional)

GEN = f"resources/{FAMILY}/genomes"
GEN_LOGS = f"logs/{FAMILY}/ncbi_download"
ASSEMBLIES = config.get("assemblies_list", f"{GEN}/assemblies.txt")


rule map_uniprot_to_assemblies:
    input:
        prot_map=f"resources/{FAMILY}/id_mapping/uniprot_to_genbank_prot.tsv",
        ipg=f"resources/{FAMILY}/id_mapping/{FAMILY}_ipg.tsv",
        seeds=f"resources/{FAMILY}/id_mapping/seed_uniprot_ids.txt",
    output:
        f"{GEN}/uniprot_to_assembly.tsv",
    conda:
        "../envs/pandas.yml"
    log:
        f"{GEN_LOGS}/map_uniprot_to_assemblies.log",
    shell:
        """
        python {workflow.basedir}/scripts/uniprot_to_ncbi_assemblies.py \
            --prot-map {input.prot_map} --ipg {input.ipg} --seeds {input.seeds} \
            -o {output} 2> {log}
        """


rule list_assemblies:
    input:
        f"{GEN}/uniprot_to_assembly.tsv",
    output:
        f"{GEN}/assemblies.txt",
    shell:
        """
        awk -F'\\t' 'NR > 1 && $5 != "" {{print $5}}' {input} | sort -u > {output}
        """


rule download_genomes:
    input:
        ASSEMBLIES,
    output:
        directory(f"{GEN}/ncbi_dataset"),
    params:
        work=f"{GEN}/download_tmp",
    conda:
        "../envs/ncbi_datasets.yml"
    log:
        f"{GEN_LOGS}/download_genomes.log",
    shell:
        """
        set -euo pipefail
        rm -rf {params.work} && mkdir -p {params.work}
        datasets download genome accession --inputfile {input} \
            --include genome,gff3 --dehydrated \
            --filename {params.work}/dehydrated.zip &> {log}
        unzip -q -o {params.work}/dehydrated.zip -d {params.work}/pkg
        datasets rehydrate --directory {params.work}/pkg &>> {log}
        mv {params.work}/pkg/ncbi_dataset {output}
        rm -rf {params.work}
        """


# One {accession}_genomic.fna + {accession}_genomic.gff pair per assembly.
# Two lists record what could not be prepared (both reported in Table S1):
#   not_retrieved.txt   requested accessions that NCBI did not return (suppressed,
#                       replaced, or a different version returned)
#   skipped_no_gff.txt  retrieved assemblies without a GFF3 annotation, which cannot be
#                       run with --genefinding-gff3
checkpoint prepare_antismash_inputs:
    input:
        dataset=f"{GEN}/ncbi_dataset",
        requested=ASSEMBLIES,
    output:
        directory(f"{GEN}/for_antismash"),
    log:
        f"{GEN_LOGS}/prepare_antismash_inputs.log",
    shell:
        """
        set -euo pipefail
        mkdir -p {output}
        : > {output}/skipped_no_gff.txt
        for d in {input.dataset}/data/GC*; do
            acc=$(basename "$d")
            fna=$(ls "$d"/*_genomic.fna 2>/dev/null | head -n 1 || true)
            gff="$d/genomic.gff"
            if [ -n "$fna" ] && [ -s "$gff" ]; then
                cp "$fna" {output}/"$acc"_genomic.fna
                cp "$gff" {output}/"$acc"_genomic.gff
            else
                echo "$acc" >> {output}/skipped_no_gff.txt
            fi
        done
        ls {input.dataset}/data | grep '^GC' | sort > {output}/.retrieved
        sort -u {input.requested} | comm -23 - {output}/.retrieved > {output}/not_retrieved.txt
        rm {output}/.retrieved
        echo "requested: $(sort -u {input.requested} | wc -l)" > {log}
        echo "not retrieved: $(wc -l < {output}/not_retrieved.txt)" >> {log}
        echo "no GFF3: $(wc -l < {output}/skipped_no_gff.txt)" >> {log}
        echo "prepared for antiSMASH: $(ls {output}/*_genomic.fna | wc -l)" >> {log}
        """
