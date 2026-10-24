# rules/detection.smk

# Keep the antiSMASH regions that contain a seed (PF06722) protein.
# All CDS translations from the region GenBank files form a DIAMOND database; the seed
# proteins are searched against it (>= 90% identity, >= 90% query and subject cover,
# top hit only), and every region with a hit is retained (Methods). For PF06722 this
# gives the 850 regions that enter dereplication.

DET = f"resources/{FAMILY}/detection"
DET_LOGS = f"logs/{FAMILY}/detection"


rule extract_region_translations:
    input:
        f"resources/{FAMILY}/antismash_status.tsv",
    output:
        directory(f"{DET}/region_translations"),
    params:
        antismash_dir=f"resources/{FAMILY}/antismash",
    conda:
        "../envs/biopython.yml"
    log:
        f"{DET_LOGS}/extract_region_translations.log",
    shell:
        """
        python {workflow.basedir}/scripts/parse_antismash_results_to_translations.py \
            --antismash_dir {params.antismash_dir} --out_dir {output} &> {log}
        """


rule concatenate_region_translations:
    input:
        f"{DET}/region_translations",
    output:
        f"{DET}/region_proteins.faa",
    shell:
        """
        find {input} -name "*.faa" -exec cat {{}} + > {output}
        """


rule build_diamond_database:
    input:
        f"{DET}/region_proteins.faa",
    output:
        f"{DET}/region_proteins.dmnd",
    conda:
        "../envs/diamond.yml"
    log:
        f"{DET_LOGS}/build_diamond_database.log",
    shell:
        """
        diamond makedb --in {input} --db {output} --quiet 2> {log}
        """


rule search_seed_proteins:
    input:
        query=f"resources/{FAMILY}/sequences/seed_uniprots.faa",
        db=f"{DET}/region_proteins.dmnd",
    output:
        f"{DET}/seed_vs_regions.tsv",
    threads: 8
    conda:
        "../envs/diamond.yml"
    log:
        f"{DET_LOGS}/search_seed_proteins.log",
    shell:
        """
        diamond blastp \
            --query {input.query} --db {input.db} --out {output} \
            --outfmt 6 qseqid sseqid pident qlen slen length nident mismatch gapopen qstart qend sstart send evalue bitscore \
            --header simple \
            --id 90 --query-cover 90 --subject-cover 90 \
            --top 1 --faster \
            --threads {threads} &> {log}
        """


# Region IDs (e.g. CP003788.1.region009) are the 4th '|' field of the subject header.
rule list_detected_regions:
    input:
        f"{DET}/seed_vs_regions.tsv",
    output:
        f"{DET}/detected_regions.txt",
    shell:
        """
        awk -F'\\t' 'NR > 1 {{print $2}}' {input} | cut -d'|' -f4 | sort -u > {output}
        """
