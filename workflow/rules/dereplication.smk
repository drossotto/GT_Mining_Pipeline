# rules/dereplication.smk
#
# Remove copies of the same cluster deposited under several NCBI records
# (scripts/dereplicate_regions.py): GenBank/RefSeq pairs (keep GenBank), older sequence
# versions (keep latest), and regions with identical sequence under unrelated accessions.
# For PF06722 the paper reports 850 -> 770 (Methods; Methods S3).
#
# config keys used here: family, dereplicated_regions (optional)

DEREP = f"resources/{FAMILY}/dereplication"
DEREP_LOGS = f"logs/{FAMILY}/dereplication"
CURATED = config.get("dereplicated_regions")


rule dereplicate_regions:
    input:
        regions=f"resources/{FAMILY}/detection/detected_regions.txt",
        status=f"resources/{FAMILY}/antismash_status.tsv",
    output:
        regions=f"{DEREP}/computed_regions.txt",
        report=f"{DEREP}/dereplication_report.tsv",
    params:
        antismash_dir=f"resources/{FAMILY}/antismash",
    conda:
        "../envs/biopython.yml"
    log:
        f"{DEREP_LOGS}/dereplicate_regions.log",
    shell:
        """
        python {workflow.basedir}/scripts/dereplicate_regions.py \
            --regions {input.regions} --antismash-dir {params.antismash_dir} \
            --out {output.regions} --report {output.report} > {log} 2>&1
        """


rule compare_dereplication:
    input:
        computed=f"{DEREP}/computed_regions.txt",
        curated=CURATED or [],
    output:
        f"{DEREP}/computed_vs_curated.txt",
    shell:
        """
        {{
          echo "computed: $(wc -l < {input.computed})  curated: $(wc -l < {input.curated})"
          echo "only in computed:"; comm -23 <(sort {input.computed}) <(sort {input.curated})
          echo "only in curated:";  comm -13 <(sort {input.computed}) <(sort {input.curated})
        }} > {output}
        """


rule select_regions:
    input:
        computed=f"{DEREP}/computed_regions.txt",
        curated=CURATED or [],
        comparison=f"{DEREP}/computed_vs_curated.txt" if CURATED else [],
    output:
        f"{DEREP}/regions.txt",
    run:
        import shutil
        shutil.copy(input.curated if CURATED else input.computed, output[0])
