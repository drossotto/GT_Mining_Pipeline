# rules/antismsah.smk

# antiSMASH 8.0 on every genome, one job per genome, run from the family's
# Apptainer image (antiSMASH with that family's custom rule added to loose.txt;
# see workflow/antismash_rules/). The local antismash_data/ folder is bound in.
# A genome that antiSMASH cannot process is recorded as "failed" rather than stopping
# the workflow. 

# config keys used here: family, antismash_image, antismash_data

AS = f"resources/{FAMILY}/antismash"
AS_LOGS = f"logs/{FAMILY}/antismash"


def antismash_samples(wildcards):
    inputs_dir = checkpoints.prepare_antismash_inputs.get().output[0]
    return glob_wildcards(f"{inputs_dir}/{{sample}}_genomic.fna").sample


rule antismash:
    input:
        fna=f"resources/{FAMILY}/genomes/for_antismash/{{sample}}_genomic.fna",
        gff=f"resources/{FAMILY}/genomes/for_antismash/{{sample}}_genomic.gff",
    output:
        status=f"{AS}/{{sample}}/status.txt",
    params:
        image=config["antismash_image"],
        data=config["antismash_data"],
        outdir=f"{AS}/{{sample}}",
    threads: 4
    resources:
        mem_mb=30000,
    log:
        f"{AS_LOGS}/{{sample}}.log",
    shell:
        """
        if bash {workflow.basedir}/scripts/run_antismash.sh \
                {params.image} {params.data} {threads} \
                {input.gff} {input.fna} {params.outdir} &> {log}; then
            echo ok > {output.status}
        else
            echo failed > {output.status}
        fi
        """


rule antismash_status_table:
    input:
        lambda wc: expand(f"{AS}/{{sample}}/status.txt", sample=antismash_samples(wc)),
    output:
        f"resources/{FAMILY}/antismash_status.tsv",
    shell:
        """
        for f in {input}; do
            printf '%s\\t%s\\n' "$(basename "$(dirname "$f")")" "$(cat "$f")"
        done > {output}
        """
