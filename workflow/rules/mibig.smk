# rules/mibig.smk
#
# MIBiG 4.0 reference: download the GenBank archive and vectorize it with the same
# BiG-SLiCE models used for the query families. Shared by all families.

rule download_mibig:
    output:
        directory("resources/mibig/mibig_gbk_4.0"),
    log:
        "logs/download_mibig.log",
    shell:
        """
        set -euo pipefail
        mkdir -p resources/mibig
        curl -sSfL --retry 3 -o resources/mibig/mibig_gbk_4.0.tar.gz \
            https://dl.secondarymetabolites.org/mibig/mibig_gbk_4.0.tar.gz 2> {log}
        tar -xzf resources/mibig/mibig_gbk_4.0.tar.gz -C resources/mibig
        rm resources/mibig/mibig_gbk_4.0.tar.gz
        """


rule vectorize_mibig:
    input:
        gbks="resources/mibig/mibig_gbk_4.0",
        models="resources/bigslice_models",
    output:
        "resources/mibig/mibig_bigslice_features.tsv",
    threads: 16
    conda:
        "../envs/bigslice.yml"
    log:
        "logs/vectorize_mibig.log",
    shell:
        """
        python {workflow.basedir}/scripts/mibig_vectorize_bgcs.py \
            -a {input.gbks} --program_db_folder {input.models} \
            --output_tsv {output} &> {log}
        """
