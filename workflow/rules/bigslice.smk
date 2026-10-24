# rules/bigslice.smk
#
# BiG-SLiCE feature vectors for all detected regions, before dereplication. 

BS = f"resources/{FAMILY}/bigslice"
BS_LOGS = f"logs/{FAMILY}/bigslice"


rule build_bigslice_dataset:
    input:
        regions=f"resources/{FAMILY}/detection/detected_regions.txt",
        status=f"resources/{FAMILY}/antismash_status.tsv",
    output:
        directory(f"{BS}/dataset"),
    params:
        antismash_dir=f"resources/{FAMILY}/antismash",
    log:
        f"{BS_LOGS}/build_bigslice_dataset.log",
    shell:
        """
        set -euo pipefail
        mkdir -p {output}
        find {params.antismash_dir} -name "*.region*.gbk" > {output}/.all_region_gbks
        : > {log}
        while read -r region; do
            src=$(grep -m 1 "/$region.gbk$" {output}/.all_region_gbks || true)
            if [ -z "$src" ]; then echo "missing: $region" >> {log}; continue; fi
            record=$(echo "$region" | cut -d'.' -f1-2)
            mkdir -p {output}/"$record"
            cp "$src" {output}/"$record"/
        done < {input.regions}
        rm {output}/.all_region_gbks
        echo "regions copied: $(find {output} -name '*.gbk' | wc -l)" >> {log}
        """


rule download_bigslice_models:
    output:
        directory("resources/bigslice_models"),
    conda:
        "../envs/bigslice.yml"
    log:
        "logs/download_bigslice_models.log",
    shell:
        """
        set -euo pipefail
        download_bigslice_hmmdb &> {log}
        mkdir -p {output}
        cp -r $(dirname $(which download_bigslice_hmmdb))/bigslice-models/* {output}/
        """


rule vectorize_regions:
    input:
        dataset=f"{BS}/dataset",
        models="resources/bigslice_models",
    output:
        f"{BS}/{FAMILY}_bigslice_features.tsv",
    threads: 16
    conda:
        "../envs/bigslice.yml"
    log:
        f"{BS_LOGS}/vectorize_regions.log",
    shell:
        """
        python {workflow.basedir}/scripts/vectorize_bgcs.py \
            -a {input.dataset} --program_db_folder {input.models} \
            --output_tsv {output} --num_threads {threads} &> {log}
        # regions copied into the dataset but absent from the feature matrix
        echo "regions in dataset: $(find {input.dataset} -name '*.gbk' | wc -l)" >> {log}
        echo "rows in feature matrix: $(($(wc -l < {output}) - 1))" >> {log}
        """
