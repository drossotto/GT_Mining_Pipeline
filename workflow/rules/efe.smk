# rules/efe.smk
#
# Step 7: EFE models, novelty scores, density, resistance hyperplane and prioritization,
# using the efe_bgc package (`efe-bgc` command; install with `pip install -e .`).
#
# config keys used here: family, mibig_exclude (list of MIBiG ids, paper: [BGC0002977])

EFE = f"resources/{FAMILY}/efe"
MIB = "resources/mibig/efe"
EFE_LOGS = f"logs/{FAMILY}/efe"
EXCLUDE = " ".join(f"--exclude {b}" for b in config.get("mibig_exclude", []))


rule efe_prepare_mibig:
    input:
        "resources/mibig/mibig_bigslice_features.tsv",
    output:
        directory(f"{MIB}/prep"),
    conda:
        "../envs/efe.yml"
    shell:
        "efe-bgc prepare --matrix {input} --out {output}"


rule efe_train_mibig:
    input:
        f"{MIB}/prep",
    output:
        directory(f"{MIB}/model"),
    conda:
        "../envs/efe.yml"
    log:
        "logs/efe_train_mibig.log",
    shell:
        "efe-bgc train --prepared {input} --out {output} &> {log}"


rule efe_prepare_family:
    input:
        matrix=f"resources/{FAMILY}/bigslice/{FAMILY}_bigslice_features.tsv",
        mibig=f"{MIB}/prep",
    output:
        directory(f"{EFE}/prep"),
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc prepare --matrix {input.matrix} --out {output} \
            --reference-domain-map {input.mibig}/domain_to_idx.json
        """


rule efe_train_family:
    input:
        f"{EFE}/prep",
    output:
        directory(f"{EFE}/model"),
    conda:
        "../envs/efe.yml"
    log:
        f"{EFE_LOGS}/train.log",
    shell:
        "efe-bgc train --prepared {input} --out {output} &> {log}"


rule efe_score_internal:
    input:
        prep=f"{EFE}/prep",
        model=f"{EFE}/model",
    output:
        f"{EFE}/internal_novelty.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        "efe-bgc score-internal --prepared {input.prep} --model {input.model} --out {output}"


rule efe_score_reference:
    input:
        qprep=f"{EFE}/prep",
        rprep=f"{MIB}/prep",
        rmodel=f"{MIB}/model",
    output:
        scores=f"{EFE}/mibig_novelty.tsv",
        contexts=f"{EFE}/mibig_inferred_contexts.tsv",
        reference=f"{EFE}/mibig_reference_scores.tsv",
    params:
        exclude=EXCLUDE,
    conda:
        "../envs/efe.yml"
    log:
        f"{EFE_LOGS}/score_reference.log",
    shell:
        """
        efe-bgc score-reference --query-prepared {input.qprep} \
            --reference-prepared {input.rprep} --reference-model {input.rmodel} \
            {params.exclude} --out {output.scores} --contexts-out {output.contexts} \
            --reference-out {output.reference} &> {log}
        """


rule efe_embeddings:
    input:
        prep=f"{EFE}/prep",
        model=f"{EFE}/model",
    output:
        f"{EFE}/contexts.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        "efe-bgc embeddings --prepared {input.prep} --model {input.model} --out {output}"


rule efe_embeddings_mibig:
    input:
        prep=f"{MIB}/prep",
        model=f"{MIB}/model",
    output:
        f"{MIB}/contexts.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        "efe-bgc embeddings --prepared {input.prep} --model {input.model} --out {output}"


rule efe_density:
    input:
        query=f"{EFE}/mibig_inferred_contexts.tsv",
        mibig=f"{MIB}/contexts.tsv",
        mibig_prep=f"{MIB}/prep",
    output:
        family=f"{EFE}/density_vs_mibig.tsv",
        mibig=f"{MIB}/density.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc density --embeddings {input.mibig} --prepared {input.mibig_prep} \
            --with-pca-2d --out {output.mibig}
        efe-bgc density --embeddings {input.query} --reference {input.mibig} --out {output.family}
        """


rule efe_project:
    input:
        query=f"{EFE}/mibig_inferred_contexts.tsv",
        mibig=f"{MIB}/contexts.tsv",
    output:
        family=f"{EFE}/projection_on_mibig.tsv",
        mibig=f"{MIB}/projection.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc project --reference-embeddings {input.mibig} --out {output.mibig} \
            --query-embeddings {input.query} --query-out {output.family}
        """


rule efe_hyperplane:
    input:
        contexts=f"{EFE}/contexts.tsv",
        labels=f"{EFE}/arg_labels.tsv",
        keep=f"resources/{FAMILY}/dereplication/regions.txt",
    output:
        scores=f"{EFE}/arg_hyperplane.tsv",
        metrics=f"{EFE}/arg_hyperplane_metrics.json",
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc hyperplane --embeddings {input.contexts} --labels {input.labels} \
            --keep {input.keep} --out {output.scores} --metrics-out {output.metrics}
        """


rule efe_prioritize:
    input:
        internal=f"{EFE}/internal_novelty.tsv",
        reference=f"{EFE}/mibig_novelty.tsv",
        hyperplane=f"{EFE}/arg_hyperplane.tsv",
        tiers=f"{EFE}/tiers.tsv",
        keep=f"resources/{FAMILY}/dereplication/regions.txt",
    output:
        table=f"{EFE}/prioritization.tsv",
        funnel=f"{EFE}/prioritization_funnel.json",
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc prioritize --internal {input.internal} --reference {input.reference} \
            --hyperplane {input.hyperplane} --tiers {input.tiers} --keep {input.keep} \
            --out {output.table} --funnel-out {output.funnel}
        """
