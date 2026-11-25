# rules/efe.smk
#
# Step 7: EFE models, novelty scores, density, resistance hyperplane and prioritization,
# using the efe_bgc package (`efe-bgc` command; install with `pip install -e .`).
#
# config keys used here: family, mibig_exclude (list of MIBiG ids, e.g. [BGC0002977]),
# training_regions (optional; regions the family model is trained on, default: the
# dereplicated set; for PF06722, the 844 regions left after the manual removal of six
# RefSeq duplicates), arg_labels and tiers (optional; per-region RGI/CARD resistance
# labels and antiSMASH KnownClusterBlast tiers; families with both get the resistance
# hyperplane and prioritization)

EFE = f"resources/{FAMILY}/efe"
MIB = "resources/mibig/efe"
EFE_LOGS = f"logs/{FAMILY}/efe"
EXCLUDE = " ".join(f"--exclude {b}" for b in config.get("mibig_exclude", []))
DEREPLICATED = f"resources/{FAMILY}/dereplication/regions.txt"
TRAINING_REGIONS = config.get("training_regions", DEREPLICATED)
ARG_LABELS = config.get("arg_labels")
TIERS = config.get("tiers")
PRIORITIZE = bool(ARG_LABELS and TIERS)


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
        keep=TRAINING_REGIONS,
    output:
        directory(f"{EFE}/prep"),
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc prepare --matrix {input.matrix} --out {output} \
            --reference-domain-map {input.mibig}/domain_to_idx.json --keep {input.keep}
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


# Model and marginal baseline over the training regions; size bins and quantile ranks
# over the dereplicated regions.
rule efe_score_internal:
    input:
        prep=f"{EFE}/prep",
        model=f"{EFE}/model",
        rank=DEREPLICATED,
    output:
        f"{EFE}/internal_novelty.tsv",
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc score-internal --prepared {input.prep} --model {input.model} \
            --rank-regions {input.rank} --out {output}
        """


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


# Jointly inferred context vectors of the dereplicated family under the frozen MIBiG
# model, for local density and the 2-D projection (novelty scores use the per-BGC
# inference in efe_score_reference).
rule efe_infer_joint:
    input:
        qprep=f"{EFE}/prep",
        rprep=f"{MIB}/prep",
        rmodel=f"{MIB}/model",
        keep=DEREPLICATED,
    output:
        f"{EFE}/mibig_joint_contexts.tsv",
    conda:
        "../envs/efe.yml"
    log:
        f"{EFE_LOGS}/infer_joint.log",
    shell:
        """
        efe-bgc infer-joint --query-prepared {input.qprep} \
            --reference-prepared {input.rprep} --reference-model {input.rmodel} \
            --keep {input.keep} --out {output} &> {log}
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


# MIBiG density over the 2,595 BGCs with a defined novelty score (observed domains,
# BGC0002977 excluded; 2-D PCA fitted on all 2,624), for comparison with novelty; and
# over all 2,624, the reference distribution for query families. Query families:
# neighbours drawn from all 2,624 MIBiG vectors.
rule efe_density:
    input:
        query=f"{EFE}/mibig_joint_contexts.tsv",
        mibig=f"{MIB}/contexts.tsv",
        mibig_prep=f"{MIB}/prep",
    output:
        family=f"{EFE}/density_vs_mibig.tsv",
        mibig=f"{MIB}/density.tsv",
        mibig_all=f"{MIB}/density_all.tsv",
    params:
        exclude=EXCLUDE,
    conda:
        "../envs/efe.yml"
    shell:
        """
        efe-bgc density --embeddings {input.mibig} --prepared {input.mibig_prep} \
            {params.exclude} --with-pca-2d --out {output.mibig}
        efe-bgc density --embeddings {input.mibig} --out {output.mibig_all}
        efe-bgc density --embeddings {input.query} --reference {input.mibig} --out {output.family}
        """


rule efe_project:
    input:
        query=f"{EFE}/mibig_joint_contexts.tsv",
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
        labels=ARG_LABELS or [],
        keep=DEREPLICATED,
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
        tiers=TIERS or [],
        keep=DEREPLICATED,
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
