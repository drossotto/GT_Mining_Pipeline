# rules/id_mapping.smk

# Input is deposited: 
# resources/{family}/id_mapping/seed_uniprot_ids.txt

# config.yml keys used here: family, email, ncbi_api_key

FAMILY = config["family"]
IDMAP = f"resources/{FAMILY}/id_mapping"
SEQS = f"resources/{FAMILY}/sequences"
LOGS = f"logs/{FAMILY}/id_mapping"


if not config.get("use_deposited_id_mapping", False):

    rule fetch_uniprot_idmapping:
        input:
            ids=f"{IDMAP}/seed_uniprot_ids.txt",
        output:
            response=f"{IDMAP}/uniprot_idmapping_response.json",
        conda:
            "../envs/id_mapping.yml"
        log:
            f"{LOGS}/fetch_uniprot_idmapping.log",
        shell:
            """
            set -euo pipefail
            bash {workflow.basedir}/scripts/fetch_uniprot_api.sh {input.ids} {output.response} &> {log}
            """


    rule parse_uniprot_idmapping:
        input:
            f"{IDMAP}/uniprot_idmapping_response.json",
        output:
            f"{IDMAP}/uniprot_to_genbank_prot.tsv",
        conda:
            "../envs/id_mapping.yml"
        log:
            f"{LOGS}/parse_uniprot_idmapping.log",
        shell:
            """
            set -euo pipefail
            jq -r '.results[] | [.from, .to] | @tsv' {input} > {output} 2> {log}
            """


    rule extract_genbank_accessions:
        input:
            f"{IDMAP}/uniprot_to_genbank_prot.tsv",
        output:
            f"{IDMAP}/{FAMILY}_genbank_prot_accs.txt",
        log:
            f"{LOGS}/extract_genbank_accessions.log",
        shell:
            """
            set -euo pipefail
            cut -f 2 {input} | sort -u > {output} 2> {log}
            """


    rule fetch_ipg_records:
        input:
            f"{IDMAP}/{FAMILY}_genbank_prot_accs.txt",
        output:
            f"{IDMAP}/{FAMILY}_ipg.tsv",
        params:
            email=config["email"],
            api_key=config.get("ncbi_api_key", ""),
        conda:
            "../envs/id_mapping.yml"
        log:
            f"{LOGS}/fetch_ipg_records.log",
        shell:
            """
            set -euo pipefail
            export NCBI_API_KEY="{params.api_key}"
            : > {output}
            cat {input} | join-into-groups-of 100 | while read -r batch; do
                efetch -email {params.email} -db ipg -id "$batch" >> {output}
            done 2> {log}
            """


    # Seed protein sequences from the EBI Proteins API. These are the DIAMOND queries
    # for the dereplication step (Methods, "Dereplication of PF06722-containing clusters").
    rule fetch_uniprot_fastas:
        input:
            f"{IDMAP}/seed_uniprot_ids.txt",
        output:
            f"{SEQS}/seed_uniprots.faa",
        conda:
            "../envs/id_mapping.yml"
        log:
            f"{LOGS}/fetch_uniprot_fastas.log",
        shell:
            """
            set -euo pipefail
            : > {output}
            xargs -n 25 < {input} | sed 's/ /,/g' | while read -r batch; do
                curl -sSf --retry 5 --retry-delay 10 -H 'Accept: text/x-fasta' \
                  "https://www.ebi.ac.uk/proteins/api/proteins?offset=0&size=25&accession=$batch" >> {output}
            done 2> {log}
            """