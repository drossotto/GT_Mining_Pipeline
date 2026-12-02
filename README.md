# GT Mining Pipeline and efe-bgc

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24469808.svg)](https://doi.org/10.5281/zenodo.24469808)

Code for *Prioritization of Biosynthetic Gene Clusters using Exponential Family
Embeddings*: a Snakemake workflow that assembles a BGC dataset from a seed protein
family, and the `efe_bgc` Python package that embeds, scores and prioritizes the BGCs.
The paper analyses PF06722 glycosyltransferase BGCs and three replication families
(IPR054888, PF22814, IPR020803) against the MIBiG 4.0 reference.

## Contents

| Path | What it is |
| --- | --- |
| `src/efe_bgc/` | The EFE package and its `efe-bgc` command line |
| `workflow/` | Snakefile, rule files, scripts, conda environments, antiSMASH rules |
| `config/` | One config per family plus shared settings |
| `antismash_data/` | antiSMASH 8.0 NRPS/PKS module data, mounted into the container (AGPL-3.0) |

## Workflow steps
 
| Step | Rule file | Output (under `resources/<FAMILY>/`) |
| --- | --- | --- |
| 1. UniProt → GenBank CDS → IPG; seed FASTAs | `id_mapping.smk` | `id_mapping/`, `sequences/` |
| 2. One assembly per UniProt ID; genome download | `ncbi_download.smk` | `genomes/` |
| 3. antiSMASH 8.0 per genome, family image | `antismash.smk` | `antismash/` |
| 4. Regions containing a seed protein (DIAMOND) | `detection.smk` | `detection/` |
| 5. Dereplicated region list | `dereplication.smk` | `dereplication/` |
| 6. BiG-SLiCE features; MIBiG 4.0 reference | `bigslice.smk`, `mibig.smk` | `bigslice/` |
| 7. EFE models, novelty, density, hyperplane, prioritization | `efe.smk` | `efe/` |

## The efe-bgc package
 
    pip install -e .
    efe-bgc --help
 
Commands: `prepare`, `train`, `score-internal`, `score-reference`, `embeddings`,
`density`, `project`, `hyperplane`, `prioritize`. The docstring of
`src/efe_bgc/cli.py` shows a complete run for one family.

## Running
 
From the repository root, after setting `email` in `config/config.yml`:
 
    snakemake --use-conda --cores 8 --configfile config/PF06722.yml
 
antiSMASH requires Apptainer and the family image in `containers/`.
 
## Data and models

The BiG-SLiCE feature matrix for the 770 non-redundant PF06722 regions, the trained
categorical EFE model with its vocabulary indices and configuration, the training and
curated region lists, the ARG and tier label tables, the prioritization results and
funnel counts, and the ARG hyperplane cross-validation metrics are archived on Zenodo
under CC BY 4.0.

- Version used in the manuscript, v1.0.0 — <https://doi.org/10.5281/zenodo.24469809>
- All versions, always resolving to the latest — <https://doi.org/10.5281/zenodo.24469808>

Unpack `PF06722_v1.0.0.tar.gz` into `resources/PF06722/` to reproduce the analysis
steps from step 6 onward without rerunning genome download and antiSMASH. The deposit
carries `SHA256SUMS.txt` for verification.

## License
 
MIT. See `LICENSE`; citation details in `CITATION.cff`.