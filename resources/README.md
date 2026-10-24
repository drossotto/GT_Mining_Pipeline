# resources/
 
Inputs and intermediate outputs, one subfolder per family. Nothing here is tracked in git.
 
To reproduce the paper exactly, download the Zenodo data record (DOI to be added) and
place each family's folder here, e.g. `resources/PF06722/`. The family configs set
`use_deposited_id_mapping: true`, so the deposited ID-mapping outputs are used as inputs
instead of re-querying UniProt and NCBI, whose answers have changed since the analysis.
 
The pipeline's starting input for each family is
`resources/<FAMILY>/id_mapping/seed_uniprot_ids.txt`.