#!/bin/bash
# Submit a UniProt ID-mapping job (UniProtKB AC/ID -> EMBL/GenBank/DDBJ CDS),
# wait for it to finish, and save the full JSON result.
#
# Usage: fetch_uniprot_api.sh <ids_file> <output_json>
#   ids_file     one UniProt accession per line
#   output_json  UniProt's result stream (contains "results" and, if any, "failedIds")
 
set -euo pipefail
 
ids_file="$1"
output_file="$2"
 
max_polls=360     # 360 x 10 s = 1 hour before giving up
poll_seconds=10
 
echo "[INFO] Submitting $(grep -c . "$ids_file") IDs from $ids_file to UniProt ID mapping"
 
ids_csv=$(grep . "$ids_file" | tr -d '\r' | paste -sd, -)
 
job_response=$(curl -sSf --retry 3 \
    --form 'from=UniProtKB_AC-ID' \
    --form 'to=EMBL-GenBank-DDBJ_CDS' \
    --form "ids=$ids_csv" \
    https://rest.uniprot.org/idmapping/run)
 
job_id=$(echo "$job_response" | jq -r '.jobId // empty')
if [ -z "$job_id" ]; then
    echo "[ERROR] No job ID returned. Response was: $job_response"
    exit 1
fi
echo "[INFO] Job ID: $job_id"
 
# While a job runs, the status endpoint returns {"jobStatus": "NEW"|"RUNNING"}.
# Once it finishes, UniProt answers with the results (or a redirect to them)
# instead of a jobStatus, so anything other than NEW/RUNNING/FAILED/ERROR means done.
for ((i = 1; i <= max_polls; i++)); do
    status=$(curl -sS --retry 3 "https://rest.uniprot.org/idmapping/status/$job_id" \
             | jq -r '.jobStatus // "DONE"' 2>/dev/null || echo "DONE")
    echo "[INFO] Poll $i: $status"
    case "$status" in
        NEW|RUNNING) sleep "$poll_seconds" ;;
        FAILED|ERROR) echo "[ERROR] UniProt reports the job as $status"; exit 1 ;;
        *) break ;;
    esac
done
if [ "$i" -gt "$max_polls" ]; then
    echo "[ERROR] Job still running after $((max_polls * poll_seconds)) s"
    exit 1
fi
 
curl -sSf --retry 3 "https://rest.uniprot.org/idmapping/stream/$job_id" > "$output_file"
 
# Coverage summary for the log, and for the Methods.
n_results=$(jq '.results | length' "$output_file")
n_mapped=$(jq '[.results[].from] | unique | length' "$output_file")
n_failed=$(jq '.failedIds // [] | length' "$output_file")
echo "[INFO] $n_results UniProt->CDS pairs; $n_mapped UniProt IDs mapped; $n_failed failed to map"
echo "[INFO] Saved to $output_file on $(date -u +%Y-%m-%dT%H:%M:%SZ)"