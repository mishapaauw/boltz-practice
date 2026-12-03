#!/bin/bash

#SBATCH --partition staging
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 4
#SBATCH --time 04:00:00
#SBATCH --output /home/mpaauw/boltz-practice/logs/get_msa_%j.log

# ==============================================================================
# Fetch one .a3m MSA per sequence from the ColabFold MMseqs2 server.
#
# This is network-bound, not compute-bound: it spends almost all its time
# waiting on an external API. It therefore runs on the 'staging' partition,
# which is intended for data transfer and outward-facing work, rather than
# burning a compute allocation to sit idle.
#
# USAGE
#   sbatch get_msa.sh -f <FASTA> [-f <FASTA> ...] [-o <MSA_DIR>] [options]
#
# ARGUMENTS
#   -f, --fasta     Input FASTA. Repeat the flag for several files
#                   (e.g. -f pathogen.fa -f host.fa).
#   -o, --out       MSA output directory.
#                   Default ~/boltz-practice/msas
#   -c, --chunk     Sequences per server request (default 20)
#   -t, --pause     Seconds between requests (default 5)
#   -u, --server    MSA server URL (default https://api.colabfold.com)
#
# EXAMPLES
#   sbatch get_msa.sh -f pathogen.fa -f host.fa
#   sbatch get_msa.sh -f all_proteins.fa -o ~/boltz-practice/msas -c 10 -t 10
#
# WHY HOME AND NOT SCRATCH
#   The MSAs are the expensive, reusable part of the pipeline, and the YAMLs
#   written by make_ymls.py embed their absolute paths. /scratch-shared is
#   purged after ~2 weeks, which would silently break every YAML at once.
#   Home is readable from every compute node and is backed up, so the MSAs
#   live there. Only the bulky Boltz output goes to scratch.
#
# NOTES
#   - Reruns skip sequences that already have an .a3m, so a job that hits the
#     walltime or dies mid-way can simply be resubmitted to continue.
#   - Be gentle with the public server. For thousands of sequences, consider a
#     local colabfold_search against the ColabFold databases instead.
#   - Writes msa_index.json in the output directory; make_ymls.py reads it.
# ==============================================================================

set -uo pipefail

echo "Job started at: $(date '+%Y-%m-%d %H:%M:%S')"

# Environment
source ~/venvs/boltz2/bin/activate

GET_MSA="${HOME}/boltz-practice/scripts/get_msa.py"

# Arguments
fastas=()
out="${HOME}/boltz-practice/msas"
chunk=20
pause=5
server="https://api.colabfold.com"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -f|--fasta) fastas+=("$2"); shift ;;
        -o|--out) out="$2"; shift ;;
        -c|--chunk) chunk="$2"; shift ;;
        -t|--pause) pause="$2"; shift ;;
        -u|--server) server="$2"; shift ;;
        *) echo "Unknown parameter passed: $1"; exit 1 ;;
    esac
    shift
done

if [[ ${#fastas[@]} -eq 0 ]]; then
    echo "Error: at least one -f/--fasta is required." >&2
    echo "Usage: sbatch $0 -f <FASTA> [-f <FASTA> ...] [-o <MSA_DIR>]" >&2
    exit 1
fi
for f in "${fastas[@]}"; do
    if [[ ! -f "$f" ]]; then
        echo "Error: FASTA not found: $f" >&2
        exit 1
    fi
done
mkdir -p "$out"

echo "FASTA(s): ${fastas[*]}"
echo "Output  : $out"
echo "Server  : $server   (chunk=$chunk, pause=${pause}s)"

python "$GET_MSA" \
    --out "$out" \
    --chunk "$chunk" \
    --pause "$pause" \
    --server "$server" \
    "${fastas[@]}"

status=$?
if [[ $status -eq 0 ]]; then
    echo "MSAs in $out: $(ls -1 "$out"/*.a3m 2>/dev/null | wc -l)"
fi
echo "Job finished at: $(date '+%Y-%m-%d %H:%M:%S')"
exit $status
