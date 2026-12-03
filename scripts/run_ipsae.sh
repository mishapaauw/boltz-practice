#!/bin/bash

#SBATCH --partition rome
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 16
#SBATCH --time 01:30:00
#SBATCH --output /home/mpaauw/boltz-practice/logs/ipsae_%j.log

# ==============================================================================
# Score Boltz-2 co-folding predictions with ipsae.py on a CPU node.
#
# USAGE
#   sbatch run_ipsae.sh -r <SCRATCH_RUN_DIR> -o <OUT_TSV> [options]
#
# ARGUMENTS
#   -r, --results   Boltz output to score. Either the scratch run directory
#                   that run_boltz.sh reports, a boltz_results_* directory, or
#                   a predictions/ directory.
#   -o, --out       Output TSV. Put this in $HOME, not scratch.
#   -p, --pae       PAE cutoff  (default 10)
#   -d, --dist      Distance cutoff (default 10)
#   -m, --models    '0' (default, best sample), 'all', or '0,1,2'
#
# EXAMPLES
#   sbatch run_ipsae.sh -r /scratch-shared/$USER/boltz-cofolds/yamls_4821913 \
#                       -o ~/boltz-practice/results/ipsae.tsv
#
#   # read the run path straight out of the results dir left by run_boltz.sh
#   sbatch run_ipsae.sh -r "$(cat ~/boltz-practice/results/SCRATCH_PATH)" \
#                       -o ~/boltz-practice/results/ipsae.tsv -m all
#
# NOTES
#   - Needs the PAE .npz files, which live on scratch and are purged after
#     ~2 weeks. Run this before then or the matrices are gone.
#   - --jobs is set from the allocated cores. ipsae.py is single-threaded, so
#     parallelism is just N processes; ~1-3 s each, so 16 cores clears a few
#     thousand predictions well inside the walltime.
#   - Pure CPU work: never run this inside the GPU job.
# ==============================================================================

set -uo pipefail

echo "Job started at: $(date '+%Y-%m-%d %H:%M:%S')"

# Environment
source ~/venvs/boltz2/bin/activate

# Paths to the scripts (adjust if you move them)
RUN_IPSAE="${HOME}/boltz-practice/scripts/run_ipsae.py"
IPSAE="${HOME}/boltz-practice/scripts/ipsae.py"

# Arguments
results=""
out=""
pae=10
dist=10
models="0"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--results) results="$2"; shift ;;
        -o|--out) out="$2"; shift ;;
        -p|--pae) pae="$2"; shift ;;
        -d|--dist) dist="$2"; shift ;;
        -m|--models) models="$2"; shift ;;
        *) echo "Unknown parameter passed: $1"; exit 1 ;;
    esac
    shift
done

if [[ -z "$results" || -z "$out" ]]; then
    echo "Error: -r/--results and -o/--out are both required." >&2
    echo "Usage: sbatch $0 -r <SCRATCH_RUN_DIR> -o <OUT_TSV>" >&2
    exit 1
fi
if [[ ! -d "$results" ]]; then
    echo "Error: results directory does not exist: $results" >&2
    exit 1
fi
mkdir -p "$(dirname "$out")"

jobs="${SLURM_CPUS_PER_TASK:-4}"
echo "Results : $results"
echo "Output  : $out"
echo "Cutoffs : pae=$pae dist=$dist   models=$models   jobs=$jobs"

python "$RUN_IPSAE" \
    --results "$results" \
    --out "$out" \
    --ipsae "$IPSAE" \
    --pae-cutoff "$pae" \
    --dist-cutoff "$dist" \
    --models "$models" \
    --jobs "$jobs"

status=$?
echo "Job finished at: $(date '+%Y-%m-%d %H:%M:%S')"
exit $status
