#!/bin/bash

#SBATCH --partition gpu_a100
#SBATCH --nodes 1
#SBATCH --time 02:30:00
#SBATCH --ntasks 1
#SBATCH --gpus 1
#SBATCH --cpus-per-gpu=18
#SBATCH --output /home/mpaauw/boltz-practice/logs/output_%j.log

# ==============================================================================
# Run Boltz-2 co-folding on a single input or a whole directory of YAMLs.
#
# Full Boltz output (structures, PAE matrices, processed MSA cache) is written
# to scratch, which is large and shared across nodes. Only the best model of
# each pair is copied back into the home results directory.
#
# USAGE
#   sbatch run_boltz.sh -y <INPUT> -o <RESULTS_DIR> [-n <NAME>] [-s <SCRATCH>]
#
# ARGUMENTS
#   -y, --yaml      Input path: one .yaml/.fasta file, or a directory, in which
#                   case every .yaml and .fasta directly inside it is predicted
#                   (subdirectories are not searched).
#   -o, --out_dir   Results directory in $HOME. Receives the best model (.cif)
#                   and its confidence .json for each pair, flat, plus a
#                   SCRATCH_PATH file recording where the full output lives.
#   -n, --name      Run label; names the scratch subdirectory. Defaults to the
#                   input basename plus the Slurm job id.
#   -s, --scratch   Scratch root. Default /scratch-shared/$USER/boltz-cofolds
#
# EXAMPLES
#   sbatch run_boltz.sh -y yamls/ -o ~/boltz-practice/results
#   sbatch run_boltz.sh -y yamls/PiAVR3a__StR3a.yaml -o ~/boltz-practice/results -n testpair
#
# REQUIREMENTS
#   - MSAs must already exist and be referenced by each YAML's `msa:` field;
#     --use_msa_server is deliberately not passed. Keep those MSAs on
#     /scratch-shared so every compute node can read them.
#   - venv at ~/venvs/boltz2 with boltz installed.
#
# NOTES
#   - Scratch output is the full result: PAE .npz files for ipsae.py, every
#     diffusion sample, and the processed/ MSA cache that makes reruns cheap.
#     Point run_ipsae.py at the scratch run directory, not at -o.
#   - /scratch-shared is purged (files untouched for ~2 weeks are removed) and
#     is not backed up. Anything you need long term must be copied out.
#   - Reruns skip pairs that already have predictions in scratch, so a job that
#     hits the walltime can simply be resubmitted to continue. Add --override
#     to the boltz call to force recomputation.
#   - 30 min covers only a handful of pairs. For large batches, split the input
#     directory into chunks and submit as a job array.
# ==============================================================================

set -uo pipefail

# Date
datetime=$(date '+%Y-%m-%d %H:%M:%S')
echo "Job started at: $datetime"

# Environment
source ~/venvs/boltz2/bin/activate

# Arguments
yaml=""
out_dir=""
name=""
scratch_root="/scratch-shared/${USER}/boltz-cofolds"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -y|--yaml) yaml="$2"; shift ;;
        -o|--out_dir) out_dir="$2"; shift ;;
        -n|--name) name="$2"; shift ;;
        -s|--scratch) scratch_root="$2"; shift ;;
        *) echo "Unknown parameter passed: $1"; exit 1 ;;
    esac
    shift
done

# Check arguments
if [[ -z "$yaml" || -z "$out_dir" ]]; then
    echo "Error: -y/--yaml and -o/--out_dir are both required." >&2
    echo "Usage: sbatch $0 -y <INPUT> -o <RESULTS_DIR> [-n <NAME>] [-s <SCRATCH>]" >&2
    exit 1
fi
if [[ ! -e "$yaml" ]]; then
    echo "Error: input path does not exist: $yaml" >&2
    exit 1
fi

# Default run name: input basename + job id, so concurrent runs stay separate
if [[ -z "$name" ]]; then
    base=$(basename "${yaml%/}")
    name="${base%.*}_${SLURM_JOB_ID:-$(date +%s)}"
fi

scratch_dir="${scratch_root}/${name}"
mkdir -p "$scratch_dir" "$out_dir" || { echo "Error: could not create output dirs" >&2; exit 1; }

echo "Input         : $yaml"
echo "Scratch output: $scratch_dir"
echo "Home results  : $out_dir"

# Run
boltz predict "$yaml" \
              --out_dir "$scratch_dir" \
              --write_full_pae \
              --output_format mmcif
              #--use_potentials

status=$?
if [[ $status -ne 0 ]]; then
    echo "Error: boltz predict exited with status $status" >&2
    exit $status
fi

# Collect best model (model_0 is the highest-confidence diffusion sample)
echo "Copying best models to $out_dir"
copied=0
shopt -s nullglob
for pred in "$scratch_dir"/boltz_results_*/predictions/*/; do
    pair=$(basename "$pred")
    cif="${pred}${pair}_model_0.cif"
    json="${pred}confidence_${pair}_model_0.json"
    if [[ -f "$cif" ]]; then
        cp -p "$cif" "$out_dir/" && copied=$((copied + 1))
        [[ -f "$json" ]] && cp -p "$json" "$out_dir/"
    else
        echo "  ! no model_0 for $pair" >&2
    fi
done
shopt -u nullglob
echo "Copied $copied best model(s)"

# Leave a breadcrumb: where the full output (PAE matrices etc.) lives
echo "$scratch_dir" > "$out_dir/SCRATCH_PATH"
echo "Full output (PAE, all samples) kept at: $scratch_dir"
echo "Score it with: python run_ipsae.py --results $scratch_dir --out ipsae_${name}.tsv"

echo "Job finished at: $(date '+%Y-%m-%d %H:%M:%S')"
