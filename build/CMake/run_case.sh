#!/bin/bash
set -euo pipefail

if [ -z "${1:-}" ]; then
    echo "Usage: ./run_case.sh <path_to_model.json> [num_threads] [partition] [walltime]"
    echo "Example: ./run_case.sh ../../examples/applications/slope-failure/slope-failure.json 24 sequana_cpu_dev 00:20:00"
    exit 1
fi

JSON_FILE="$1"
THREADS="${2:-24}"
PARTITION="${3:-sequana_cpu_dev}"
WALLTIME="${4:-00:20:00}"

if ! [[ "$THREADS" =~ ^[1-9][0-9]*$ ]]; then
    echo "Error: num_threads must be a positive integer (got '$THREADS')."
    exit 1
fi

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
EXE="${SCRIPT_DIR}/MPM-Geomechanics"

if [ ! -f "$EXE" ]; then
    echo "Error: Executable '$EXE' not found. Run ${SCRIPT_DIR}/build_sdumont.sh first."
    exit 1
fi

if [ ! -f "$JSON_FILE" ]; then
    echo "Error: Input file '$JSON_FILE' not found."
    exit 1
fi

CASE_DIR="$(cd -- "$(dirname -- "$JSON_FILE")" && pwd)"
ABS_JSON="${CASE_DIR}/$(basename -- "$JSON_FILE")"
CASE_NAME="$(basename -- "$JSON_FILE" .json)"
mkdir -p logs

EXE_Q="$(printf '%q' "$EXE")"
CASE_DIR_Q="$(printf '%q' "$CASE_DIR")"
ABS_JSON_Q="$(printf '%q' "$ABS_JSON")"

sbatch << EOT
#!/bin/bash
#SBATCH --job-name=mpm_${CASE_NAME}
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=${THREADS}
#SBATCH --time=${WALLTIME}
#SBATCH --partition=${PARTITION}
#SBATCH --output=logs/${CASE_NAME}_%j.out
#SBATCH --error=logs/${CASE_NAME}_%j.err

set -euo pipefail

module purge
module load gcc/15.2.0_sequana

export OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK
export OMP_PROC_BIND=true
export OMP_PLACES=cores

cd ${CASE_DIR_Q}

echo "Running: ${EXE_Q} ${ABS_JSON_Q} in ${CASE_DIR_Q} with \$OMP_NUM_THREADS threads"
${EXE_Q} ${ABS_JSON_Q}
EOT
