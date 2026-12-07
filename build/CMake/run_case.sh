#!/bin/bash

if [ -z "$1" ]; then
    echo "Usage: ./run_case.sh <path_to_model.json> [num_threads] [partition] [walltime]"
    echo "Example: ./run_case.sh ../../../examples/slope-failure.json 24 sequana_cpu_dev 00:20:00"
    exit 1
fi

JSON_FILE="$1"
THREADS="${2:-24}"
PARTITION="${3:-sequana_cpu_dev}"
WALLTIME="${4:-00:20:00}"

if [ ! -f "./MPM-Geomechanics" ]; then
    echo "Error: Executable './MPM-Geomechanics' not found. Run ./build_sdumont.sh first."
    exit 1
fi

if [ ! -f "$JSON_FILE" ]; then
    echo "Error: Input file '$JSON_FILE' not found."
    exit 1
fi

CASE_NAME=$(basename "$JSON_FILE" .json)
mkdir -p logs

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

module purge
module load gcc/15.2.0_sequana
module load cmake/4.3.1_sequana

export OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK
export OMP_PROC_BIND=true
export OMP_PLACES=cores

cd \$SLURM_SUBMIT_DIR

echo "Running: ./MPM-Geomechanics ${JSON_FILE} with ${THREADS} threads"
./MPM-Geomechanics "${JSON_FILE}"
EOT