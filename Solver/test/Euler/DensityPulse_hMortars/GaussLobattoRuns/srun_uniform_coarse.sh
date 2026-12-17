#!/bin/bash
#SBATCH --job-name=uniform_p1-4
#SBATCH --ntasks=16
#SBATCH --time=02:00:00
#SBATCH -e job_uniform_coarse_%j.err
#SBATCH -o job_uniform_coarse_%j.out

export OMP_SCHEDULE="guided"
export OMP_NUM_THREADS=1

module purge
module load gcc/11.2.0
module load hdf5/gcc11.2/1.14.2
module load openmpi/gcc11.2/4.1.6
module load metis/gcc11.2/5.1.0

echo "##########################################################################"
echo "#"
echo "# Running with $SLURM_NTASKS tasks and $SLURM_CPUS_PER_TASK cpus/task"
echo "# On nodes $SLURM_JOB_NODELIST"
echo "#"
echo "##########################################################################"

EXEC=./horses3d.ns

# Submit from the DensityPulse_hMortars directory: sbatch GaussLobattoRuns/srun_uniform_coarse.sh
# One log per order; a failed order does not stop the following ones
for p in 1 2 3 4; do
   echo "# Order $p: started $(date)"
   mpiexec $EXEC GaussLobattoRuns/DensityPulse_hMortars_uniform_coarse_p$p.control > job_uniform_coarse_p${p}_${SLURM_JOB_ID}.out 2>&1
   rc=$?
   echo "# Order $p: finished $(date) with exit code $rc"
done
