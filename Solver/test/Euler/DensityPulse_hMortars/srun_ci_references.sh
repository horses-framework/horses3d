#!/bin/bash
#SBATCH --job-name=ci_refs
#SBATCH --ntasks=4
#SBATCH --time=01:00:00
#SBATCH -e job_ci_references_%j.err
#SBATCH -o job_ci_references_%j.out
 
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

# Same rank counts as the CI: p1 in the sequential workflow, p3 and p313 on 4 ranks
mpiexec -n 1 $EXEC DensityPulse_hMortars_p1.control   > job_ci_references_p1_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 4 $EXEC DensityPulse_hMortars_p3.control   > job_ci_references_p3_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 4 $EXEC DensityPulse_hMortars_p313.control > job_ci_references_p313_${SLURM_JOB_ID}.out 2>&1

for c in p1 p3 p313; do
   echo "# $c: $(grep -m1 'Error in L2 norm (density)' job_ci_references_${c}_${SLURM_JOB_ID}.out)"
done
