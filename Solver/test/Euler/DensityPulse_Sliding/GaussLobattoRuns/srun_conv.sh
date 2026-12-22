#!/bin/bash
#SBATCH --job-name=slgl_p1-4
#SBATCH --ntasks=32
#SBATCH --time=24:00:00
#SBATCH -e job_conv_gl_%j.err
#SBATCH -o job_conv_gl_%j.out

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
# Submit from the DensityPulse_Sliding directory: sbatch GaussLobattoRuns/srun_conv.sh
mkdir -p RESULTS

# One log per case; a failed case does not stop the following ones
for c in DensityPulse_Sliding_conv_p1 DensityPulse_Sliding_conv_p2 DensityPulse_Sliding_conv_p3 DensityPulse_Sliding_conv_p4; do
   echo "# $c: started $(date)"
   mpiexec $EXEC GaussLobattoRuns/$c.control > job_conv_gl_${c}_${SLURM_JOB_ID}.out 2>&1
   rc=$?
   echo "# $c: finished $(date) with exit code $rc"
done
