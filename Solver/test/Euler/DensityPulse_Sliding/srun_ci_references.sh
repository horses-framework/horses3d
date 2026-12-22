#!/bin/bash
#SBATCH --job-name=sl_ci_refs
#SBATCH --ntasks=4
#SBATCH --time=02:00:00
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
mkdir -p RESULTS

# Same rank counts as the CI: seq in the sequential workflow, S1 and S2 in CI_parallel
mpiexec -n 1 $EXEC Sliding_seq_x_p222.control > job_ci_references_Sliding_seq_x_p222_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 1 $EXEC Sliding_seq_y_p221.control > job_ci_references_Sliding_seq_y_p221_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 1 $EXEC Sliding_seq_z_p122.control > job_ci_references_Sliding_seq_z_p122_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 3 $EXEC Sliding_S1_x_p221.control > job_ci_references_Sliding_S1_x_p221_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 3 $EXEC Sliding_S1_y_p212.control > job_ci_references_Sliding_S1_y_p212_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 3 $EXEC Sliding_S1_z_p222.control > job_ci_references_Sliding_S1_z_p222_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 2 $EXEC Sliding_S2_x_p333.control > job_ci_references_Sliding_S2_x_p333_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 4 $EXEC Sliding_S2_y_p222.control > job_ci_references_Sliding_S2_y_p222_${SLURM_JOB_ID}.out 2>&1
mpiexec -n 4 $EXEC Sliding_S2_z_p333.control > job_ci_references_Sliding_S2_z_p333_${SLURM_JOB_ID}.out 2>&1

for c in Sliding_seq_x_p222 Sliding_seq_y_p221 Sliding_seq_z_p122 Sliding_S1_x_p221 Sliding_S1_y_p212 Sliding_S1_z_p222 Sliding_S2_x_p333 Sliding_S2_y_p222 Sliding_S2_z_p333 ; do
   echo "# $c: $(grep -m1 '\[Sliding\] L2 error' job_ci_references_${c}_${SLURM_JOB_ID}.out)"
done
