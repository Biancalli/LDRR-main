
#PBS -S /bin/bash
#PBS -q batch
#PBS -N matlabjob
#PBS -l nodes=1:ppn=10:AMD
#PBS -l walltime=40:00:00
#PBS -l mem=10gb
#PBS -M hc32681@uga.edu
#PBS -m ae
#PBS -m abe

cd $PBS_O_WORKDIR

module load matlab/R2018b
export OMP_NUM_THREADS=1
matlab -nodisplay <sdtr_sim1.m> matlab_${PBS_JOBID}.out

