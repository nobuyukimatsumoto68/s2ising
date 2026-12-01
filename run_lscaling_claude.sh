#!/bin/bash -l

# SGE batch script for one L-scaling extraction job (one arm = one geometry x
# coupling; both channels done internally). The submit wrapper passes the python
# command line via -v app=... . Mirrors run_para.sh but for the python analysis
# (loads python3, sets HDF5 read-lock off + BLAS threads = NSLOTS).

#------ qsub options --------#
#$ -P qfe
#$ -M nmatsum@bu.edu
#$ -l h_rt=4:00:00
#$ -l mem_per_core=8G
#$ -j y
#$ -pe omp 8

echo "=========================================================="
echo "Start date : $(date)"
echo "Job name : $JOB_NAME"
echo "Job ID : $JOB_ID"
echo "NSlots : $NSLOTS"
echo "Host name : $HOSTNAME"
echo "=========================================================="

cd /projectnb/qfe/nmatsum/s2ising

module load python3/3.10.5

export HDF5_USE_FILE_LOCKING=FALSE
export OMP_NUM_THREADS=${NSLOTS:-8}
export OPENBLAS_NUM_THREADS=${NSLOTS:-8}

echo "running: ${app}"
pwd
${app}
echo "end date : $(date)"
echo "finished"
