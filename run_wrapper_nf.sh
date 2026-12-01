#!/bin/bash -l

source /projectnb/qfe/nmatsum/s2ising/env.sh

# for L in 2 4 8 16 32 64 128
# for L in 16
for L in 4 8 # 24 48 72
# for L in 32 48 64 80 96
do
    app="wolff${L}.o"
    make ${app}
    qsub -N "L${L}" -v app=${app} run_nf.sh
done


