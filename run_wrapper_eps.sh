#!/bin/bash -l

source /projectnb/qfe/nmatsum/s2ising/env.sh

for L in 2 4 8 16 24 # 32 64 # 96 128
# for L in 24 32 48 64 96 128
# for L in 24 # 48 96 # 128
# for L in 48 96 # 128
# for L in 2 4 8 16
do
    touch eps_jk.cc
    make eps_jk.o LLM=$L NPARA=1 NCONF=4e5
    # make eps_jk.o LLM=$L NPARA=8 NCONF=4e5
    app="eps_jkavg${L}.o"
    mv eps_jk.o ${app}
    qsub -N "epsL${L}" -v app=${app} run_sing.sh
    # qsub -N "epsL${L}" -v app=${app} run_para.sh
done


