#!/bin/bash -l

source /projectnb/qfe/nmatsum/s2ising/env.sh


for L in 2 4 8 16 24 # 128
# for L in 32 48 64 96 128 # 64 # 128
# for L in 96
# for L in 96 128
do
    touch sseps_jk.cc
    # make sseps_jk.o LLM=$L NPARA=1 NCONF=4e5
    make sseps_jk.o LLM=$L NPARA=8 NCONF=4e5
    app="sseps_jkavg${L}.o"
    mv sseps_jk.o ${app}
    # qsub -N "ssepsL${L}" -v app=${app} run_sing.sh
    qsub -N "ssepsL${L}" -v app=${app} run_para.sh
done


