#!/bin/bash -l

source /projectnb/qfe/nmatsum/s2ising/env.sh


for L in 2 4 8 16 24 # 128
# for L in 32 48 64 96 128 # 64 # 128
# for L in 96
# for L in 96 128
do
    touch ss_jk.cc
    # make ssT11_jk.o LLM=$L NPARA=1 NCONF=4e5
    make ss_jk.o LLM=$L NPARA=8 NCONF=4e5
    # make ssT11_jk.o LLM=$L NPARA=8 NCONF=1e5
    app="ss_jkavg${L}.o"
    mv ss_jk.o ${app}
    # qsub -N "ssT11L${L}" -v app=${app} run_sing.sh
    qsub -N "ssL${L}" -v app=${app} run_para.sh
done


