#!/bin/bash
set -e

for L in 2 4 # 8 16 # 24 128
# for L in 32 48 64 96 128 # 64 # 128
# for L in 96
do
    for CORR in "ss" "sseps" "ssT11"
    do
        touch corr_jk_fin.cc
        make corr_jk_fin.o LLM=$L NPARA=1 NCONF=4e5 CORR=${CORR}
        app="jkfin_${CORR}_${L}.o"
        mv corr_jk_fin.o ${app}
        qsub -N "jf_${CORR}L${L}" -v app=${app} run_sing.sh
    done
done
