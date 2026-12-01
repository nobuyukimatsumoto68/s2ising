#/!bin/bash
# set -e

#------ qsub options --------#
#$ -P qfe
#$ -M nmatsum@bu.edu
##### run time limit. format: hh:mm:ss; default 12 hrs
#$ -l h_rt=48:00:00
#$ -j y
#$ -pe omp 1


Nmax=1000000

# dir=data_L2_0
dir=data_L8_0

find ${dir} -name "*.rng" | while read -r pid ; do
    check=$(echo ${pid} | cut -d "/" -f 2 | cut -d "." -f 1)
    # echo "$check"
    if [ $(bc <<< "$Nmax < $check") -eq 1 ]; then
        rm -f "$dir/$check.lat"
        rm -f "$dir/$check.rng"
    elif [ $(bc <<< "$Nmax == $check") -eq 1 ]; then
        echo "$Nmax eq to $check."
    else
        rm -f "$dir/$check.rng"
    fi
done


