#!/bin/bash

cd ..
ns=4
suffix=""

for (( i=1; i<=${ns}; i++ ))
do
  pbsfile=MSgbi_s${i}_p1${suffix}.pbs
  if (( ${i} < 2 )); then
    jobid1=$(qsub ${pbsfile})
  else
    jobid2=$(qsub -W depend=afterok:${jobid1} ${pbsfile})
    jobid1=${jobid2}
  fi

  pbsfile=MSgbi_s${i}_p2${suffix}.pbs
  jobid2=$(qsub -W depend=afterok:${jobid1} ${pbsfile})
  jobid1=${jobid2}
done

