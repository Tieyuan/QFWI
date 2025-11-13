#!/bin/bash

#############################################
# User parameters

runfile=run_gen_dat.bash
slurmname=gen_dat
jobname=gen_dat
partition=Your_Partition_Name
email=Your_Email_Addr
nodes=1
ppn=128
walltime=01:00:00
dlog="./logs"
nproc=5MTODO
nth=5MTODO
ntaskspnode=$((${nproc}/${nodes}))
wkdir="edir5MTODO/run"
logfile=${dlog}/"log${jobname}.out"

#############################################
# Process and overide parameters

slurmfile="../${slurmname}.job"
runfile="../../run/${runfile}"
run_command=`sed -n '2p' ${runfile} | awk '{for (i=4;i<=NF;++i) printf "%s ",$i}'`

#############################################
# Generate Slurm file

cat << EOF > ${slurmfile}
#!/bin/bash
#SBATCH --job-name=${jobname}
#SBATCH --output=${logfile}
#SBATCH --partition=${partition}
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=${email}
#SBATCH --time=${walltime}
#SBATCH --nodes=${nodes}
#SBATCH --cpus-per-task=${nth}
#SBATCH --ntasks-per-node=${ntaskspnode}
#SBATCH --ntasks=${nproc}

export OMP_NUM_THREADS=${nth}

echo "Host name: \`hostname\`"
echo "Job Begin: \`date\`"

wkdir=${wkdir}
cd \${wkdir}

mpirun -np ${nproc} --map-by node:PE=${nth} -x MXM_LOG_LEVEL=error ${run_command}

echo "Job End: \`date\`"
EOF
