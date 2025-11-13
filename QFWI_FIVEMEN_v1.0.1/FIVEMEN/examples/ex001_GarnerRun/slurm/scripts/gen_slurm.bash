#!/bin/bash

#############################################
# User parameters

runfile=run_hbi_f3.bash
slurmname=hbi_f3
jobname=hbi_f3
partition=RM
email=dqk5671@psu.edu
nodes=4
ppn=128
walltime=08:00:00
dlog="./logs"
nproc=16
nth=32
ntaskspnode=$((${nproc}/${nodes}))
wkdir="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/ex001_GarnerRun/run"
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
