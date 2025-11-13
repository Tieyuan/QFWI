#!/bin/bash

#############################################
# User parameters

ns=4
email=Your_Email_Addr
nodes=4
ppn=24
walltime=02:00:00
dlog="./logs"
nproc=8
nth=16
wkdir="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/ex001_GarnerRun/run"
suffix=""

for (( i=1; i<=${ns}; i++ ))
do
for (( ip=1; ip<=2; ip++ ))
do
runfile=run_MSgbi_s${i}_p${ip}${suffix}.bash
pbsname=MSgbi_s${i}_p${ip}${suffix}
jobname=ex001_s${i}_p${ip}

#############################################
# Process and overide parameters

pbsfile="../${pbsname}.pbs"
runfile="../../run/${runfile}"
run_command=`sed -n '2p' ${runfile} | awk '{for (i=4;i<=NF;++i) printf "%s ",$i}'`

#############################################
# Generate PBS file

cat << EOF > ${pbsfile}
#!/bin/bash
#PBS -N ${jobname}
#PBS -M ${email}
#PBS -m abe
#PBS -A open
#PBS -l nodes=${nodes}:ppn=${ppn}:stmem
#PBS -l walltime=${walltime}
#PBS -l feature=rhel7 
#PBS -j oe
#PBS -o ${dlog}

echo "Host name: \`hostname\`"
echo "Job Begin: \`date\`"

wkdir=${wkdir}
cd \${wkdir}

mpirun -np ${nproc} --map-by node:PE=${nth} -x MXM_LOG_LEVEL=error ${run_command}

echo "Job End: \`date\`"
EOF

done
done
