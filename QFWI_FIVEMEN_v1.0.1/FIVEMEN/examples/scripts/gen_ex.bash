#!/bin/bash

#############################################
# User parameters
exid="ex001"		# Example index
exnm="GarnerRun"	# Example name
tdir="./template"	# Relative template directory
nproc=8
nth=16
bdir="../FIVEMEN_4DK/bin/"	# Binary directory

#############################################
# Figure out absolute directories
cd ..
wdir=`pwd`                      # Work directory
tdir=${wdir}/${tdir}            # Template directory
edir=${wdir}/${exid}_${exnm}    # Example directory
Dbin=${wdir}/${bdir}            # Binary directory
ddir=`echo $DATAPATH`		# Madagascar data directory

#############################################
# Define functions
mknedir () {		# Make directory if not exist
  if [ ! -d "$1" ]
  then
    mkdir -p $1
  fi
}

edit_script () {	# Edit script
  scr=$1
  # Bash scripts
  sed -i "s#projname=5MTODO#projname=${exid}#g" ${scr}
  sed -i "s#nproc=5MTODO#nproc=${nproc}#g" ${scr}
  sed -i "s#nth=5MTODO#nth=${nth}#g" ${scr}
  sed -i "s#Dbin=5MTODO#Dbin=\"${Dbin}\"#g" ${scr}
  sed -i "s#edir5MTODO#${edir}#g" ${scr}
  sed -i "s#jobname=5MTODO#jobname=${exid}#g" ${scr}
  sed -i "s#prefix=\"../5MTODO#prefix=\"../${exid}#g" ${scr}
  # MATLAB scripts
  sed -i "s#projname5MTODO#${exid}#g" ${scr}
  sed -i "s#ddir5MTODO#${ddir}#g" ${scr}
}

#############################################
# Generate folder structure
mknedir ${edir}
cd ${edir}
mknedir run
mknedir post_proc
mknedir slurm
mknedir pbs
cd ${edir}/run
mknedir scripts
cd ${edir}/post_proc
mknedir scripts results
cd ${edir}/slurm
mknedir logs
mknedir scripts
cd ${edir}/pbs
mknedir logs
mknedir scripts

#############################################
# Run directory
echo "Setting up the RUN directory..."

cp ${tdir}/run/PARFILE ${edir}/run/

script_list=(
	gen_model.m
	gen_scalar.m
	genrun_gen_dat.bash
	genrun_rtm.bash
	genrun_kernel.bash
	genrun_gbi.bash
	genrun_Hnu.bash
	genrun_Hes.bash
	genrun_hbi.bash
	genrun_MSgbi.bash
	genrun_MSseqgbi.bash
	extract_cQ.bash
	)

cd ${edir}/run/scripts
for scr in ${script_list[*]}
do
  cp ${tdir}/run/scripts/${scr} .
  edit_script ${scr}
done

#############################################
# Slurm directory
echo "Setting up the Slurm directory..."

script_list=(
	gen_slurm.bash
	)

cd ${edir}/slurm/scripts
for scr in ${script_list[*]}
do
  cp ${tdir}/slurm/scripts/${scr} .
  edit_script ${scr}
done

#############################################
# Slurm directory
echo "Setting up the pbs directory..."

script_list=(
	gen_pbs.bash
	gen_MS_pbs.bash
	gen_MSseq_pbs.bash
	submit_MS_pbs.bash
	submit_MSseq_pbs.bash
	)

cd ${edir}/pbs/scripts
for scr in ${script_list[*]}
do
  cp ${tdir}/pbs/scripts/${scr} .
  edit_script ${scr}
done

#############################################
# Post-Proc directory
echo "Setting up the Post-Proc directory..."

script_list=(
	gen_dmask.m
	gen_gmask.m
	collect_data.m
	gen_dmask_matdat.m
	gen_PC2.m
	collect_kernel.m
	collect_gbi.m
	collect_hbi.m
	)

cd ${edir}/post_proc/scripts
for scr in ${script_list[*]}
do
  cp ${tdir}/post_proc/scripts/${scr} .
  edit_script ${scr}
done



