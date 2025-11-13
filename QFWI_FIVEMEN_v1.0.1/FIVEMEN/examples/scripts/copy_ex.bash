#!/bin/bash

#############################################
# User parameters
exid0="ex05"            # Example index (old)
exnm0="Volve_test"  # Example name (old)
exid="ex001"		# Example index (new)
exnm="GarnerRun"	# Example name (new)

#############################################
# Figure out absolute directories
cd ..
wdir=`pwd`                      # Work directory
edir0=${wdir}/${exid0}_${exnm0} # Example directory (old)
edir=${wdir}/${exid}_${exnm}    # Example directory (new)
ddir=`echo $DATAPATH`           # Madagascar data directory

#############################################
# Define functions
mknedir () {            # Make directory if not exist
  if [ ! -d "$1" ]
  then
    mkdir -p $1
  fi
}

change_exid () {	# Change the exid number of the script
  scr=$1
  exid0=$2
  exnm0=$3
  exid=$4
  exnm=$5

  sed -i "s#${exid0}_${exnm0}#${exid}_${exnm}#g" ${scr}
  sed -i "s#${exid0}#${exid}#g" ${scr}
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
cp ${edir0}/run/PARFILE ${edir}/run/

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
  cp ${edir0}/run/scripts/${scr} .
  change_exid ${scr} ${exid0} ${exnm0} ${exid} ${exnm}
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
  cp ${edir0}/slurm/scripts/${scr} .
  change_exid ${scr} ${exid0} ${exnm0} ${exid} ${exnm}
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
  cp ${edir0}/pbs/scripts/${scr} .
  change_exid ${scr} ${exid0} ${exnm0} ${exid} ${exnm}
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
  cp ${edir0}/post_proc/scripts/${scr} .
  change_exid ${scr} ${exid0} ${exnm0} ${exid} ${exnm}
done
