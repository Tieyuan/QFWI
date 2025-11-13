#!/bin/bash

# Run parameters
verb=y		# Whether in verbose mode or not, default=n
prog=n		# Whether print time step progress or not, default=n
Qcom=y		# Whether conduct the Q-compensation strategy, default=n
usedmask=y	# Whether use data masking, default=n
usegmask=y	# Whether use gradient (migration image) masking, default=n
nproc=8	# Number of processes
nth=16		# Number of threads per process, default=1

# Input files
projname=ex001   		# Project name (prefix of the RSF files)
f_c0=c0				# Flag for the reference phase velocity model
f_Q=Q				# Flag for the Q model
f_rho=rho			# Flag for the density model
f_src=src			# Flag for the source locations
f_rec=rec			# Flag for the receiver locations
f_stf=stf			# Flag for the source time functions
Fdat=${projname}_dat.rsf	# Observed data
Fdmask=${projname}_dmask.rsf	# Data mask
Fgmask=${projname}_gmask.rsf	# Gradient (migration image) mask

# Output files
suffix=""		# suffix of the output file and job script
Fimg=img${suffix}.rsf	# Migration image

# Path for the Parfile, executable, and the run script
Fpar="../PARFILE"
Dbin="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/../FIVEMEN_4DK/bin/"
EXE="${Dbin}fivemen_rtm"
Fscr="../run_rtm${suffix}.bash"

# Fetch parameters from PARFILE
npml=`tr -d ' \t' < ${Fpar} | awk -v flag="npml" -F'[=#]' '{if ($1==flag) print $2}'`
f0=`tr -d ' \t' < ${Fpar} | awk -v flag="f0" -F'[=#]' '{if ($1==flag) print $2}'`
f0m=`tr -d ' \t' < ${Fpar} | awk -v flag="f0m" -F'[=#]' '{if ($1==flag) print $2}'`
fc=`tr -d ' \t' < ${Fpar} | awk -v flag="fc" -F'[=#]' '{if ($1==flag) print $2}'`
c0=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_c0}" -F'[=#]' '{if ($1==flag) print $2}'`
Q=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_Q}" -F'[=#]' '{if ($1==flag) print $2}'`
rho=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rho}" -F'[=#]' '{if ($1==flag) print $2}'`
src=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_src}" -F'[=#]' '{if ($1==flag) print $2}'`
rec=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rec}" -F'[=#]' '{if ($1==flag) print $2}'`
stf=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_stf}" -F'[=#]' '{if ($1==flag) print $2}'`

# Overide PARFILE parameters (npml, f0, f0m, ...)

# Generate the string of the run command
cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} Qcom=${Qcom} usedmask=${usedmask} usegmask=${usegmask} npml=${npml} nth=${nth} f0=${f0} f0m=${f0m} fc=${fc} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${stf} dat=${Fdat} dmask=${Fdmask} gmask=${Fgmask} img=${projname}_${Fimg}"

echo "#!/bin/bash" > ${Fscr} 
echo ${cmd} >> ${Fscr}
chmod +x ${Fscr}
