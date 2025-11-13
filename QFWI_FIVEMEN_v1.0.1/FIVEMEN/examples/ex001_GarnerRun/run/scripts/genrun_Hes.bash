#!/bin/bash

# Run parameters
verb=y		# Whether in verbose mode or not
prog=n		# Whether print time step progress or not
srt=y		# Whether conduct source region taper (SRT)
mscale=y	# Whether conduct parameter scaling
usedmask=n	# Whether use data masking
gnh=y		# Whether to apply the Gauss-Newton approximation
nproc=8	# Number of processes
nth=16		# Number of threads per process
c0mu=8000	# Upper limit (roughly) of phase velocity (only used for mscale=y), default = 8000
c0ml=1000	# Lower limit (roughly) of phase velocity (only used for mscale=y), default = 1000
Qu=1000		# Upper limit (roughly) of Q (only used for mscale=y), default = 1000
Ql=5		# Lower limit (roughly) of Q (only used for mscale=y), default = 5
crefsrc=2700	# Source side reference velocity (SRT), default = 3000
crefrec=2700	# Receiver side reference velocity (SRT), default = 3000
sigsrtratio=.25	# Ratio of sigma over wavelength (SRT), default = .25
rsrtratio=1.	# Ratio of SRT radius over wavelength (SRT), default = 1
nucHes=1.	# Velocity scatterer for the Hessian matrix computation
nugHes=1.	# Attenuation scatterer for the Hessian matrix computation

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

# Output files
suffix=""
F_Hescc=${projname}_Hescc${suffix}.rsf	# c part of the Hessian matrix with velocity scatterer
F_Hesgc=${projname}_Hesgc${suffix}.rsf	# gamma part of the Hessian matrix with velocity scatterer
F_Hescg=${projname}_Hescg${suffix}.rsf	# c part of the Hessian matrix with attenuation scatterer
F_Hesgg=${projname}_Hesgg${suffix}.rsf	# gamma part of the Hessian matrix with attenuation scatterer

# Path for the Parfile, executable, and the run script
Fpar="../PARFILE"
Dbin="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/../FIVEMEN_4DK/bin/"
EXE="${Dbin}dev_Hes"
Fscr="../run_Hes.bash"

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
c0=model/c0f_upc.rsf

# Generate the string of the run command
cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} srt=${srt} mscale=${mscale} usedmask=${usedmask} gnh=${gnh} npml=${npml} nth=${nth} f0=${f0} f0m=${f0m} fc=${fc} c0mu=${c0mu} c0ml=${c0ml} Qu=${Qu} Ql=${Ql} crefsrc=${crefsrc} crefrec=${crefrec} sigsrtratio=${sigsrtratio} rsrtratio=${rsrtratio} nucHes=${nucHes} nugHes=${nugHes} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${stf} dat=${Fdat} dmask=${Fdmask} Hescc=${F_Hescc} Hesgc=${F_Hesgc} Hescg=${F_Hescg} Hesgg=${F_Hesgg}"

echo "#!/bin/bash" > ${Fscr} 
echo ${cmd} >> ${Fscr}
chmod +x ${Fscr}
