#!/bin/bash

# Run parameters
verb=y		# Whether in verbose mode or not
prog=y		# Whether print time step progress or not
Qcom=n		# Whether conduct the Q-compensation strategy
srt=y		# Whether conduct source region taper (SRT)
mscale=y	# Whether conduct parameter scaling
usedmask=n	# Whether use data masking
usegmask=y      # Whether use gradient masking
domker=n	# Whether use the dominant kernel (L0 for c, L2 for gamma)
usesmo=n        # Whether to smooth search directions
snap=n          # Whether output snapshots or not, default=n
nproc=8	# Number of processes
nth=16	# Number of threads per process
obj=1		# Type of the objective function (1-waveform; 2-traveltime; 3-amplitude; 4-envelope), default = 1
rint=1		# Interpolation rate (only used for obj=2), default = 1
nsdt=5          # Time sampling rate for wavefield snapshots (only used for snap=y), default=1
c0mu=8000	# Upper limit (roughly) of phase velocity (only used for mscale=y), default = 8000
c0ml=1000	# Lower limit (roughly) of phase velocity (only used for mscale=y), default = 1000
Qu=1000		# Upper limit (roughly) of Q (only used for mscale=y), default = 1000
Ql=5		# Lower limit (roughly) of Q (only used for mscale=y), default = 5
isigmax=.5      # standard deviation (in grid-points) of the x-direction for smoothing (if usesmo=true)
isigmaz=.5      # standard deviation (in grid-points) of the z-direction for smoothing (if usesmo=true)
crefsrc=3000	# Source side reference velocity (SRT), default = 3000
crefrec=3000	# Receiver side reference velocity (SRT), default = 3000
sigsrtratio=.1	# Ratio of sigma over wavelength (SRT), default = .25
rsrtratio=1.	# Ratio of SRT radius over wavelength (SRT), default = 1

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
Fgmask=${projname}_gmask.rsf    # Gradient mask

# Output files
suffix=""   			# Suffix of the output file
FKc=Kc${suffix}.rsf		# Velocity kernel
FKg=Kg${suffix}.rsf		# Attenuation kernel
Fsnap=Ksnap${suffix}.rsf	# Wavefield snapshot file

# Path for the Parfile, executable, and the run script
Fpar="../PARFILE"
Dbin="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/../FIVEMEN_4DK/bin/"
EXE="${Dbin}fivemen_ker"
Fscr="../run_kernel${suffix}.bash"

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
cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} Qcom=${Qcom} srt=${srt} mscale=${mscale} usedmask=${usedmask} usegmask=${usegmask} domker=${domker} usesmo=${usesmo} snap=${snap} npml=${npml} nth=${nth} obj=${obj} rint=${rint} nsdt=${nsdt} f0=${f0} f0m=${f0m} fc=${fc} c0mu=${c0mu} c0ml=${c0ml} Qu=${Qu} Ql=${Ql} isigmax=${isigmax} isigmaz=${isigmaz} crefsrc=${crefsrc} crefrec=${crefrec} sigsrtratio=${sigsrtratio} rsrtratio=${rsrtratio} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${stf} dat=${Fdat} dmask=${Fdmask} gmask=${Fgmask} Kc=${projname}_${FKc} Kg=${projname}_${FKg} fsnap=${Fsnap}"

echo "#!/bin/bash" > ${Fscr} 
echo ${cmd} >> ${Fscr}
chmod +x ${Fscr}
