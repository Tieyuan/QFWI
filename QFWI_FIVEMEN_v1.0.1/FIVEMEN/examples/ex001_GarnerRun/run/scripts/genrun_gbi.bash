#!/bin/bash

# Run parameters
verb=y		# Whether in verbose mode or not, default=n
prog=n		# Whether print time step progress or not, default=n
upc=y		# Whether update velocity or not, default=y
upg=y		# Whether update attenuation or not, default=y
Qcom=n		# Whether conduct the Q-compensation strategy, default=n
srt=y			# Whether conduct source region taper (SRT), default=n
mscale=y		# Whether conduct parameter scaling, default=n
usedmask=n	# Whether use data masking, default=n
usegmask=y	# Whether use gradient masking, default=n
domker=y       	# Whether use the dominant kernel (L0 for c, L2 for gamma), default=n
usePC=n		# Whether to apply (multiparameter) preconditioner, default=n
usesmo=y		# Whether to smooth search directions, default=n
usehorf=n		# Whether to use horizontal filter (k-domain low-pass), default=n
oip=y		# Whether output intermediate products, default=n
earstop=n		# Whether apply early stop (objective function slope criteria), default=n
nproc=8	# Number of processes
nth=16	# Number of threads per process, default=1
obj=1		# Type of the obj. func. (1-waveform; 2-traveltime; 3-amplitude; 4-envelope; 6-normalized waveform), default=1
rint=1		# Interpolation rate (only used for obj=2), default=1
iopt=3		# Optimization method (1-PSD, 2-PCG_FR, 3-PCG_PR, 4-LBFGS), default=1
mlbfgs=8		# L-BFGS parameter (number of s/y storage), default=5
itermax=5		# Maximum iteration, default=10
ils=1           	# Line search method (1-coupled, 2-preferred coupled, 3-separate, 4-single scalar), default=1
nJ=3			# Number of points for objective function slope estimation, default=3
c0mu=8000	# Upper limit (roughly) of phase velocity (only used for mscale=y), default=8000
c0ml=1000		# Lower limit (roughly) of phase velocity (only used for mscale=y), default=1000
Qu=1000		# Upper limit (roughly) of Q (only used for mscale=y), default=1000
Ql=5			# Lower limit (roughly) of Q (only used for mscale=y), default=5
isigmax=.5		# Standard deviation (grid-points) of x-dir. for smoothing (if usesmo=true), default=2
isigmaz=.5		# Standard deviation (grid-points) of z-dir. for smoothing (if usesmo=true), default=2
fcxhor=1e4		# X-dir. Cut-off freq. of the horizontal low-pass filter (if usehorf=y), default=1e4
fczhor=1e4		# Z-dir. Cut-off freq. of the horizontal low-pass filter (if usehorf=y), default=1e4
crefsrc=3000	# Source side reference velocity (SRT), default=3000
crefrec=3000	# Receiver side reference velocity (SRT), default=3000
sigsrtratio=.1	# Ratio of sigma over wavelength (SRT), default=.25
rsrtratio=1.		# Ratio of SRT radius over wavelength (SRT), default=1
lspertc=1e-5	# Perturbation ratio of velocity (c) for line search, default=1e-4
lspertg=1e-5	# Perturbation ratio of attenuation (gamma) for line search, default=1e-4
dctol=1e-5		# Minimum tolerance of velocity update, default=1e-5
dgtol=1e-5		# Minimum tolerance of attenuation update, default=1e-5
Jtol=1e-2		# Objective function slope threshold, default=1e-2
lmmode=n        	# Run in the limited memory mode, default=n
eps1=1e-2       	# Propagation velocity damping factor of the inverse of the diagonal pseudo Hessian
eps2=1e-2       	# Q damping factor of the inverse of the diagonal pseudo Hessian
s1PC=1.         	# Propagation velocity preconditioner weighting
s2PC=100.        	# Q damping factor preconditioner weighting
estfsoff=375.     	# Shortest offset for source estimation
estfloff=575.     	# Longest offset for source estimation
estecuts=0.0       # Source estimation early stop time
estecut=0.1        	# Source estimation early cutoff time
estlcut=9.9         # Source estimation later cutoff time
estlcuts=10.    	# Source estimation later stop time
estfecuts=0.0          # source estimation low frequency stop time
estfecut=0.1          # source estimation  low frequency cutoff time
estflcut=9.9          # source estimation high frequency cutoff time
estflcuts=10.          # source estimation high frequency stop time
srcestdel=1e-3  	# Source estimation filter delta
srcestkap=0.    	# Source estimation filter kappa
depthsw=0.      	# Scaling preconditioner with depth z^depthsw (default=0 to turn off)
useestf=n        	# Whether in source estimation mode or not
geot=1            	# Type of the geophone (1-hydrophone; 2-vertical geophone; 3-vertical strain measurement)
nestiter=1            # Estimate source every nestiter iterations

bdir=$DATAPATH	# binary file directory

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
Fgmask=${projname}_gmask.rsf	# Gradient mask
FPC=${projname}_PC.rsf		# Multiparameter preconditioner (Pcc-Pcg-Pgc-Pgg)

# Output files
suffix=""	# Suffix of the output file
FHc=Hc${suffix}.rsf	# update history of c (velocity), optional
FHg=Hg${suffix}.rsf	# update history of gamma (attenuation), optional
Fsyn=syn${suffix}.rsf	# synthetic seismograms at each iteration, optional
FJ=J${suffix}.rsf		# objective function (and step lengths) at each iteration, optional
FHdc=Hdc${suffix}.rsf	# update (search) direction of c at each iteration, optional
FHdg=Hdg${suffix}.rsf	# update (search) direction of gamma at each iteration, optional
Festf=estf${suffix}.rsf	# estimated source signature at each iteration, optional
Fc0f=c0f${suffix}.rsf	# Phase velocity model at frequency f0m (final)
FQf=Qf${suffix}.rsf	# Quality factor model (final)

# Path for the Parfile, executable, and the run script
Fpar="../PARFILE"
Dbin="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/../FIVEMEN_4DK/bin/"
if [ ${lmmode} == "y" ]
then
    EXE="${Dbin}fivemen_gbi_lm"
    bdir=${bdir}/${projname}${suffix}
    if [ ! -f ${bdir} ]
    then
        mkdir -p ${bdir}
    fi
else
    EXE="${Dbin}fivemen_gbi"
fi
Fscr="../run_gbi${suffix}.bash"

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
cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} upc=${upc} upg=${upg} Qcom=${Qcom} srt=${srt} mscale=${mscale} usedmask=${usedmask} usegmask=${usegmask} domker=${domker} usePC=${usePC} usesmo=${usesmo} usehorf=${usehorf} oip=${oip} earstop=${earstop} npml=${npml} nth=${nth} obj=${obj} rint=${rint} iopt=${iopt} mlbfgs=${mlbfgs} itermax=${itermax} ils=${ils} nJ=${nJ} f0=${f0} f0m=${f0m} fc=${fc} c0mu=${c0mu} c0ml=${c0ml} Qu=${Qu} Ql=${Ql} isigmax=${isigmax} isigmaz=${isigmaz} fcxhor=${fcxhor} fczhor=${fczhor} crefsrc=${crefsrc} crefrec=${crefrec} sigsrtratio=${sigsrtratio} rsrtratio=${rsrtratio} lspertc=${lspertc} lspertg=${lspertg} dctol=${dctol} dgtol=${dgtol} Jtol=${Jtol} eps1=${eps1} eps2=${eps2} s1PC=${s1PC} s2PC=${s2PC} estfsoff=${estfsoff} estfloff=${estfloff} estecuts=${estecuts} estecut=${estecut} estlcut=${estlcut} estlcuts=${estlcuts} estfecuts=${estfecuts} estfecut=${estfecut} estflcut=${estflcut} estflcuts=${estflcuts} srcestdel=${srcestdel} srcestkap=${srcestkap} depthsw=${depthsw} geot=${geot} useestf=${useestf} nestiter=${nestiter} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${stf} dat=${Fdat} dmask=${Fdmask} gmask=${Fgmask} PC=${FPC} Hc=${projname}_${FHc} Hg=${projname}_${FHg} syn=${projname}_${Fsyn} J=${projname}_${FJ} Hdc=${projname}_${FHdc} Hdg=${projname}_${FHdg} estf=${projname}_${Festf} c0f=${projname}_${Fc0f} Qf=${projname}_${FQf} bdir=${bdir}"

echo "#!/bin/bash" > ${Fscr} 
echo ${cmd} >> ${Fscr}
chmod +x ${Fscr}
