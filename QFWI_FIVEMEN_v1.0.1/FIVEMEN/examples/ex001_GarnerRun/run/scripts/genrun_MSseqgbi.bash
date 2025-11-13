#!/bin/bash

# Multi-stage parameters
projname=ex001			# Project name (prefix of the RSF files)
fhilist=(2 4 8)		# High-cut frequency list
npad=400			# Zero padding the source time function
mddir='../model/'		# Model directory
Fdat0=${projname}_dat.rsf	# Original data file

# Run parameters
verb=y          # Whether in verbose mode or not, default=n
prog=n          # Whether print time step progress or not, default=n
upc=y           # Whether update velocity or not, default=y
upg=y           # Whether update attenuation or not, default=y
Qcom=n          # Whether conduct the Q-compensation strategy, default=n
srt=y           # Whether conduct source region taper (SRT), default=n
mscale=y        # Whether conduct parameter scaling, default=n
usedmask=n      # Whether use data masking, default=n
usegmask=y      # Whether use gradient masking, default=n
domker=y        # Whether use the dominant kernel (L0 for c, L2 for gamma), default=n
usePC=n         # Whether to apply (multiparameter) preconditioner, default=n
usesmo=y        # Whether to smooth search directions, default=n
usehorf=n       # Whether to use horizontal filter (k-domain low-pass), default=n
oip=y           # Whether output intermediate products, default=n
earstop=y       # Whether apply early stop (objective function slope criteria), default=n
nproc=8    # Number of processes
nth=16              # Number of threads per process, default=1
obj=1           # Type of the obj. func. (1-waveform; 2-traveltime; 3-amplitude; 4-envelope), default=1
rint=1          # Interpolation rate (only used for obj=2), default=1
iopt=4          # Optimization method (1-PSD, 2-PCG_FR, 3-PCG_PR, 4-LBFGS), default=1
mlbfgs=8        # L-BFGS parameter (number of s/y storage), default=5
itermax=10      # Maximum iteration, default=10
ils=1           # Line search method (1-coupled, 2-preferred coupled, 3-separate), default=1
nJ=3            # Number of points for objective function slope estimation, default=3
c0mu=8000       # Upper limit (roughly) of phase velocity (only used for mscale=y), default=8000
c0ml=1000       # Lower limit (roughly) of phase velocity (only used for mscale=y), default=1000
Qu=1000         # Upper limit (roughly) of Q (only used for mscale=y), default=1000
Ql=5            # Lower limit (roughly) of Q (only used for mscale=y), default=5
isigmax=.5      # Standard deviation (grid-points) of x-dir. for smoothing (if usesmo=true), default=2
isigmaz=.5      # Standard deviation (grid-points) of z-dir. for smoothing (if usesmo=true), default=2
fcxhor=1e4      # X-dir. Cut-off freq. of the horizontal low-pass filter (if usehorf=y), default=1e4
fczhor=1e4      # Z-dir. Cut-off freq. of the horizontal low-pass filter (if usehorf=y), default=1e4
crefsrc=1500    # Source side reference velocity (SRT), default=3000
crefrec=1500    # Receiver side reference velocity (SRT), default=3000
sigsrtratio=.25 # Ratio of sigma over wavelength (SRT), default=.25
rsrtratio=1.    # Ratio of SRT radius over wavelength (SRT), default=1
lspertc=1e-5    # Perturbation ratio of velocity (c) for line search, default=1e-4
lspertg=1e-5    # Perturbation ratio of attenuation (gamma) for line search, default=1e-4
dctol=1e-5      # Minimum tolerance of velocity update, default=1e-5
dgtol=1e-5      # Minimum tolerance of attenuation update, default=1e-5
Jtol=1e-2       # Objective function slope threshold, default=1e-2
lmmode=n        # Run in the limited memory mode, default=n
bdir=$DATAPATH  # binary file directory

# Input files
f_c00=c0                        # Flag for the reference phase velocity model
f_Q0=Q                          # Flag for the Q model
f_rho=rho                       # Flag for the density model
f_src=src                       # Flag for the source locations
f_rec=rec                       # Flag for the receiver locations
f_stf0=stf                      # Flag for the original source time functions
f_dat0=${projname}_dat.rsf      # Original data file (in the run dir)
Fdmask=${projname}_dmask.rsf    # Data mask
Fgmask=${projname}_gmask.rsf    # Gradient mask
FPC=${projname}_PC.rsf          # Multiparameter preconditioner (Pcc-Pcg-Pgc-Pgg)
suffix=""       		# Suffix of the output file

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

# Fetch parameters from PARFILE
npml=`tr -d ' \t' < ${Fpar} | awk -v flag="npml" -F'[=#]' '{if ($1==flag) print $2}'`
f0m=`tr -d ' \t' < ${Fpar} | awk -v flag="f0m" -F'[=#]' '{if ($1==flag) print $2}'`
fc=`tr -d ' \t' < ${Fpar} | awk -v flag="fc" -F'[=#]' '{if ($1==flag) print $2}'`
c00=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_c00}" -F'[=#]' '{if ($1==flag) print $2}'`
Q0=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_Q0}" -F'[=#]' '{if ($1==flag) print $2}'`
rho=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rho}" -F'[=#]' '{if ($1==flag) print $2}'`
src=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_src}" -F'[=#]' '{if ($1==flag) print $2}'`
rec=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rec}" -F'[=#]' '{if ($1==flag) print $2}'`
Fstf0=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_stf0}" -F'[=#]' '{if ($1==flag) print $2}'`

#########################################
# Process parameters
wkdir=`pwd`
mddir=${wkdir}/${mddir}
rndir=${wkdir}/..
dt=`sfget < ${rndir}/${Fstf0} d1 | awk -F'[=]' '{print $2}'`
ns=${#fhilist[@]}		# Number of stages

###########################################
# Loop over all the stages
cd ${rndir}
for (( i=0; i<${ns}+1; i++ ))
do
  j=$(($i+1))           		# Stage index
  echo "Working on Stage #${j}"
  ###########################################
  # Low-pass source time function and data
  if (( $i < ${ns} )); then
    fhi=${fhilist[$i]}    		# High-cut frequency
    Fstf="${projname}_stf_s${j}.rsf"	# STF after low-pass
    FFstf="${projname}_Fstf_s${j}.rsf"	# STF spectrum
    Fdat="${projname}_dat_s${j}.rsf"	# Data after low-pass
    sfpad < ${Fstf0} beg1=${npad} end1=${npad} | sfbandpass fhi=${fhi} | sfput o1=0 > ${Fstf}
    sfspectra < ${Fstf} > ${FFstf}
    sfpad < ${Fdat0} beg2=${npad} | sfput o2=0 | sftransp | sfbandpass fhi=${fhi} | sftransp > ${Fdat}
  else
    fhi="NULL"
    Fstf="${projname}_stf_s${j}.rsf"   	# STF all-pass
    FFstf="${projname}_Fstf_s${j}.rsf" 	# STF spectrum
    Fdat="${projname}_dat_s${j}.rsf" 	# Data all-pass
    sfpad < ${Fstf0} beg1=${npad} end1=${npad} | sfput o1=0 > ${Fstf}
    sfspectra < ${Fstf} > ${FFstf}
    sfpad < ${Fdat0} beg2=${npad} | sfput o2=0 > ${Fdat}
  fi

  ###########################################
  # Figure out parameters and output files at different stages (f0, c0)
  
  # Reference frequency (f0)
  df=`sfget < ${FFstf} d1 | awk -F'[=]' '{print $2}'`
  f0=`sfattr < ${FFstf} | grep "max =" | awk -v df=${df} '{printf "%f", ($5-1)*df}'`

  ###########################################
  # Phase 1: Update both velocity and attenuation, but only preserve velocity

  # Input files
  if (( $i < 1)); then
    c0=${c00}
    Q=${Q0}
  else
    c0=${projname}_${Fc0f}
    Q=${projname}_${FQf2}
  fi

  # Output files
  Fscr="${rndir}/run_MSgbi_s${j}_p1${suffix}.bash"
  FHc=Hc_s${j}_p1${suffix}.rsf     # update history of c (velocity), optional
  FHg=Hg_s${j}_p1${suffix}.rsf     # update history of gamma (attenuation), optional
  Fsyn=syn_s${j}_p1${suffix}.rsf   # synthetic seismograms at each iteration, optional
  FJ=J_s${j}_p1${suffix}.rsf       # objective function (and step lengths) at each iteration, optional
  FHdc=Hdc_s${j}_p1${suffix}.rsf   # update (search) direction of c at each iteration, optional
  FHdg=Hdg_s${j}_p1${suffix}.rsf   # update (search) direction of gamma at each iteration, optional
  Fc0f=c0f_s${j}_p1${suffix}.rsf   # Phase velocity model at frequency f0m (final)
  FQf1=Qf_s${j}_p1${suffix}.rsf    # Quality factor model (final)
  
  # Overide PARFILE parameters (npml, f0, f0m, ...)
  
  # Generate the string of the run command
  cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} upc=${upc} upg=${upg} Qcom=${Qcom} srt=${srt} mscale=${mscale} usedmask=${usedmask} usegmask=${usegmask} domker=${domker} usePC=${usePC} usesmo=${usesmo} usehorf=${usehorf} oip=${oip} earstop=${earstop} npml=${npml} nth=${nth} obj=${obj} rint=${rint} iopt=${iopt} mlbfgs=${mlbfgs} itermax=${itermax} ils=${ils} nJ=${nJ} f0=${f0} f0m=${f0m} fc=${fc} c0mu=${c0mu} c0ml=${c0ml} Qu=${Qu} Ql=${Ql} isigmax=${isigmax} isigmaz=${isigmaz} fcxhor=${fcxhor} fczhor=${fczhor} crefsrc=${crefsrc} crefrec=${crefrec} sigsrtratio=${sigsrtratio} rsrtratio=${rsrtratio} lspertc=${lspertc} lspertg=${lspertg} dctol=${dctol} dgtol=${dgtol} Jtol=${Jtol} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${Fstf} dat=${Fdat} dmask=${Fdmask} gmask=${Fgmask} PC=${FPC} Hc=${projname}_${FHc} Hg=${projname}_${FHg} syn=${projname}_${Fsyn} J=${projname}_${FJ} Hdc=${projname}_${FHdc} Hdg=${projname}_${FHdg} c0f=${projname}_${Fc0f} Qf=${projname}_${FQf1} bdir=${bdir}"

  echo "#!/bin/bash" > ${Fscr}
  echo ${cmd} >> ${Fscr}
  chmod +x ${Fscr}

  ###########################################
  # Phase 2: simultaneously update velocity and attenuation

  # Input files
  c0=${projname}_${Fc0f}
  if (( $i < 1)); then
    Q=${Q0}
  else
    Q=${projname}_${FQf2}
  fi

  # Output files
  Fscr="${rndir}/run_MSgbi_s${j}_p2${suffix}.bash"
  FHc=Hc_s${j}_p2${suffix}.rsf     # update history of c (velocity), optional
  FHg=Hg_s${j}_p2${suffix}.rsf     # update history of gamma (attenuation), optional
  Fsyn=syn_s${j}_p2${suffix}.rsf   # synthetic seismograms at each iteration, optional
  FJ=J_s${j}_p2${suffix}.rsf       # objective function (and step lengths) at each iteration, optional
  FHdc=Hdc_s${j}_p2${suffix}.rsf   # update (search) direction of c at each iteration, optional
  FHdg=Hdg_s${j}_p2${suffix}.rsf   # update (search) direction of gamma at each iteration, optional
  Fc0f=c0f_s${j}_p2${suffix}.rsf   # Phase velocity model at frequency f0m (final)
  FQf2=Qf_s${j}_p2${suffix}.rsf    # Quality factor model (final)

  # Overide PARFILE parameters (npml, f0, f0m, ...)

  # Generate the string of the run command
  cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} upc=${upc} upg=${upg} Qcom=${Qcom} srt=${srt} mscale=${mscale} usedmask=${usedmask} usegmask=${usegmask} domker=${domker} usePC=${usePC} usesmo=${usesmo} usehorf=${usehorf} oip=${oip} earstop=${earstop} npml=${npml} nth=${nth} obj=${obj} rint=${rint} iopt=${iopt} mlbfgs=${mlbfgs} itermax=${itermax} ils=${ils} nJ=${nJ} f0=${f0} f0m=${f0m} fc=${fc} c0mu=${c0mu} c0ml=${c0ml} Qu=${Qu} Ql=${Ql} isigmax=${isigmax} isigmaz=${isigmaz} fcxhor=${fcxhor} fczhor=${fczhor} crefsrc=${crefsrc} crefrec=${crefrec} sigsrtratio=${sigsrtratio} rsrtratio=${rsrtratio} lspertc=${lspertc} lspertg=${lspertg} dctol=${dctol} dgtol=${dgtol} Jtol=${Jtol} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${Fstf} dat=${Fdat} dmask=${Fdmask} gmask=${Fgmask} PC=${FPC} Hc=${projname}_${FHc} Hg=${projname}_${FHg} syn=${projname}_${Fsyn} J=${projname}_${FJ} Hdc=${projname}_${FHdc} Hdg=${projname}_${FHdg} c0f=${projname}_${Fc0f} Qf=${projname}_${FQf2} bdir=${bdir}"

  echo "#!/bin/bash" > ${Fscr}
  echo ${cmd} >> ${Fscr}
  chmod +x ${Fscr}

done

exit 0
