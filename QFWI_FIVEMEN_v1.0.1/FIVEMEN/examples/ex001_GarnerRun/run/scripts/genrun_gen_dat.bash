#!/bin/bash

# Run parameters
verb=y		# Whether in verbose mode or not, default=n
prog=y		# Whether print time step progress or not, default=n
snap=y		# Whether output snapshots or not, default=n
lp=n			# Whether conduct (k domain) low-pass filter, default=n
nproc=8	# Number of processes
nth=16	# Number of threads per process, default=1
nsdt=5		# Time sampling rate for wavefield snapshots (only used for snap=y), default=1
swp=1.		# Switch for the phase correction, default=1
swa=1.		# Switch for the amplitude correction, default=1
geot=1           	# Type of the geophone (1-hydrophone; 2-vertical geophone; 3-vertical strain measurement)

# Input files
f_c0=c0t	# Flag for the reference phase velocity model
f_Q=Qt		# Flag for the Q model
f_rho=rho	# Flag for the density model
f_src=src	# Flag for the source locations
f_rec=rec	# Flag for the receiver locations
f_stf=stf	# Flag for the source time functions

# Output files
suffix=""               # Suffix of the output file
projname=ex001	# Project name (prefix of the RSF files)
Fseis=dat${suffix}.rsf	# Seismogram file
Fsnap=snap${suffix}.rsf	# Wavefield snapshot file

# Path for the Parfile, executable, and the run script
Fpar="../PARFILE"
Dbin="/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/../FIVEMEN_4DK/bin/"
EXE="${Dbin}fivemen_for"
Fscr="../run_gen_dat${suffix}.bash"

# Fetch parameters from PARFILE
npml=`tr -d ' \t' < ${Fpar} | awk -v flag="npml" -F'[=#]' '{if ($1==flag) print $2}'`
f0=`tr -d ' \t' < ${Fpar} | awk -v flag="f0" -F'[=#]' '{if ($1==flag) print $2}'`
f0m=`tr -d ' \t' < ${Fpar} | awk -v flag="f0m" -F'[=#]' '{if ($1==flag) print $2}'`
fc=`tr -d ' \t' < ${Fpar} | awk -v flag="fc" -F'[=#]' '{if ($1==flag) print $2}'`
dt=`tr -d ' \t' < ${Fpar} | awk -v flag="dt" -F'[=#]' '{if ($1==flag) print $2}'`
tmax=`tr -d ' \t' < ${Fpar} | awk -v flag="tmax" -F'[=#]' '{if ($1==flag) print $2}'`
c0=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_c0}" -F'[=#]' '{if ($1==flag) print $2}'`
Q=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_Q}" -F'[=#]' '{if ($1==flag) print $2}'`
rho=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rho}" -F'[=#]' '{if ($1==flag) print $2}'`
src=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_src}" -F'[=#]' '{if ($1==flag) print $2}'`
rec=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_rec}" -F'[=#]' '{if ($1==flag) print $2}'`
stf=`tr -d ' \t' < ${Fpar} | awk -v flag="${f_stf}" -F'[=#]' '{if ($1==flag) print $2}'`

# Overide PARFILE parameters (npml, f0, f0m, dt, tmax...)

# Generate the string of the run command
cmd="mpirun -np ${nproc} ${EXE} verb=${verb} prog=${prog} snap=${snap} lp=${lp} npml=${npml} nth=${nth} nsdt=${nsdt} f0=${f0} f0m=${f0m} fc=${fc} dt=${dt} tmax=${tmax} swp=${swp} swa=${swa} geot=${geot} c0=${c0} rho=${rho} Q=${Q} src=${src} rec=${rec} stf=${stf} fseis=${projname}_${Fseis} fsnap=${projname}_${Fsnap}"

echo "#!/bin/bash" > ${Fscr} 
echo ${cmd} >> ${Fscr}
chmod +x ${Fscr}
