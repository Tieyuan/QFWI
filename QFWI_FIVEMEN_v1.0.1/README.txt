DATAPREPROCESSING	  	|	Raw GarnerRun site seismic data and data preprocessing scripts
FIVEMEN	                  	|	2D Frequency-independent Q viscoacoustic wave modeling and inversion with fixed-order fractional Laplacians and GarnerRun site application results
POSTDEPTHMIG	         	|	Near offset poststack depth migration (extended split-step migration)
ROCKPHYSICS               	|	White patchy saturation modeling and gridsearch
RSFDATA 				|	All binaries files (initial models, data, imaging results, etc.) for rsf format (Madagascar)

FIVEMEN is FractIonal Viscoacoustic wavEforM invErsioN package based on the fractional viscoacoustic wave equation, first developed by Guangchi Xing and Tieyuan Zhu, and is now being developed by Donggeon Kim. Written in C (optimized w/ openmp and MPI, io w/ Madagascar), with auxiliary scripts in MATLAB, Forward modeling, RTM (w/ or w/o Q-compensated), FWI (gradient- or Hessian-based), Fréchet kernel, Hessian matrix, Hessian-vector product computation are available.

The package also includes data preprocessing scripts for general field applications, poststack depth migration, and rock physics modeling (White patchy saturation model) and simple gridsearch code to quantitatively interpret inversion results (Vp and Q) along with the field application results on GarnerRun site.

You can refer to the following papers for more details:

Theory (modeling and inversion)

Xing, G., & Zhu, T. (2019). Modeling frequency-independent q viscoacoustic wave propagation in heterogeneous media. Journal of Geophysical Research: Solid Earth, 124 (11), 11568-11584. doi: https://doi.org/10.1029/2019JB017985

Xing, G., & Zhu, T. (2024). Advancing attenuation estimation through integration of the hessian in multiparameter viscoacoustic full-waveform inversion. Geophysics, 89 (5), R429-R442. doi: 10.1190/geo2023-0634.1

Application (offshore case)

Kim, D., & Zhu, T. (2025). Why do seismic attenuation models enhance time-lapse imaging? A 2d viscoacoustic full-waveform inversion case study from the volve field. Geophysics, 90 (4), B193-B207. doi: 10.1190/geo2024-0793.1646

Index

- Getting started with FIVEMEN
- GarnerRun seismic data preprocessing
- Poststack depth migration
- White patchy saturation modeling and gridsearch

Note that this package relies on MATLAB, Madagascar, Python and several external libraries. Please see details below.

*************************Getting started with FIVEMEN*************************

0. Preparation

0.1. Install Madagascar

Follow the instructions on the official website (https://www.reproducibility.org/wiki/Main_Page)

0.2. Set up the data path 

If you work on your cluster, I recommend pointing the $DATAPATH variable to your own “scratch”. In my case, I modified the $DATAPATH variable in file $RSFROOT/share/madagascar/etc/env.sh with the line
export DATAPATH=/jet/home/dkim8/RSFDATA/
or
export DATAPATH=/ocean/projects/ees230022p/dkim8/RSFDATA/
Of course, you need to mkdir this $DATAPATH. To make sure, you can test using echo:
echo $DATAPATH

0.3. Set up dependencies

Please make sure the dependencies (gcc, openmpi, Madagascar, matlab, and additional libraries such as fftw and gsl) are ready on your machine. Please refer to Makefile in 'YOUR_FIVEMEN_DIR/FIVENMEN_4DK/src' and modify the paths for libraries in your cluster.

1. Installation

Change directory to the source code directory (YOUR_FIVEMEN_DIR/FIVEMEN_4DK/src), and compile the code:
make clean
make
You should be able to find the executables in the directory YOUR_FIVEMEN_DIR/FIVEMEN_4DK/bin

2. Forward modeling

2.1. Set up the example folder

Change directory to YOUR_FIVEMEN_DIR/examples/scripts
Run the command:
./gen_ex.bash
This will follow the template folder to generate a new “example” folder (ex01_onesrc in this case) with your parameters in gen_ex.bash

2.2. Generate model (and geometry, wavelet etc.)

Change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run/scripts
Open MATLAB (I would recommend the “no desktop” mode)
matlab -nodesktop
gen_model
This script can generate simple synthetic model files as well as the geometry and wavelet (stf) files in ex01_onesrc/run/model

2.3. Generate the run script

Change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run/scripts
Run the command:
./genrun_gen_dat.bash
This command will use the parameters from both genrun_gen_dat.bash and PARFILE to generate a run script (YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run/run_gen_dat.bash)

2.4. Run forward modeling (local)
Change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run
And just go ahead and run
./run_gen_dat.bash
The output file is ex01_dat.rsf. You can check it using the Madagascar command:
sfgrey < ex01_dat.rsf | sfpen

3. Kernel

3.1. Generate gradient (kernel) mask

In MATLAB, change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/post_proc/scripts
Run the command:
gen_gmask
You should get a file ex01_gmask.rsf in your run directory (YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run)

3.2. Generate the run script

Change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run/scripts
Run the command:
./genrun_kernel.bash
This command will use the parameters from both genrun_kernel.bash and PARFILE to generate a run script (YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run/run_kernel.bash)

3.3. Run kernel computation

As with 2.4, we run the kernel computation locally for now. Just change directory to YOUR_FIVEMEN_DIR/examples/ex01_onesrc/run and run
./run_kernel.bash
The output files are ex01_Kc.rsf (velocity kernel) and ex01_Kg.rsf (attenuation kernel). Again, you can check using Madagascar commands. For example, to check the velocity kernel:
sfgrey < ex01_Kc.rsf color=j scalebar=y | sfpen

4. FWI

Next, we run a simple FWI example with the same model but with more sources (eight). We run this example with eight processes (nproc = 8, one for each source, MPI) and each process has three threads (nth = 3, openmp). And instead of locally, we run the jobs on the cluster.

4.1. Set up the example folder

Change directory to YOUR_FIVEMEN_DIR/examples/scripts
Modify the file gen_ex.bash:
exid="ex02" 
exnm="eightsrc"
nproc=8
nth=3
Run the command 
./gen_ex.bash
This will generate a new example folder (ex02_eightsrc).

4.2. Generate model

Very similar to 2.2, first change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run/scripts
To have multiple sources, modify the file gen_model.m by changing “nsrc = 1” to “nsrc = 8”.
Open MATLAB (I would recommend the “no desktop” mode)
module load matlab
matlab -nodesktop
gen_model
This script generates all the model files (initial models and target models) as well as the geometry and wavelet (stf) files in ex02_eightsrc/run/model

4.3. Run forward modeling

Change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run/scripts
Modify the genrun_gen_dat.bash by changing “prog=y” to “prog=n” in order to suppress the progress update in the job log.
Run the command:
./genrun_gen_dat.bash
A run script (YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run/run_gen_dat.bash) will be generated.
Change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/scripts. In the file gen_pbs.bash, change “email=xxxxx” to your own email address.
***********Note: Please make sure you change this email address, otherwise I will be bombarded by tons of emails.
Run the command
./gen_pbs.bash
This will use generate a pbs script (YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/gen_dat.pbs) using the run script just generated (run_gen_dat.bash). The pbs information has been set up in the step 4.1. 
Then change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/, and submit the pbs job:
qsub gen_dat.pbs
You can check out your job status using:
qstat -nu your_psu_id
When the job is done, you will get the result ex02_dat.rsf in your run directory YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run, and a pbs job log in directory YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/logs

4.4. Run FWI

Like step 3.1, first generate the gradient mask to mask the source and receiver locations. In MATLAB, change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/post_proc/scripts
Run the command:
gen_gmask
You should get a file ex02_gmask.rsf in your run directory YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run
Change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run/scripts
Run the command:
./genrun_gbi.bash
An FWI run script (YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run/run_gbi.bash) will then be generated.
Change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/scripts. 
In the file gen_pbs.bash, make the following modifications:
runfile=run_gbi.bash
pbsname=gbi
jobname=gbi
Then run the command
./gen_pbs.bash
As with the forward modeling, a pbs script (YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/gbi.pbs) is generated using the run script (run_gbi.bash).
Then change directory to YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/, and submit the pbs job:
qsub gbi.pbs
This job should be complete in around 3-4 min, and the log of this job will be saved in YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/pbs/logs
After completion, change directory to the run directory (YOUR_FIVEMEN_DIR/examples/ex02_eightsrc/run), and you will find the output files of the FWI job:
ex02_syn.rsf	|	synthetics at each iteration
ex02_Hdc.rsf	|	velocity update direction at each iteration
ex02_Hdg.rsf	|	attenuation update direction at each iteration
ex02_Hc.rsf	|	velocity model at each iteration
ex02_Hg.rsf	|	attenuation model at each iteration
ex02_J.rsf	|	misfit and step lengths (for both velocity and attenuation) at each iteration
ex02_c0f.rsf	|	final phase velocity model
ex02_Qf.rsf	|	final Q model
You can check out the final phase velocity (c0) and attenuation (1/Q) models using the Madagascar commands:
sfgrey < ex02_c0f.rsf color=j scalebar=y bias=3000 | sfpen
sfmath < ex02_Qf.rsf output=1/input | sfgrey color=j scalebar=y bias=0.01 | sfpen

5. FWI on GarnerRun site

To reproduce the FWI results on GarnerRun site (kim et al., 2025), you can run run_hbi_f*.bash (local) or submit hbi_f*.job (cluster) via
qsub gbi.pbs
located in YOUR_FIVEMEN_DIR/examples/ex001_GarnerRun/run or YOUR_FIVEMEN_DIR/examples/ex001_GarnerRun/slurm
Note that GarnerRun site study uses Newton-conjugate gradient framework (hbi) and slurm instead of pbs.
All the final results are also included in YOUR_FIVEMEN_DIR/examples/ex001_GarnerRun/
***********Note: Please make sure you copy all the binary files in the RSFDATA directory (*.rsf@ or *.bin) in your $DATAPATH
***********Note: current hbi application on GarnerRun site is assuming large memory (> 128 GB), multi-CPU nodes. You can activate limited memory mode, but some modules for field applications (iterative source estimation, arbitrary source and receiver positioning using Kaiser-windowed sinc functions, diagonal pseudo-Hessian preconditioning, (vertical) particle velocity/strain rate data inversion, etc.) are not avaiable under current version. For field applications of FIVEMEN, I recommend you to run your examples with supercomputer or use gbi for local workstation
***********Note: Please make sure you use appropriate paths when you run scripts

*************************GarnerRun seismic data preprocessing*************************

The raw GarnerRun site seismic data in sgy format and scripts for data preprocessing used in the GarnerRun site case study (kim et al., 2025) are included in the DATAPREPROCESSING directory. You can use data preprocessing scripts in the GXscripts directory. Sequentially run
./s01_convert_sgy_to_rsf.bash
to
./s09_cat_shot_dmask.bash
***********Note: Please make sure you modify the paths of directories in the scripts (i.e., /ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/ to YOUR_DATAPREPROCESSING_DIR/)

*************************Poststack depth migration*************************

The POSTDEPTHMIG directory includes conversion from common-shot gathers into common-mid point gathers, simple elevation correction, and near offset brute stacking. Then, poststack depth migration is applied to the stack section by sequentially running
./s01_stack_time_near.m
and
./s02_time2depth_mig.bash

*************************White patchy saturation modeling and gridsearch*************************

The ROCKPHYSICS directory includes python script for White–Dutta patchy-saturation modeling (quasi-static, two fluids) and gridsearch to translate inverted Vp and Q into porosity and fluid saturation information. Use WHITEMODELGRIDSEARCH.py


