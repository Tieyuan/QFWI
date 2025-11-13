#!/bin/bash
f1=2
#flo=10.
#fhi=30.
flo=10.
fhi=40.
#flo=10.
#fhi=50.
nplo=12
nphi=12
dir0=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/05_zeropad

printf -v f2 "%01d" "$f1"
dir1=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/06_bp_transp_f${f2}

# Make directory
if [ ! -d ${dir1}/binary ]
then
    mkdir -p ${dir1}/binary
fi

for f0 in `ls ${dir0}/*.rsf`
do

    filename=`echo ${f0} | awk -F'[/]' '{print $NF}' | awk -F'[.]' '{print $1}'`
    echo "Working on ${filename}"
    sfbandpass < ${dir0}/${filename}.rsf flo=${flo} fhi=${fhi} nplo=${nplo} nphi=${nphi} phase=y | sftransp datapath=${dir1}/binary/ > ${dir1}/${filename}.rsf

done
