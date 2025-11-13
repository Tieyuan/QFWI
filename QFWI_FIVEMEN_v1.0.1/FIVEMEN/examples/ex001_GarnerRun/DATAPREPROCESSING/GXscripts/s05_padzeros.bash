#!/bin/bash
npad=400	# number of zeros (dt = 1.25e-4)
dir0=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/04_2Damp
dir1=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/05_zeropad

# Make directory
if [ ! -d ${dir1}/binary ]
then
    mkdir -p ${dir1}/binary
fi

# padding zeros
isrc=0
for f0 in `ls ${dir0}/*.rsf`
do
    filename=`echo ${f0} | awk -F'[/]' '{print $NF}' | awk -F'[.]' '{print $1}'`
    echo "Working on ${filename}"
    sfpad < ${dir0}/${filename}.rsf beg1=${npad} | sfput o1=0 datapath=${dir1}/binary/  > ${dir1}/${filename}.rsf
done
