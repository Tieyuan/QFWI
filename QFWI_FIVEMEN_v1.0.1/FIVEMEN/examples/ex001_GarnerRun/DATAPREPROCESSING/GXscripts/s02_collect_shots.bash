#!/bin/bash
dir0=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/raw/rsf
dir1=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/02_shots

# Make directory
if [ ! -d ${dir1}/binary ]
then
    mkdir -p ${dir1}/binary
fi

# Collect all the shots
isrc=0
for f0 in `ls ${dir0}/*.rsf | head -n -1`	# ignore the last shot
do
    isrc=$((${isrc}+1))
    label=`printf '%.2i' ${isrc}`
    echo $f0 $isrc $label
    sfcp $f0 ${dir1}/shot_${label}.rsf datapath=${dir1}/binary/
done
