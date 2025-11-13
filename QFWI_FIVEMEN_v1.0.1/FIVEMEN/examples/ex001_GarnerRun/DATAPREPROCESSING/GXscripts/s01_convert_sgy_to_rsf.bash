#!/bin/bash

dir0="../data/raw/sgy"
dir1="/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/raw/rsf"

bin_dir=${dir1}/binary/

if [ ! -d ${bin_dir} ]
then
    mkdir -p ${bin_dir}
fi

for f0 in `ls ${dir0}/*.sgy`
do
    filename=`echo ${f0} | awk -F'[/]' '{print $NF}' | awk -F'[.]' '{print $1}'`
    sfsegyread < ${dir0}/${filename}.sgy datapath=${bin_dir} > ${dir1}/${filename}.rsf
    echo ${filename}
done
rm tfile
