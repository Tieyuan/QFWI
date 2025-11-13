#!/bin/bash
axis=2
f1=2
printf -v f2 "%01d" "$f1"
dir0=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/07_gen_dmask_f${f2}
dir1=/ocean/projects/ees230022p/dkim8/FIVEMEN/CZO_GarnerRun/data/GXproc/08_fkdip_resamp_f${f2}
dir2=/jet/home/dkim8/001_FIVEMEN/FIVEMEN/examples/ex001_GarnerRun/run

label3="Source"
label2="Time"
label1="Trace"
d2=0.0000625
d1=1
d3=1
n1=48
n2=7201
n3=64
unit1="#"
unit2="s"
unit3="#"

datafilename="ex05_dat"
dmaskfilename="ex05_dmask"

filelist=""

for f0 in `ls ${dir0}/*.rsf`
do
    filename=`echo ${f0} | awk -F'[/]' '{print $NF}' | awk -F'[.]' '{print $1}'`
    echo "Working on ${filename}"
    filelist="$filelist ${dir0}/${filename}.rsf"
done

sfcat $filelist axis=${axis} | sfput n3=${n3} n2=${n2} n1=${n1} \
    label3=${label3} label2=${label2} label1=${label1} \
    d1=${d1} d2=${d2} d3=${d3} \
    unit3=${unit3} unit2=${unit2} unit1=${unit1} o1=0 o2=0 o3=0 \
    > ${dir2}/${dmaskfilename}_f${f2}.rsf

filelist=""

for f0 in `ls ${dir1}/*.rsf`
do
    filename=`echo ${f0} | awk -F'[/]' '{print $NF}' | awk -F'[.]' '{print $1}'`
    echo "Working on ${filename}"
    filelist="$filelist ${dir1}/${filename}.rsf"
done

sfcat $filelist axis=${axis} | sfput n3=${n3} n2=${n2} n1=${n1} \
    label3=${label3} label2=${label2} label1=${label1} \
    d1=${d1} d2=${d2} d3=${d3} \
    unit3=${unit3} unit2=${unit2} unit1=${unit1} o1=0 o2=0 o3=0 \
    > ${dir2}/${datafilename}_f${f2}.rsf
