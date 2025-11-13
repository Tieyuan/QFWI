#!/bin/bash
flo=0.
fhi=160.
nphi=8
filename="stack_time_near"
velfilename="m_c0_sh_mbls"
v1=-5.00
v2=-0.5
v3=0.5
v4=5.00
minlag=0.000125
maxlag=0.00025
nw2=5
ncmp=251
n1=551
d1=1
d2=2
d3=2.5
nncmp=251
nn1=501
nd1=0.001
nd2=0.002
nd3=2.5
unit1="m"
unit2="m"
unit3="m"
nunit1="km"
nunit2="km"
nunit3="m"

sftransp < ${velfilename}.rsf | sftransp plane=23 | sfmath output=1000/input > slo.rsf
sfbandpass < ${filename}.rsf flo=${flo} fhi=${fhi} nphi=${nphi} | sfwindow j1=1 | sfwindow min1=0.05 | sfput o1=0 | sffft1 | sffft3 axis=2 | sfdipfilter dim=2 v1=${v1} v2=${v2} v3=${v3} v4=${v4} pass=n | sffft3 axis=2 inv=y | sffft1 inv=y | sfpef minlag=${minlag} maxlag=${maxlag} > tmp_stack_time.rsf
sfcostaper < tmp_stack_time.rsf nw2=${nw2} | sffft1 | sfwindow max1=${fhi} | sftransp plane=12 | sftransp plane=23 | sfzomig3 ompnth=1 mode=m --readwrite=y verb=y nrmax=10 slo=slo.rsf | sftransp plane=23 | sftransp plane=12 | sfput d1=${d1} d2=${d2} unit1=${unit1} unit2=${unit2}  > tmp_stack_depth.rsf

mapfile -t vals < <( < topo.rsf sfwindow j1=2 | sfdisfil col=10 number=n \
  | awk '{for(i=1;i<=NF;i++) print $i+0}' )

for ((i=0; i<ncmp; i++)); do
#    echo "${vals[${i}]}"
#    echo "${i}"
    sfwindow < tmp_stack_depth.rsf min2=$((i*d2)) max2=$((i*d2)) | sfpad beg1=${vals[${i}]} n1=${n1} | sfput o1=0 o2=0 o3=0 | sfwindow max1=500 > tmp_${i}.rsf
done

for ((i=0; i<ncmp; i++)); do
  files+=( "tmp_${i}.rsf" )
done

list="${files[*]}"
#echo "$list"

sfcat $list axis=2 | sfput n3=1 n2=${nncmp} n1=${nn1} \
    label3="y" label2="x" label1="z" \
    d1=${nd1} d2=${nd2} d3=${nd3} \
    unit3=${nunit3} unit2=${nunit2} unit1=${nunit1} o1=0 o2=0 o3=0 > tmp_stack_depth_elev.rsf
    sfagc < tmp_stack_depth_elev.rsf rect2=1 rect1=10 | sfbandpass flo=30 fhi=180 | sfwindow max1=0.1 > stack_depth_mig.rsf

rm -- tmp_*
