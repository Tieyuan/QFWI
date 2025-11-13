#!/bin/bash

###########################################
# User parameters
i=1
f0=1.736112
f0m=10
npml=20
prefix="../5MTODO_"
suffix=""
Hc="${prefix}Hc${suffix}.rsf"
Hg="${prefix}Hg${suffix}.rsf"
c0m="${prefix}c0_iter${i}${suffix}.rsf"
Q="${prefix}Q_iter${i}${suffix}.rsf"

###########################################
# Figure out parameters
n1=`sfget < ${Hc} n1 | awk -F'[=]' '{print $2}'`
n2=`sfget < ${Hc} n2 | awk -F'[=]' '{print $2}'`
n10=$((${n1}-${npml}*2))
n20=$((${n2}-${npml}*2))


###########################################
# Extract c0m and Q
sfwindow < ${Hc} n1=${n10} n2=${n20} f1=${npml} f2=${npml} n3=1 f3=${i} > c.rsf
sfwindow < ${Hg} n1=${n10} n2=${n20} f1=${npml} f2=${npml} n3=1 f3=${i} > g.rsf

sfmath < g.rsf output="1/tan(3.1415926535*input)" > ${Q}
sfmath < c.rsf g=g.rsf output="input/cos(3.1415926535*g/2)" > c0.rsf
sfmath < c0.rsf g=g.rsf output="input*((${f0m}/${f0})^g)" > ${c0m}

###########################################
# Remove intermediate temporary files
sfrm c.rsf g.rsf c0.rsf
