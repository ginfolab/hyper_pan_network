#!/bin/bash
#PBS -l select=1:ncpus=50:mpiprocs=1:ompthreads=1
#PBS -l walltime=12:00:00
#PBS -N ica_prod
#PBS -j oe
cd /lustre/home/users/exr/ica_prod
export PATH=$HOME/anaconda3/bin:$PATH
export ICA_RUN=yes ICA_NJOBS=50 ICA_PROTOCOL=plos2021 ICA_F32=1
export ICA_MANIFEST=/lustre/home/users/exr/ica_prod/manifest.json
date
$HOME/anaconda3/bin/python /lustre/home/users/exr/ica_prod/run_ica_prod.py
echo "EXIT=$?"
date
ls -1 ica_out/ | wc -l
