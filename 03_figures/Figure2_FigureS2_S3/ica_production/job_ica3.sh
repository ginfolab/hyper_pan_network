#!/bin/bash
#PBS -l select=1:ncpus=48:mpiprocs=1:ompthreads=1
#PBS -l walltime=12:00:00
#PBS -N ica3
#PBS -j oe
cd /lustre/home/users/exr/ica_prod
export PATH=$HOME/anaconda3/bin:$PATH ICA_NJOBS=48 ICA_PROTOCOL=plos2021 ICA_F32=1 OMP_NUM_THREADS=1
$HOME/anaconda3/bin/python run_ica_v3.py > ica3.log 2>&1
