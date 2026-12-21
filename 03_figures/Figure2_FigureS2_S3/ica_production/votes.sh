#!/bin/bash
#PBS -l select=1:ncpus=2:mpiprocs=1:ompthreads=1
#PBS -l walltime=01:00:00
#PBS -N icavotes
#PBS -j oe
cd /lustre/home/users/exr/ica_prod
ICA_PAIRS=ica_pair_support_s5.csv.gz ~/anaconda3/bin/python ica_votes.py > votes.log 2>&1
ls -la ica_pair_support_s5.csv.gz >> votes.log
