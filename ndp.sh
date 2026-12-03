#!/bin/bash

#SBATCH --job-name=ndp                   #This is the name of your job
#SBATCH --cpus-per-task=16                  #This is the number of cores reserved
#SBATCH --mem-per-cpu=4G              #This is the memory reserved per core.
#Total memory reserved: 64GB

#SBATCH --time=1-00:00:00        #This is the time that your task will run
#SBATCH --qos=1day           #You will run in this queue

# Paths to STDOUT or STDERR files should be absolute or relative to current working directory
#SBATCH --output=/PATH/TO/ndp/OUTPUT_FOLDER/stdout     #These are the STDOUT and STDERR files
#SBATCH --error=//PATH/TO/ndp/OUTPUT_FOLDER/stderr
#SBATCH --mail-type=END,FAIL,TIME_LIMIT
#SBATCH --mail-user=USER.USER@EMAIL.com        #You will be notified via email when your task ends or fails

#This job runs from the current working directory


#Remember:
#The variable $TMPDIR points to the local hard disks in the computing nodes.
#The variable $HOME points to your home directory.
#The variable $SLURM_JOBID stores the ID number of your job.


#load your required modules below
#################################
module purge

#export your required environment variables below
#################################################
eval "$(conda shell.bash hook)"
conda activate PATH/TO/miniconda3/envs/ndp

#add your command lines below
#############################
nextflow run ndp2bc_degenerate.nf