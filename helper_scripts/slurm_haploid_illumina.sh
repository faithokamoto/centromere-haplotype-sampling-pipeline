#!/bin/bash
# Job name:
#SBATCH --job-name=centrolign
#
# Partition - This is the queue it goes in:
#SBATCH --partition=short
#
# Where to send email (optional)
#SBATCH --mail-user=fokamoto@ucsc.edu
#
# Number of nodes you need per job:
#SBATCH --nodes=1
#
# Memory needed for the jobs.  Try very hard to make this accurate.  DEFAULT = 4gb
#SBATCH --mem=125gb
#
# Number of tasks (one for each CPU desired for use case) (example):
#SBATCH --ntasks=20
#
# Standard output and error log
#SBATCH --output=/private/home/fokamoto/centromere-haplotype-sampling-pipeline/log/slurm/slurm%j.log
#
# Wall clock limit in hrs:min:sec:
#SBATCH --time=1:00:00
#
# Array job specification:
#SBATCH --array=2-43%1

# Activate Conda environment
source /private/home/${USER}/.bashrc
source activate cenhap-sample

hap_name=`head -n "$SLURM_ARRAY_TASK_ID" /private/home/fokamoto/centromere-haplotype-sampling-pipeline/input_data/simulated_read_pairs.csv  | tail -n 1 | cut -f1 -d "_"`
echo "Running $hap_name on chr12"

LOCAL_DIR=/private/home/fokamoto/centromere-haplotype-sampling-pipeline
log=$LOCAL_DIR/log/illumina/${hap_name}.log

$LOCAL_DIR/haploid_illumina_alignments.sh "$hap_name" chr12 &> "$log"
