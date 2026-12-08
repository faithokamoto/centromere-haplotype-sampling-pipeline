#!/bin/bash
# Align paired reads using vg giraffe and get mapping statistics
# Usage: align_reads_giraffe_paired.sh <graph.gbz> <r1.fastq> <r2.fastq> <output prefix>
# Example: align_reads_giraffe_paired.sh linear_ref_chr12_asat/chm13.chr12asat.giraffe.gbz \
#                                        r1.fastq \
#                                        r2.fastq \
#                                        illumina.chm13.giraffe

GRAPH=$1
R1=$2
R2=$3
OUT=$4

/usr/bin/time -v vg giraffe --progress --fastq-in $R1 --fastq-in $R2 --gbz-name $GRAPH -t 20 > $OUT.gam 2> $OUT.log
vg filter --tsv-out "name;identity;nodes" $OUT.gam > $OUT.tsv