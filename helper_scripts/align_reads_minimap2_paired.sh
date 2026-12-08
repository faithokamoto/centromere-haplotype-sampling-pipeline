#!/bin/bash
# Align paired reads using minimap2 and get mapping statistics
# Usage: align_reads_minimap2_paired.sh <ref prefix> <reads.fastq> <output prefix>
# Example: align_reads_minimap2_paired.sh linear_ref_chr12_asat/chm13.chr12asat.giraffe.gbz \
#                                         r1.fastq \
#                                         r2.fastq \
#                                         illumina.chm13.minimap2

REF=$1
R1=$2
R2=$3
OUT=$4

/usr/bin/time -v minimap2 -ax sr -t 20 ${REF}.mmi "$R1" "$R2" > $OUT.sam 2> $OUT.log
# Filter out secondary/supplementary alignments before converting to BAM
samtools view -b -F 256 -F 2048 $OUT.sam > $OUT.bam

# Pull vg's identity statistic
vg inject -x ${REF}.gbz --add-identity $OUT.bam > $OUT.gam
vg filter --tsv-out "name;identity;nodes" $OUT.gam > $OUT.tsv