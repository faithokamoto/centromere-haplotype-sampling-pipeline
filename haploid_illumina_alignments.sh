#!/bin/bash
# Run haplotype sampling with a leave-one-out graph (Illumina paired-end reads)
# Usage: haploid_illumina_alignments.sh <hap name> <chromosome>
# Example: haploid_illumina_alignments.sh HG00099.1 chr12

set -e

# ---- process arguments ----

echo "Top of haploid_and_alignments.sh with ${1} ${2} input"

git rev-parse HEAD
vg version

HAP_NAME=$1
CHROM=$2
SAMPLE_ID=`echo "$HAP_NAME" | cut -f1 -d "." `
HAP_NUM=`echo "$HAP_NAME" | cut -f2 -d "." `
PREFIX=${CHROM}.${HAP_NAME}

PROJ_DIR=/private/groups/patenlab/fokamoto/centrolign
BIG_GRAPH=$PROJ_DIR/graph/unsampled/$CHROM
DISTS=./input_data/${CHROM}_r2_QC_v2_centrolign_pairwise_distance.csv
CENHAP_TABLE=./input_data/${CHROM}.cenhap_predictions.tsv

R1=`grep "^${HAP_NAME}" ./input_data/simulated_read_pairs.csv | cut -f2 -d "," | xargs`
R2=`grep "^${HAP_NAME}" ./input_data/simulated_read_pairs.csv | cut -f3 -d "," | tr -d '\n'`

GRAPH_DIR=$PROJ_DIR/graph/haploid_illumina
ALN_DIR=$PROJ_DIR/alignments/haploid_illumina

KMER_DIR=$TMPDIR/faith_$PREFIX
mkdir -p $KMER_DIR

nearest_neighbor=`grep "$HAP_NAME" "$DISTS" | sed 's/,/\t/g' | sort -k3 -n | head -1 \
    | cut -f1-2 | tr "\t" "\n" | grep -v "$HAP_NAME"`
if [ "$nearest_neighbor" == "CHM13.0" ]; then
    # Use name of ref graph
    nearest_neighbor=CHM13
else
    neighbor_sample_id=`echo "$nearest_neighbor" | cut -f1 -d "." `
    neighbor_hap_num=`echo "$nearest_neighbor" | cut -f2 -d "." `
    ./get_inputs/subset_ref_by_path_name_sr.sh $PROJ_DIR/graph/unsampled/${CHROM}.pg \
        "${neighbor_sample_id}#${neighbor_hap_num}#${nearest_neighbor}#0" "$GRAPH_DIR/${CHROM}.${nearest_neighbor}"
fi
echo "Nearest neighbor: $nearest_neighbor"

CHM13_GRAPH=$GRAPH_DIR/${CHROM}.CHM13
OWN_HAP_GRAPH=$GRAPH_DIR/$PREFIX
NEIGHBOR_GRAPH=$GRAPH_DIR/${CHROM}.${nearest_neighbor}
SAMPLED_GRAPH=$GRAPH_DIR/${PREFIX}.sampled

OWN_HAP_ALN=$ALN_DIR/${PREFIX}.own_hap
NEIGHBOR_ALN=$ALN_DIR/${PREFIX}.neighbor
CHM13_ALN=$ALN_DIR/${PREFIX}.CHM13
SAMPLED_ALN=$ALN_DIR/${PREFIX}.sampled

GUESS_LOG=$GRAPH_DIR/${PREFIX}.guess

ABSENT_SCORE=0.05

# get rid of old graphs / alignments
rm -f ${SAMPLED_GRAPH}.* ${GUESS_LOG}.* $ALN_DIR/${PREFIX}.*

./get_inputs/subset_ref_by_path_name_sr.sh $PROJ_DIR/graph/unsampled/${CHROM}.pg \
    "${SAMPLE_ID}#${HAP_NUM}#${HAP_NAME}#0" "$OWN_HAP_GRAPH"

# ---- basic alignments ----

# align to own haplotype
./helper_scripts/align_reads_minimap2_paired.sh "$OWN_HAP_GRAPH" \
    "$R1" "$R2" ${OWN_HAP_ALN}.illumina.minimap2
./helper_scripts/align_reads_giraffe_paired.sh ${OWN_HAP_GRAPH}.gbz \
    "$R1" "$R2" ${OWN_HAP_ALN}.illumina.giraffe

# align to CHM13
./helper_scripts/align_reads_minimap2_paired.sh "$CHM13_GRAPH" \
    "$R1" "$R2" ${CHM13_ALN}.illumina.minimap2
./helper_scripts/align_reads_giraffe_paired.sh ${CHM13_GRAPH}.gbz \
    "$R1" "$R2" ${CHM13_ALN}.illumina.giraffe

# align to nearest neighbor
./helper_scripts/align_reads_minimap2_paired.sh "$NEIGHBOR_GRAPH" \
    "$R1" "$R2" ${NEIGHBOR_ALN}.illumina.minimap2
./helper_scripts/align_reads_giraffe_paired.sh ${NEIGHBOR_GRAPH}.gbz \
    "$R1" "$R2" ${NEIGHBOR_ALN}.illumina.giraffe

# ---- align to to haplotype-sampled graphs ----

echo "Haplotype sampling on real reads"

cat $R1 $R2 > $KMER_DIR/all.fq.gz
kmc -k29 -m128 -okff -t16 -hp $KMER_DIR/all.fq.gz \
    $KMER_DIR/${PREFIX}.illumina "$KMER_DIR"

# Sample 5 haps without alignment, so we can guess ideal # to sample
vg haplotypes -k $KMER_DIR/${PREFIX}.illumina.kff -i ${BIG_GRAPH}.hapl \
    --num-haplotypes 5 --haploid-scoring -d ${BIG_GRAPH}.dist --absent-score $ABSENT_SCORE \
    -g /dev/null --ban-sample "$SAMPLE_ID" ${BIG_GRAPH}.gbz 2> ${GUESS_LOG}.illumina.log

# Use logfile to guess
./guess_n_and_cenhap.py --cenhap-table "$CENHAP_TABLE" \
        --dist-matrix "$DISTS" ${GUESS_LOG}.illumina.log &>> ${GUESS_LOG}.illumina.log
cat ${GUESS_LOG}.illumina.log

n_to_sample=`fgrep Best ${GUESS_LOG}.illumina.log | cut -d " " -f4`

vg haplotypes -k $KMER_DIR/${PREFIX}.illumina.kff -i ${BIG_GRAPH}.hapl \
    --num-haplotypes "$n_to_sample" --haploid-scoring -d ${BIG_GRAPH}.dist --absent-score $ABSENT_SCORE \
    -g ${SAMPLED_GRAPH}.illumina.gbz --ban-sample "$SAMPLE_ID" ${BIG_GRAPH}.gbz 2> /dev/null
vg autoindex --prefix ${SAMPLED_GRAPH}.illumina --no-guessing \
    --workflow sr-giraffe --gbz ${SAMPLED_GRAPH}.illumina.gbz 2> /dev/null

./helper_scripts/align_reads_giraffe_paired.sh ${SAMPLED_GRAPH}.illumina.gbz "$R1" "$R2" ${SAMPLED_ALN}.illumina.giraffe

# Clean up behind for space reasons
rm $ALN_DIR/${PREFIX}.*.bam $ALN_DIR/${PREFIX}.*.sam $ALN_DIR/${PREFIX}.*.gam $ALN_DIR/${PREFIX}.*.tsv
rm -rf "$KMER_DIR"