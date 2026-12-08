#!/bin/bash
# Run alignment experiments with illumina reads
# Usage: diploid_illumina_alignments.sh <sample ID> <chromosome>
# Example: diploid_illumina_alignments.sh HG00099 chr12

set -e

# ---- process arguments ----

echo "Top of diploid_illumina_alignments.sh with ${1} ${2} input"

SAMPLE_ID=$1
CHROM=$2
PREFIX=${CHROM}.${SAMPLE_ID}

PROJ_DIR=/private/groups/patenlab/fokamoto/centrolign
BIG_GRAPH=$PROJ_DIR/graph/unsampled/$CHROM
DISTS=./input_data/${CHROM}_r2_QC_v2_centrolign_pairwise_distance.csv
CENHAP_TABLE=./input_data/${CHROM}.cenhap_predictions.tsv

GRAPH_DIR=$PROJ_DIR/graph/illumina
ALN_DIR=$PROJ_DIR/alignments/illumina

READS_DIR=$PROJ_DIR/to_align
SAMPLE_TMP=$TMPDIR/faith_$SAMPLE_ID
mkdir -p $SAMPLE_TMP

nearest_neighbor_1=`grep "$SAMPLE_ID.1" "$DISTS" | sed 's/,/\t/g' | sort -k3 -n | head -1 \
    | cut -f1-2 | tr "\t" "\n" | grep -v "$SAMPLE_ID.1"`
if [ "$nearest_neighbor_1" == "CHM13.0" ]; then
    # Use name of ref graph
    nearest_path_1="CHM13#0#CHM13.0#0"
else
    neighbor_sample_1=`echo "$nearest_neighbor_1" | cut -f1 -d "."`
    neighbor_haplo_1=`echo "$nearest_neighbor_1" | cut -f2 -d "."`
    nearest_path_1="${neighbor_sample_1}#${neighbor_haplo_1}#${neighbor_sample_1}.${neighbor_haplo_1}#0"
fi
nearest_neighbor_2=`grep "$SAMPLE_ID.2" "$DISTS" | sed 's/,/\t/g' | sort -k3 -n | head -1 \
    | cut -f1-2 | tr "\t" "\n" | grep -v "$SAMPLE_ID.2"`
if [ "$nearest_neighbor_2" == "CHM13.0" ]; then
    # Use name of ref graph
    nearest_path_2="CHM13#0#CHM13.0#0"
else
    neighbor_sample_2=`echo "$nearest_neighbor_2" | cut -f1 -d "."`
    neighbor_haplo_2=`echo "$nearest_neighbor_2" | cut -f2 -d "."`
    nearest_path_2="${neighbor_sample_2}#${neighbor_haplo_2}#${neighbor_sample_2}.${neighbor_haplo_2}#0"
fi

CHM13_GRAPH=$PROJ_DIR/graph/haploid/${CHROM}.CHM13
OWN_HAP_GRAPH=$GRAPH_DIR/${PREFIX}.own_hap
NEIGHBOR_GRAPH=$GRAPH_DIR/${PREFIX}.neighbor
SAMPLED_GRAPH=$GRAPH_DIR/${PREFIX}.sampled

OWN_HAP_ALN=$ALN_DIR/${PREFIX}.own_hap
NEIGHBOR_ALN=$ALN_DIR/${PREFIX}.neighbor
CHM13_ALN=$ALN_DIR/${PREFIX}.CHM13
SAMPLED_ALN=$ALN_DIR/${PREFIX}.sampled

GUESS_LOG=$GRAPH_DIR/${PREFIX}.guess

ABSENT_SCORE=0.05

# Combine haplotype-specific reads
cat $(grep "^${SAMPLE_ID}" ./input_data/simulated_read_pairs.csv | cut -f2 -d ","  | xargs) > $SAMPLE_TMP/${PREFIX}.R1.fq.gz
cat $(grep "^${SAMPLE_ID}" ./input_data/simulated_read_pairs.csv | cut -f3 -d ","  | xargs) > $SAMPLE_TMP/${PREFIX}.R2.fq.gz

# ---- basic alignments ----

# align to own diplotype
./get_inputs/subset_ref_by_path_name_sr.sh ${BIG_GRAPH}.pg \
    "${SAMPLE_ID}#1#${SAMPLE_ID}.1#0" "${SAMPLE_ID}#2#${SAMPLE_ID}.2#0" "$OWN_HAP_GRAPH"
./helper_scripts/align_reads_giraffe_paired.sh ${OWN_HAP_GRAPH}.gbz \
    $SAMPLE_TMP/${PREFIX}.R1.fq.gz $SAMPLE_TMP/${PREFIX}.R2.fq.gz ${OWN_HAP_ALN}.real.giraffe

# align to CHM13
./helper_scripts/align_reads_minimap2_paired.sh "$CHM13_GRAPH" \
    $SAMPLE_TMP/${PREFIX}.R1.fq.gz $SAMPLE_TMP/${PREFIX}.R2.fq.gz ${CHM13_ALN}.real.minimap2

# align to nearest neighbor
./get_inputs/subset_ref_by_path_name_sr.sh ${BIG_GRAPH}.pg \
    "$nearest_path_1" "$nearest_path_2" "$NEIGHBOR_GRAPH"
./helper_scripts/align_reads_giraffe_paired.sh ${NEIGHBOR_GRAPH}.gbz \
    $SAMPLE_TMP/${PREFIX}.R1.fq.gz $SAMPLE_TMP/${PREFIX}.R2.fq.gz ${NEIGHBOR_ALN}.real.giraffe

# ---- run typing ----

cat $SAMPLE_TMP/${PREFIX}.R1.fq.gz $SAMPLE_TMP/${PREFIX}.R2.fq.gz > $SAMPLE_TMP/${PREFIX}.all.fq.gz 

kmc -k29 -m128 -okff -t16 -hp $SAMPLE_TMP/${PREFIX}.all.fq.gz  \
    $SAMPLE_TMP/${PREFIX}.real "$SAMPLE_TMP"

# Sample 10 haps without alignment, so we can guess ideal # to sample
vg haplotypes -k $SAMPLE_TMP/${PREFIX}.real.kff -i ${BIG_GRAPH}.hapl \
    --num-haplotypes 10 -d ${BIG_GRAPH}.dist --absent-score "$ABSENT_SCORE" \
    -g /dev/null --ban-sample "$SAMPLE_ID" ${BIG_GRAPH}.gbz 2> ${GUESS_LOG}.real.log

# Use logfile to guess
./guess_n_and_cenhap.py --cenhap-table "$CENHAP_TABLE" --ploidy 2 --fall-threshold 2000 \
        --dist-matrix "$DISTS" ${GUESS_LOG}.real.log &>> ${GUESS_LOG}.real.log
cat ${GUESS_LOG}.real.log

# ---- align against sampled graph ----

n_to_sample=`fgrep Best ${GUESS_LOG}.real.log | cut -d " " -f4`

vg haplotypes -k $SAMPLE_TMP/${PREFIX}.real.kff -i ${BIG_GRAPH}.hapl \
    --num-haplotypes "$n_to_sample" -d ${BIG_GRAPH}.dist --absent-score "$ABSENT_SCORE" \
    -g ${SAMPLED_GRAPH}.real.gbz --ban-sample "$SAMPLE_ID" ${BIG_GRAPH}.gbz 2> /dev/null
vg autoindex --prefix ${SAMPLED_GRAPH}.real --no-guessing \
    --workflow sr-giraffe --gbz ${SAMPLED_GRAPH}.real.gbz 2> /dev/null

./helper_scripts/align_reads_giraffe_paired.sh ${SAMPLED_GRAPH}.real.gbz \
    $SAMPLE_TMP/${PREFIX}.R1.fq.gz $SAMPLE_TMP/${PREFIX}.R2.fq.gz ${SAMPLED_ALN}.real.giraffe

# Clean up behind for space reasons
rm -f $ALN_DIR/${PREFIX}.*.bam $ALN_DIR/${PREFIX}.*.sam $ALN_DIR/${PREFIX}.*.gam $ALN_DIR/${PREFIX}.*.tsv
rm -f $GRAPH_DIR/${PREFIX}.own_hap.* $GRAPH_DIR/${PREFIX}.neighbor.* $GRAPH_DIR/${PREFIX}.sampled.*
rm -rf "$KMER_DIR"