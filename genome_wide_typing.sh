#!/bin/bash
# Run typing using genome-wide reads for a sample
# Usage: genome_wide_typing.sh <sample name> <AWS read file link>
# Example: genome_wide_typing.sh HG00099 s3://human-pangenomics/submissions/ca366a13-5bad-487b-8a57-97344e9aa0e4--HPRC_RELEASE_2_SUPPLEMENTARY_ASSEMBLY_QC/HG00099/hprc_r2/assembly_qc/read_alignments/hifi/HG00099.hifi_DC_minimap2_2.28.corrected.bam

SAMPLE_ID=$1
READS=$2

GRAPH_DIR=/private/groups/patenlab/fokamoto/centrolign/graph/unsampled
HAP_INFO_DIR=/private/home/fokamoto/centromere-haplotype-sampling-pipeline/input_data

SAMPLE_TMP=$TMPDIR/faith_$SAMPLE_ID
mkdir -p $SAMPLE_TMP

echo "Downloading reads from AWS"
aws s3 --no-sign-request cp "$READS" $SAMPLE_TMP/full.bam &> /dev/null
echo "Download complete"

kmc -k29 -m128 -okff -t16 -hp -fbam $SAMPLE_TMP/full.bam \
    $SAMPLE_TMP/full.kmc "$SAMPLE_TMP"

for chrom in 4 6 9 10 11 12 17; do
    # Chromosome-specific info
    big_graph=$GRAPH_DIR/chr$chrom
    cenhap_table=$HAP_INFO_DIR/chr${chrom}.cenhap_predictions.tsv
    dist_matrix=$HAP_INFO_DIR/chr${chrom}_r2_QC_v2_centrolign_pairwise_distance.csv

    # Sample 10 haps without alignment, so we can guess ideal num to sample
    vg haplotypes -k $SAMPLE_TMP/full.kmc.kff -i ${big_graph}.hapl \
        --num-haplotypes 10 -d ${big_graph}.dist --absent-score 0.05 \
        -g /dev/null --ban-sample "$SAMPLE_ID" ${big_graph}.gbz 2> $SAMPLE_TMP/chr${chrom}.log

    # Use logfile to guess
    ./guess_n_and_cenhap.py --cenhap-table "$cenhap_table" --ploidy 2 --fall-threshold 2000 \
            --dist-matrix "$dist_matrix" $SAMPLE_TMP/chr${chrom}.log &>> $SAMPLE_TMP/chr${chrom}.log
done

fgrep Best $SAMPLE_TMP/chr*.log | sed "s&${SAMPLE_TMP}/&&" | sed "s/.log:Best//" | cut -d " " -f1-2,10-12