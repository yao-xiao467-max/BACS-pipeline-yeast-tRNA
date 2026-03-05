#!/bin/bash

# --------------------------------
#SBATCH --job-name=tRNA_BACS
#SBATCH --partition=epyc
#SBATCH --mem=16G
#SBATCH --cpus-per-task=2
#SBATCH --array=1-1
#SBATCH --output=slurm_%A_%a.out
#SBATCH --error=slurm_%A_%a.out
#SBATCH --chdir=.

# --------------------------------
RUN_ID="BACS_demo"
WORKING_DIR="$HOME/${RUN_ID}"

SAMPLE_LIST="pool_Y9.csv"
SAMPLE_ID=( $(cut -d ',' -f1 ${SAMPLE_LIST}) )

MIN_INSERT=15

RAWFASTQ_SOURCE="${WORKING_DIR}/seq_raw"
CLIPPED_OUT="${WORKING_DIR}/clipped"
MAPPING_OUT="${WORKING_DIR}/mapped_${MIN_INSERT}"
DEDUP_OUT="${WORKING_DIR}/dedup_${MIN_INSERT}"
COUNT_OUT="${WORKING_DIR}/count_${MIN_INSERT}"
SHELL_OUT="${WORKING_DIR}/shell_out_${MIN_INSERT}"

tRNA_genome="sacCer3_tRNAs_Merged.fa"

# ----Please replaced with your adatper sequence and your read structure----
ADAPTER_SEQ=AGATCGGAAGAGCACACGTCTGAA
UMI_METHOD=regex
UMI="^(?P<umi_1>.{15})(?P<discard_1>TCGACTCGAC).*(?P<discard_2>GATATCGTCAAGATCGGA)$"

SAMPLE_NAME=${SAMPLE_ID[${SLURM_ARRAY_TASK_ID}]}

echo "beginning tRNA_script"
date +"%Y/%m/%d %H:%M:%S"

mkdir -p ${CLIPPED_OUT} ${MAPPING_OUT} ${DEDUP_OUT} ${COUNT_OUT} ${SHELL_OUT}

# ---- Fastp correction & clipping ----

echo "task: clipping and adapter trimming"
date +"%Y/%m/%d %H:%M:%S"

echo "(fastp -i ${RAWFASTQ_SOURCE}/${SAMPLE_NAME}_R1_001.fastq.gz \
-I ${RAWFASTQ_SOURCE}/${SAMPLE_NAME}_R2_001.fastq.gz \
-o ${CLIPPED_OUT}/${SAMPLE_NAME}_1_corrected.fastq.gz \
-O ${CLIPPED_OUT}/${SAMPLE_NAME}_2_corrected.fastq.gz \
--correction \
--disable_adapter_trimming \
--disable_quality_filtering \
-j ${CLIPPED_OUT}/${SAMPLE_NAME}_corrected.json \
-h ${CLIPPED_OUT}/${SAMPLE_NAME}_corrected.html )" >> fastp_${SLURM_ARRAY_TASK_ID}_commands.sh

echo "wait" >> fastp_${SLURM_ARRAY_TASK_ID}_commands.sh

echo "(fastp -i ${CLIPPED_OUT}/${SAMPLE_NAME}_1_corrected.fastq.gz \
-o ${CLIPPED_OUT}/${SAMPLE_NAME}_1_clipped.fastq.gz \
-a ${ADAPTER_SEQ} \
-w 4 \
-j ${CLIPPED_OUT}/${SAMPLE_NAME}_clipped.json \
-h ${CLIPPED_OUT}/${SAMPLE_NAME}_clipped.html )" >> fastp_${SLURM_ARRAY_TASK_ID}_commands.sh

source fastp_${SLURM_ARRAY_TASK_ID}_commands.sh

# ---- UMI extraction ----
echo "task: UMI extraction"
date +"%Y/%m/%d %H:%M:%S"

echo "(umi_tools extract --extract-method=${UMI_METHOD} \
--bc-pattern='${UMI}' \
-I ${CLIPPED_OUT}/${SAMPLE_NAME}_1_clipped.fastq.gz \
-S ${CLIPPED_OUT}/${SAMPLE_NAME}_1_UMI.fastq.gz \
-L ${CLIPPED_OUT}/${SAMPLE_NAME}_umi_extract.txt )" >> umi_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "wait" >> umi_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(seqkit seq -m ${MIN_INSERT} ${CLIPPED_OUT}/${SAMPLE_NAME}_1_UMI.fastq.gz > ${CLIPPED_OUT}/${SAMPLE_NAME}_1_UMI_${MIN_INSERT}.fastq)" >> umi_${SLURM_ARRAY_TASK_ID}_commands.sh

source umi_${SLURM_ARRAY_TASK_ID}_commands.sh

# ---- Mapping ----
echo "task: mapping"
date +"%Y/%m/%d %H:%M:%S"

echo "(bowtie2 -p 2 --local -L 16 -N 1 --mp 4 \
 -x ${tRNA_genome/.fa/}/${tRNA_genome/.fa/} \
 -U ${CLIPPED_OUT}/${SAMPLE_NAME}_1_UMI_${MIN_INSERT}.fastq \
 -S ${MAPPING_OUT}/${SAMPLE_NAME}.sam )" >> bowtie2_${SLURM_ARRAY_TASK_ID}_commands.sh

source bowtie2_${SLURM_ARRAY_TASK_ID}_commands.sh

# ---- Extract mapped reads ----
echo "task: extract mapped reads"
date +"%Y/%m/%d %H:%M:%S"

echo "(samtools view -bS -F 4 -q 1 ${MAPPING_OUT}/${SAMPLE_NAME}.sam > ${MAPPING_OUT}/${SAMPLE_NAME}.bam)" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "wait" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(samtools view -b -F 16 ${MAPPING_OUT}/${SAMPLE_NAME}.bam > ${MAPPING_OUT}/${SAMPLE_NAME}_mapped.bam)" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "wait" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(samtools sort -o ${MAPPING_OUT}/${SAMPLE_NAME}_mapped_sorted.bam ${MAPPING_OUT}/${SAMPLE_NAME}_mapped.bam )" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "wait" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(samtools index ${MAPPING_OUT}/${SAMPLE_NAME}_mapped_sorted.bam )" >> extract_${SLURM_ARRAY_TASK_ID}_commands.sh

source extract_${SLURM_ARRAY_TASK_ID}_commands.sh

# ---- Deduplication ----
echo "task: removing duplicates from bam file"
date +"%Y/%m/%d %H:%M:%S"

echo "(umi_tools dedup \
--stdin=${MAPPING_OUT}/${SAMPLE_NAME}_mapped_sorted.bam \
--stdout=${DEDUP_OUT}/${SAMPLE_NAME}_dedup.bam \
--log=${DEDUP_OUT}/${SAMPLE_NAME}_dedup.txt \
--read-length )" >> dedup_${SLURM_ARRAY_TASK_ID}_commands.sh

source dedup_${SLURM_ARRAY_TASK_ID}_commands.sh

echo "(samtools sort -o ${DEDUP_OUT}/${SAMPLE_NAME}_dedup_sorted.bam \
${DEDUP_OUT}/${SAMPLE_NAME}_dedup.bam )" >> sort_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "wait" >> sort_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(samtools index ${DEDUP_OUT}/${SAMPLE_NAME}_dedup_sorted.bam )" >> sort_${SLURM_ARRAY_TASK_ID}_commands.sh
echo "(samtools idxstats ${DEDUP_OUT}/${SAMPLE_NAME}_dedup_sorted.bam > ${DEDUP_OUT}/${SAMPLE_NAME}_idxstats.txt)" >> sort_${SLURM_ARRAY_TASK_ID}_commands.sh

source sort_${SLURM_ARRAY_TASK_ID}_commands.sh

# ---- Merge command records ----
echo "merging scripts"
date +"%Y/%m/%d %H:%M:%S"

cat fastp_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh
cat umi_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh
cat bowtie2_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh
cat extract_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh
cat dedup_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh
cat sort_${SLURM_ARRAY_TASK_ID}_commands.sh >> ${SHELL_OUT}/listcommands_${SLURM_ARRAY_TASK_ID}.sh

rm *_${SLURM_ARRAY_TASK_ID}_commands.sh

echo "exiting tRNA_script"
date +"%Y/%m/%d %H:%M:%S"

