# BACS demo pipeline (yeast tRNA Ψ calling)

This repository documents our BACS workflow for pseudouridine (Ψ) profiling of *S. cerevisiae* tRNAs and provides a **minimal, runnable demo** for verification / reproducibility checks (not intended for large-scale production runs).

The core BACS chemical strategy was originally introduced by **Xu et al., 2024**. In addition, some implementation details in this pipeline, including the **bowtie2 alignment settings**, were adapted from that work. The end-to-end workflow and scripts in this repository were **developed and optimized in the Suzuki lab by Dr. Akichika**.

All primers and adapters are listed in **Table S7**.

---

## Workflow overview

**Step 1. Pre-processing & mapping (FASTQ → UMI-deduplicated BAM)**

* Script: `tRNAseq_script_BACS.slurm`
* Demo input: `seq_raw/demo_BA1_R1_001.fastq.gz`, `seq_raw/demo_BA1_R2_001.fastq.gz`
* Required: `sacCer3_tRNAs_Merged.fa`, `pool_Y9.csv`
* Runtime (demo): ~1 minute on the NIG supercomputer (SLURM; small demo FASTQ)

**Step 2. Pileup / misincorporation table (BAM → per-position CSV + plot)**

* Script: `tRNAseq_count_SC.py`
* Demo input: `dedup_15/demo_BA1_dedup_sorted.bam` (+ `.bai`)
* Required: `sacCer3_tRNA_position.xlsx`, `sacCer3_tRNAs_Merged.fa`
* Runtime (demo): ~10 minutes on a typical personal computer (depends on CPU and BAM size)

**Step 3. Site filtering & spreadsheet output (CSV → final Ψ table)**

* Script: `Filter_spreadsheet_demo.R`
* Demo input: `Demo_Y-BA1.csv`, `Demo_Y-BA2.csv`, `Demo_Y-BA3.csv`, `Demo_Y-NC1.csv`, `Demo_Y-NC2.csv`, `Demo_Y-NC3.csv`
* Runtime (demo): near-instant on a typical personal computer

---

## Requirements

### OS tested

* Ubuntu 22.04.5 LTS
* Step 1 was run on the NIG supercomputer (Linux + SLURM)

### Software versions tested (as in Methods)

* fastp v0.23.4
* UMI-tools v1.1.5
* seqkit v2.3.0
* bowtie2 v2.5.2
* samtools v1.19.2
* IGV v2.16.1
* Python v3.8.19
* pysam v0.22.0
* R v4.3.3

### Step 1 dependencies

* `bash`
* `fastp`
* `umi_tools`
* `seqkit`
* `bowtie2`
* `samtools`

### Step 2 dependencies

* Python 3
* Python packages: `pysam`, `pandas`, `numpy`, `biopython`, `matplotlib`

### Step 3 dependencies

* R
* R packages: `dplyr`, `readr`, `tidyr`, `stringr`

---

## Installation

### Option A: conda (recommended)

```bash
conda create -n bacs_demo -c conda-forge -c bioconda \
  python=3.8 pysam=0.22.0 pandas numpy biopython matplotlib \
  r-base=4.3.3 r-dplyr r-readr r-tidyr r-stringr \
  fastp=0.23.4 umi-tools=1.1.5 seqkit=2.3.0 bowtie2=2.5.2 samtools=1.19.2

conda activate bacs_demo
```

### Option B: manual installation

Install each tool on your system and confirm they are available in `PATH`.

---

## How to run (demo and your own data)

### Quickstart (demo)

All commands below can be run in a Linux terminal (`bash`).

Before running, create a working directory `~/BACS_demo` and make sure the required files are present:

* `sacCer3_tRNAs_Merged.fa`
* `pool_Y9.csv`
* Demo FASTQs:

  * `seq_raw/demo_BA1_R1_001.fastq.gz`
  * `seq_raw/demo_BA1_R2_001.fastq.gz`

### Step 0. Build bowtie2 index (only once)

```bash
cd ~/BACS_demo
mkdir -p sacCer3_tRNAs_Merged
bowtie2-build sacCer3_tRNAs_Merged.fa sacCer3_tRNAs_Merged/sacCer3_tRNAs_Merged
```

### Step 1. Pre-processing & mapping (FASTQ → UMI-deduplicated BAM)

```bash
cd ~/BACS_demo
export SLURM_ARRAY_TASK_ID=1
bash tRNAseq_script_BACS.slurm
```

### Step 2. Pileup / misincorporation table (BAM → per-position CSV + plot)

```bash
WORKDIR=~/BACS_demo
python ${WORKDIR}/tRNAseq_count_SC.py \
  -f ${WORKDIR}/dedup_15/demo_BA1_dedup_sorted.bam \
  -o demo_BA1_pileup_out \
  -g ${WORKDIR}/sacCer3_tRNAs_Merged.fa \
  -tp ${WORKDIR}/sacCer3_tRNA_position.xlsx
```

### Step 3. Site filtering & spreadsheet output (CSV → final Ψ table)

Before running, edit `Filter_spreadsheet_demo.R` and set a valid working directory (e.g. change `setwd("")` to your path, and ensure the demo CSV files are in that folder).

```bash
WORKDIR=~/BACS_demo
Rscript ${WORKDIR}/Filter_spreadsheet_demo.R
```

---

### Detailed step-by-step guide

#### Folder layout and required inputs

By default, the Step 1 script uses `WORKING_DIR="$HOME/BACS_demo"`. Therefore, we recommend placing this repository under `~/BACS_demo` and running commands from that directory.

Required files and folders in working directory(demo):

* `seq_raw/` (paired-end FASTQs)

  * `seq_raw/demo_BA1_R1_001.fastq.gz` (raw fastq; used by Step 1)
  * `seq_raw/demo_BA1_R2_001.fastq.gz` (raw fastq; used by Step 1)
* `pool_Y9.csv` (sample sheet; used by Step 1)
* `sacCer3_tRNAs_Merged.fa` (reference FASTA used in Step 1 and 2)
* `sacCer3_tRNA_position.xlsx` (tRNA position table used in Step 2)

---

#### Build the bowtie2 index (Step 0)

```bash
cd ~/BACS_demo
mkdir -p sacCer3_tRNAs_Merged
bowtie2-build sacCer3_tRNAs_Merged.fa sacCer3_tRNAs_Merged/sacCer3_tRNAs_Merged
```

---

#### `pool_Y9.csv`: sample sheet usage

```text
Library_Name,i7_sequence,i5_sequence
demo_BA1,ATTACTCG,TAAGATTA
```

**Important note:** If you want to process our BACS raw data (BioProject: `PRJNA1431157`), the sample indices are:

| Library_Name | i7_sequence | i5_sequence |
| ------------ | ----------- | ----------- |
| Y-BA1        | ATTACTCG    | TAAGATTA    |
| Y-BA2        | TCCGGAGA    | TAAGATTA    |
| Y-BA3        | CGCTCATT    | TAAGATTA    |
| Y-NC1        | ATTACTCG    | ACGTCCTG    |
| Y-NC2        | TCCGGAGA    | ACGTCCTG    |
| Y-NC3        | CGCTCATT    | ACGTCCTG    |

### Note — Reference FASTA requirements

Reference is recommended to add the CCA tail, and add N20 in the 5' and 3' of each reference.

---

#### FASTQ naming rule (required by Step 1)

Step 1 expects paired-end FASTQ files named as:

* `<Library_Name>_R1_001.fastq.gz`
* `<Library_Name>_R2_001.fastq.gz`

For example, for `Library_Name=demo_BA1`, Step 1 will look for:

* `seq_raw/demo_BA1_R1_001.fastq.gz`
* `seq_raw/demo_BA1_R2_001.fastq.gz`

If your FASTQ filenames are different, you need to edit the Step 1 script (`tRNAseq_script_BACS.slurm`) where it constructs FASTQ paths:

   * `${RAWFASTQ_SOURCE}/${SAMPLE_NAME}_R1_001.fastq.gz`
   * `${RAWFASTQ_SOURCE}/${SAMPLE_NAME}_R2_001.fastq.gz`

#### Step 1. Pre-processing & mapping (FASTQ → UMI-deduplicated BAM)

**Key variables to edit (if needed)**

* Working directory (default is fixed): `WORKING_DIR="$HOME/BACS_demo"`
* FASTQ folder (default): `RAWFASTQ_SOURCE="${WORKING_DIR}/seq_raw"`
* Adapter sequence used for trimming:

  * `ADAPTER_SEQ=AGATCGGAAGAGCACACGTCTGAA`
* Read structure / UMI extraction pattern (regex):

  * `UMI="^(?P<umi_1>.{15})(?P<discard_1>TCGACTCGAC).*(?P<discard_2>GATATCGTCAAGATCGGA)$"`
* Minimum insert length (default): `MIN_INSERT=15`

* MAPQ filter can be adjusted as your own desire:

  * `samtools view -bS -F 4 -q 1 mapped_${MIN_INSERT}/${SAMPLE}.sam > mapped_${MIN_INSERT}/${SAMPLE}.bam`

**Outputs created by Step 1**

* `clipped/` (fastp outputs + UMI-extracted FASTQ)
* `mapped_15/` (SAM/BAM + sorted/indexed mapped BAM)
* `dedup_15/` (UMI-deduplicated BAM + sorted/indexed BAM + idxstats)
* `shell_out_15/` (merged command log for reproducibility)

For the demo sample `demo_BA1`, the main output used in Step 2 is:

* `dedup_15/demo_BA1_dedup_sorted.bam` and `dedup_15/demo_BA1_dedup_sorted.bam.bai`

---

##### 1.1 Error correction (fastp; paired-end)

Purpose: correct sequencing errors using paired-end information.

```bash
fastp \
  -i seq_raw/${SAMPLE}_R1_001.fastq.gz \
  -I seq_raw/${SAMPLE}_R2_001.fastq.gz \
  -o clipped/${SAMPLE}_1_corrected.fastq.gz \
  -O clipped/${SAMPLE}_2_corrected.fastq.gz \
  --correction \
  --disable_adapter_trimming \
  --disable_quality_filtering \
  -j clipped/${SAMPLE}_corrected.json \
  -h clipped/${SAMPLE}_corrected.html
```

##### 1.2 Adapter trimming (fastp; Read1 only)

Purpose: trim the 3' adapter from Read 1 before UMI extraction / alignment.

```bash
fastp \
  -i clipped/${SAMPLE}_1_corrected.fastq.gz \
  -o clipped/${SAMPLE}_1_clipped.fastq.gz \
  -a ${ADAPTER_SEQ} \
  -w 4 \
  -j clipped/${SAMPLE}_clipped.json \
  -h clipped/${SAMPLE}_clipped.html
```

##### 1.3 UMI extraction (UMI-tools; regex)

Purpose: extract UMI and remove fixed flanking sequences based on the read structure.

```bash
umi_tools extract \
  --extract-method=regex \
  --bc-pattern='${UMI}' \
  -I clipped/${SAMPLE}_1_clipped.fastq.gz \
  -S clipped/${SAMPLE}_1_UMI.fastq.gz \
  -L clipped/${SAMPLE}_umi_extract.txt
```

##### 1.4 Length filtering (seqkit)

Purpose: discard reads shorter than the minimum insert length (`MIN_INSERT=15`).

```bash
seqkit seq -m ${MIN_INSERT} clipped/${SAMPLE}_1_UMI.fastq.gz > clipped/${SAMPLE}_1_UMI_${MIN_INSERT}.fastq
```

##### 1.5 Alignment (bowtie2; local mode)

Purpose: align reads to curated yeast mt-tRNA reference sequences.

```bash
bowtie2 -p 2 --local -L 16 -N 1 --mp 4 \
  -x sacCer3_tRNAs_Merged/sacCer3_tRNAs_Merged \
  -U clipped/${SAMPLE}_1_UMI_${MIN_INSERT}.fastq \
  -S mapped_${MIN_INSERT}/${SAMPLE}.sam
```

##### 1.6 Extract mapped reads + MAPQ/strand filtering (samtools)

Purpose: keep mapped reads, remove low-MAPQ alignments, keep forward-strand reads, then sort/index.

* Keep mapped reads: `-F 4`
* Remove MAPQ < 1: `-q 1`
* Keep forward strand: `-F 16`

```bash
samtools view -bS -F 4 -q 1 mapped_${MIN_INSERT}/${SAMPLE}.sam > mapped_${MIN_INSERT}/${SAMPLE}.bam
samtools view -b -F 16 mapped_${MIN_INSERT}/${SAMPLE}.bam > mapped_${MIN_INSERT}/${SAMPLE}_mapped.bam
samtools sort -o mapped_${MIN_INSERT}/${SAMPLE}_mapped_sorted.bam mapped_${MIN_INSERT}/${SAMPLE}_mapped.bam
samtools index mapped_${MIN_INSERT}/${SAMPLE}_mapped_sorted.bam
```

##### 1.7 UMI-based deduplication (UMI-tools) + final BAM preparation

Purpose: remove PCR duplicates using UMIs, then re-sort/index and generate alignment summary.

```bash
umi_tools dedup \
  --stdin=mapped_${MIN_INSERT}/${SAMPLE}_mapped_sorted.bam \
  --stdout=dedup_${MIN_INSERT}/${SAMPLE}_dedup.bam \
  --log=dedup_${MIN_INSERT}/${SAMPLE}_dedup.txt \
  --read-length

samtools sort -o dedup_${MIN_INSERT}/${SAMPLE}_dedup_sorted.bam dedup_${MIN_INSERT}/${SAMPLE}_dedup.bam
samtools index dedup_${MIN_INSERT}/${SAMPLE}_dedup_sorted.bam
samtools idxstats dedup_${MIN_INSERT}/${SAMPLE}_dedup_sorted.bam > dedup_${MIN_INSERT}/${SAMPLE}_idxstats.txt
```


## Step 2. Pileup / misincorporation summary (BAM → per-position CSV + plot)

**Script:** `tRNAseq_count_SC.py`

**Required inputs:**

* UMI-deduplicated, **sorted** BAM + BAI (output of Step 1)
* Reference FASTA: `sacCer3_tRNAs_Merged.fa`
* tRNA position file (Excel): `sacCer3_tRNA_position.xlsx` (sheet name: `Sequences`)

**Introduction:**

* Iterates over each reference tRNA (FASTA record) and generates a pysam pileup.
* For each reference position, it counts:Base counts: `A`, `T`, `C`, `G`, and `total`. Event counts: `misincorporation`, `deletion`, and `insertion`. Then computes per-position rates: `misincorporation_rate = misincorporation / total * 100`, `deletion_rate = deletion / total * 100`, * `RTstop` (a coverage-drop metric computed from a local window; see `RTstop_count()` in the script). These information can be visualize for each tRNA.

---

### Note 1 — How `sacCer3_tRNA_position.xlsx` is used (and how the “offset” works)

Inside `tRNA_base_pos()`, the script assumes the position table contains **two mirrored blocks of columns**:

* **First half (columns 1–144)**: the displayed tRNA information (e.g., base letter and formatted tRNA position label)
* **Second half (columns 145–288)**: the corresponding numeric position IDs used for matching

For a given pileup reference coordinate `genome_position = pileupcolumn.pos`, the script computes:

* `posID = genome_position - offset`
* Default `offset = 19`
* For `tRNA-His` only, `offset = 20` (this allows the special **-1** position to be represented)

The script searches the second half of the table to find the posID. If it finds a match, it then takes the value at the same column position in the first half as the corresponding base/position label. So the two halves must be perfectly paired: column 1 in the first half matches column 1 in the second half, column 2 matches column 2, and so on. If this alignment is off, the script will assign wrong tRNA positions.

---


---

### Run Step 2

```bash
python tRNAseq_count_SC.py \
  -f dedup_${MIN_INSERT}/${SAMPLE}_dedup_sorted.bam \
  -o ${SAMPLE}_pileup_out \
  -g sacCer3_tRNAs_Merged.fa \
  -tp sacCer3_tRNA_position.xlsx
```

---

## Step 3. Site filtering & spreadsheet output (CSV → final Ψ table)

**Script:** `Filter_spreadsheet_demo.R`

**Required inputs:**

* Step 2 per-position CSV outputs for 3 BACS-treated replicates and 3 untreated controls (demo file names in the script):

  * `Demo_Y-BA1.csv`, `Demo_Y-BA2.csv`, `Demo_Y-BA3.csv`
  * `Demo_Y-NC1.csv`, `Demo_Y-NC2.csv`, `Demo_Y-NC3.csv`

**Introduction:**
This script applies the following filters at each position:

* **Coverage ≥ 100**.
* **BACS-treated group (BA):** all three replicates must have **T→C conversion rate ≥ 10%**.
* **Untreated controls (NC):** each replicate must satisfy

  * **T→C rate ≤ 4%** *or* **T→C count ≤ 2**, and
  * **T→R rate ≤ 10%** (R = A or G).

---

### Key code blocks you may want to edit

#### (A) Candidate site filter (BA group) and background filter (NC group)

```r
# ===BACS group filter===
b1 <- BA1 %>% select(chromosome, tRNA_pos, BA1_T2C_rate = T2C_rate)
b2 <- BA2 %>% select(chromosome, tRNA_pos, BA2_T2C_rate = T2C_rate)
b3 <- BA3 %>% select(chromosome, tRNA_pos, BA3_T2C_rate = T2C_rate)

candidate_sites <- b1 %>%
  inner_join(b2, by = c("chromosome","tRNA_pos")) %>%
  inner_join(b3, by = c("chromosome","tRNA_pos")) %>%
  filter(BA1_T2C_rate >= 10,
         BA2_T2C_rate >= 10,
         BA3_T2C_rate >= 10) %>%
  select(chromosome, tRNA_pos) %>%
  distinct()

# ===Untreated group filter===
NC_all <- bind_rows(NC1, NC2, NC3)

nc_perrep <- NC_all %>%
  mutate(
    pass_T2C = (!is.na(T2C_rate) & T2C_rate <= 4) | (T2C <= 2),
    pass_T2R = (!is.na(T2R_rate) & T2R_rate <= 10)
  ) %>%
  group_by(chromosome, tRNA_pos) %>%
  summarise(
    n_nc = n(),
    all_T2C = all(pass_T2C),
    all_T2R = all(pass_T2R),
    pass_bg_all = all_T2C & all_T2R,
    NC_T2C_rates = paste(round(T2C_rate, 3), collapse = ","),
    NC_T2R_rates = paste(round(T2R_rate, 3), collapse = ","),
    .groups = "drop"
  ) %>%
  filter(n_nc >= 3)

candidate_sites <- candidate_sites %>%
  inner_join(nc_perrep %>% filter(pass_bg_all) %>% select(chromosome, tRNA_pos),
             by = c("chromosome","tRNA_pos"))
```

#### (B) Standard-curve / calibration (T→C rate → Ψ %)

> Replace the conversion factors below with those derived from your own spike-in standard curve.

```r
# ===replace with your STD cruve===
convert_to_psi <- function(t2c_pct, sample) {
  if (sample %in% c("BA1","NC1")) {
    return(t2c_pct / 0.651)
  } else if (sample %in% c("BA2","NC2")) {
    return(t2c_pct / 0.628)
  } else if (sample %in% c("BA3","NC3")) {
    return(t2c_pct / 0.588)
  } else {
    return(t2c_pct)
  }
}
```

---

### Run Step 3

Before running: set a valid `setwd(...)` in the script (or run from the folder containing the input CSV files).

```bash
Rscript Filter_spreadsheet_demo.R
```

---

## Method reference

* Xu H, et al. (2024). (BACS original paper; fill in full citation here.)

## Citation

* (Please cite our paper/preprint when available.)

## License

* (Please cite our paper/preprint when available.)

---

