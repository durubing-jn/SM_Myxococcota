# Myxococcota Bioinformatics Pipeline

This document summarizes the main bioinformatics commands used for genome collection, genome quality control, species-level dereplication, taxonomic reassessment, phylogenomic analysis, BGC prediction, GCF clustering, terpene marker-gene annotation, and marine metatranscriptomic quantification.

Only the main bioinformatics workflow is included here. Plotting and manuscript figure scripts are not included.

## Recommended Directory Layout

The workflow is organized by analysis step. The numbered directories below are recommended for GitHub release and for rerunning the pipeline on a computing cluster.

```text
01.genome_download/
├── Myxococcota_all_genomes.txt
├── ncbi_genomes/
└── mag_genomes/

02.genome_quality/
├── checkm/
├── checkm2/
└── quality_summary/

03.dereplication/
└── drep95/

04.taxonomy_gtdbtk/
├── gtdbtk_out/
└── curated_myxococcota_genomes/

05.phylogeny/
├── gtdbtk.bac120.user_msa.fasta
├── gtdbtk.bac120.trimmed.fasta
└── bac120.SEGC.tree

06.bgc_prediction/
├── antismash/
└── BGC_gbk/

07.gcf_clustering/
└── bigscape/

08.terpene_marker_annotation/
├── terpene_bgc_fasta/
├── genes_proteins/
├── clean_ec_prediction/
└── myxococcota.terpene.gene.fa

09.metatranscriptome/
├── rawdata/
├── cleandata/
├── bowtie/
├── stat/
└── counts/
```

## 1. Download Myxococcota Genomes From NCBI

Public genomes annotated as Myxococcota were downloaded from the NCBI Assembly database. RefSeq FTP paths were preferred when available; GenBank FTP paths were used as fallback.

```bash
mkdir -p 01.genome_download/ncbi_genomes

esearch -db assembly \
  -query '("Myxococcota"[Organism:exp]) AND ("latest refseq"[filter] OR "latest genbank"[filter]) NOT anomalous[filter]' \
| esummary \
| xtract -pattern DocumentSummary -element FtpPath_RefSeq,FtpPath_GenBank \
| awk -F'\t' '{
    p=$1;
    if (p=="-" || p=="") p=$2;
    if (p!="" && p!="-") {
      n=split(p,a,"/");
      fn=a[n];
      print p "/" fn "_genomic.fna.gz";
    }
  }' \
| sed 's#^ftp://#https://#' \
| sort -u \
> 01.genome_download/Myxococcota_all_genomes.txt
```

Download genome FASTA files:

```bash
wget -c \
  -P 01.genome_download/ncbi_genomes \
  -i 01.genome_download/Myxococcota_all_genomes.txt
```

MAGs can be placed in:

```text
01.genome_download/mag_genomes/
```

## 2. Genome Quality Assessment

Genome quality was assessed using CheckM and CheckM2.

### 2.1 CheckM

```bash
mkdir -p 02.genome_quality/checkm

run_checkm() {
  genome_set="$1"

  checkm lineage_wf \
    -x fa \
    "${genome_set}" \
    "02.genome_quality/checkm/$(basename "${genome_set}")" \
    -t 20 \
    --tmpdir 02.genome_quality/checkm/tmp \
    --pplacer_threads 20
}

export -f run_checkm
parallel -j 4 run_checkm :::: genome_set.list
```

Extract CheckM summary information:

```bash
mkdir -p 02.genome_quality/quality_summary

python extract_checkm_info.py \
  -i 02.genome_quality/checkm/merged_all.bin_stats_ext.tsv \
  -o 02.genome_quality/quality_summary/checkm_summary.csv
```

### 2.2 CheckM2

```bash
conda activate checkm2_2

mkdir -p 02.genome_quality/checkm2

checkm2 predict \
  --threads 80 \
  -x fna \
  -i 01.genome_download/ncbi_genomes \
  -o 02.genome_quality/checkm2 \
  --database_path /path/to/uniref100.KO.1.dmnd
```

## 3. Species-Level Dereplication

Genomes passing quality control were dereplicated at 95% ANI using dRep.

```bash
mkdir -p 03.dereplication

dRep dereplicate \
  03.dereplication/drep95 \
  -g 02.genome_quality/quality_summary/high_quality_genomes/*.fa \
  -p 30 \
  --ignoreGenomeQuality \
  -pa 0.9 \
  -sa 0.95 \
  -nc 0.3
```

Representative species genomes are located in:

```text
03.dereplication/drep95/dereplicated_genomes/
```

## 4. Taxonomic Reassessment With GTDB-Tk

Representative genomes were reclassified using GTDB-Tk. Genomes reassigned outside Myxococcota were removed from downstream analyses.

```bash
mkdir -p 04.taxonomy_gtdbtk

gtdbtk classify_wf \
  --genome_dir 03.dereplication/drep95/dereplicated_genomes/ \
  --out_dir 04.taxonomy_gtdbtk/gtdbtk_out \
  --cpus 100 \
  --pplacer_cpus 30 \
  --skip_ani_screen \
  --extension fa
```

Curated Myxococcota genomes should be copied or symlinked to:

```text
04.taxonomy_gtdbtk/curated_myxococcota_genomes/
```

## 5. Phylogenomic Tree Construction

GTDB-Tk bacterial marker-gene alignments were extracted, trimmed with BMGE, and used to infer a phylogenomic tree with FastTree. Non-Myxococcota sequences should be removed before tree construction if needed.

```bash
mkdir -p 05.phylogeny

aln="04.taxonomy_gtdbtk/gtdbtk_out/align/gtdbtk.bac120.user_msa.fasta.gz"

if [ -s "$aln" ]; then
  gzip -dc "$aln" > 05.phylogeny/gtdbtk.bac120.user_msa.fasta
fi

bmge \
  -i 05.phylogeny/gtdbtk.bac120.user_msa.fasta \
  -t AA \
  -g 0.5 \
  -h 1 \
  -b 1 \
  -w 1 \
  -of 05.phylogeny/gtdbtk.bac120.trimmed.fasta

FastTree 05.phylogeny/gtdbtk.bac120.trimmed.fasta \
  > 05.phylogeny/bac120.SEGC.tree
```

## 6. BGC Prediction With antiSMASH

BGCs were predicted from curated Myxococcota genomes using antiSMASH.

```bash
mkdir -p 06.bgc_prediction/antismash

run_antismash() {
  genome_id="$1"

  antismash "04.taxonomy_gtdbtk/curated_myxococcota_genomes/${genome_id}.fa" \
    --taxon bacteria \
    --output-dir "06.bgc_prediction/antismash/${genome_id}" \
    --genefinding-tool prodigal \
    -c 1 \
    --cc-mibig \
    --clusterhmmer \
    --tfbs \
    --cb-knownclusters \
    --rre
}

export -f run_antismash
parallel -j 100 run_antismash :::: curated_myxococcota_genome.id
```

Collect antiSMASH region files for downstream BiG-SCAPE analysis:

```bash
mkdir -p 06.bgc_prediction/BGC_gbk

find 06.bgc_prediction/antismash \
  -name "*.region*.gbk" \
  -exec cp {} 06.bgc_prediction/BGC_gbk/ \;
```

## 7. GCF Clustering With BiG-SCAPE

Predicted BGCs were clustered into gene cluster families using BiG-SCAPE v2.

```bash
conda activate bigscapev2

mkdir -p 07.gcf_clustering

bigscape cluster \
  -i 06.bgc_prediction/BGC_gbk \
  -o 07.gcf_clustering/bigscape \
  -p /path/to/Pfam-A.hmm \
  -c 48 \
  --gcf-cutoffs 0.3 \
  --alignment-mode glocal \
  --extend-strategy greedy \
  --classify legacy \
  --include-singletons \
  --profiling \
  --record-type region
```

## 8. Terpene BGC Gene Prediction and EC Annotation

Terpene BGC sequences were extracted from antiSMASH outputs and placed in:

```text
08.terpene_marker_annotation/terpene_bgc_fasta/
```

Protein-coding genes in terpene BGC sequences were predicted using Prodigal.

```bash
mkdir -p \
  08.terpene_marker_annotation/genes_proteins/proteins \
  08.terpene_marker_annotation/genes_proteins/nucleotides \
  08.terpene_marker_annotation/genes_proteins/gff

run_prodigal() {
  genome_id="$1"

  prodigal \
    -i "08.terpene_marker_annotation/terpene_bgc_fasta/${genome_id}.fa" \
    -a "08.terpene_marker_annotation/genes_proteins/proteins/${genome_id}.proteins.fasta" \
    -d "08.terpene_marker_annotation/genes_proteins/nucleotides/${genome_id}.nucleotides.fasta" \
    -p meta \
    -f gff \
    > "08.terpene_marker_annotation/genes_proteins/gff/${genome_id}.gff"
}

export -f run_prodigal
parallel -j 40 run_prodigal :::: terpene_bgc.id
```

Merge terpene BGC nucleotide sequences:

```bash
cat 08.terpene_marker_annotation/genes_proteins/nucleotides/*.nucleotides.fasta \
  > 08.terpene_marker_annotation/myxococcota.terpene.gene.fa
```

Predict EC numbers using CLEAN:

```bash
conda activate CLEAN

mkdir -p 08.terpene_marker_annotation/clean_ec_prediction

python CLEAN_infer_fasta.py \
  --fasta_data 08.terpene_marker_annotation/myxococcota.terpene.protein.clean
```

## 9. Marine Metatranscriptomic Data Processing

### 9.1 Download metatranscriptomic reads

```bash
mkdir -p 09.metatranscriptome/rawdata

download_sample() {
  url="$1"
  out="09.metatranscriptome/rawdata/$(basename "$url")"

  echo "[INFO] Downloading ${out}"
  wget -c \
    --retry-connrefused \
    --tries=20 \
    --timeout=30 \
    "$url" \
    -O "$out"
}

export -f download_sample
parallel -j 10 download_sample :::: download.id2
```

### 9.2 Quality trimming

```bash
mkdir -p 09.metatranscriptome/cleandata

trim_sample() {
  sample="$1"

  trim_galore \
    -o 09.metatranscriptome/cleandata \
    --gzip \
    --paired \
    "09.metatranscriptome/rawdata/${sample}_1.fastq.gz" \
    "09.metatranscriptome/rawdata/${sample}_2.fastq.gz"
}

export -f trim_sample
parallel -j 10 trim_sample :::: ocean.sample.id
```

### 9.3 Build Bowtie2 index

```bash
bowtie2-build \
  -f 08.terpene_marker_annotation/myxococcota.terpene.gene.fa \
  --threads 6 \
  09.metatranscriptome/myxococcota.terpene.gene
```

### 9.4 Map reads and calculate FPKM

Reads were mapped to terpene marker genes using Bowtie2. FPKM was calculated using total raw paired-end fragments as the library-size denominator.

```bash
mkdir -p \
  09.metatranscriptome/bowtie \
  09.metatranscriptome/stat \
  09.metatranscriptome/counts

while read -r sample; do
  echo "[INFO] Processing sample: ${sample}"

  raw_lines=$(zcat "09.metatranscriptome/cleandata/${sample}_1_val_1.fq.gz" | wc -l)
  total_reads=$((raw_lines / 4))

  echo "[INFO] Total fragments for ${sample}: ${total_reads}"

  bowtie2 \
    -x 09.metatranscriptome/myxococcota.terpene.gene \
    -1 "09.metatranscriptome/cleandata/${sample}_1_val_1.fq.gz" \
    -2 "09.metatranscriptome/cleandata/${sample}_2_val_2.fq.gz" \
    -S "09.metatranscriptome/bowtie/${sample}_final.sam" \
    -p 12 \
    --very-sensitive-local \
    --no-mixed \
    --no-discordant \
    2> "09.metatranscriptome/stat/${sample}.bowtie2.stat"

  samtools view -@ 6 -bS "09.metatranscriptome/bowtie/${sample}_final.sam" \
    | samtools sort -@ 6 -o "09.metatranscriptome/bowtie/${sample}_final.sorted.bam"

  samtools index "09.metatranscriptome/bowtie/${sample}_final.sorted.bam"

  samtools idxstats "09.metatranscriptome/bowtie/${sample}_final.sorted.bam" \
    > "09.metatranscriptome/counts/${sample}.idxstats.tsv"

  {
    echo -e "gene\tlength_bp\tcount\tFPKM"
    awk -v TOTAL="${total_reads}" '
      $1 != "*" {
        gene = $1;
        gene_len = $2;
        count = $3;
        fpkm = (count * 1e9) / (TOTAL * gene_len);
        printf "%s\t%d\t%d\t%.6f\n", gene, gene_len, count, fpkm;
      }
    ' "09.metatranscriptome/counts/${sample}.idxstats.tsv"
  } > "09.metatranscriptome/counts/${sample}.FPKM.tsv"

  rm -f "09.metatranscriptome/bowtie/${sample}_final.sam"

  echo "[INFO] Finished sample: ${sample}"
done < ocean.sample.id2
```

