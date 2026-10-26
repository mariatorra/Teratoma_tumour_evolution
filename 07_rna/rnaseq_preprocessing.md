RNA-seq processing: quality control, trimming, alignment and gene
counting
================

RNA-seq reads were extracted from CRAM files to FASTQ, quality-checked
with FastQC/MultiQC, adapter- and quality-trimmed with Cutadapt,
re-checked with FastQC/MultiQC, aligned to GRCh37 with STAR and assigned
to genes with featureCounts.

Software: biobambam2 v2.0.180; FastQC v\[X\]; MultiQC v\[X\]; Cutadapt
v\[X\]; STAR v2.5.2a; samtools v1.19; featureCounts (Subread) v\[X\].
Reference: GRCh37d5 with Ensembl release 75 gene annotation.

## 1. CRAM to FASTQ

``` bash
# runs.txt: one line per sequencing run and lane (run ID, lane)
# <run>_<lane>.sample_supplier_name.txt: one line per CRAM, format <cram>:<sample>
cat runs.txt | while read -r PID LANE ; do
  mkdir ${PID}_${LANE}.fastq
  for line in `cat ${PID}_${LANE}.sample_supplier_name.txt` ; do
    cram=`echo $line | sed -e 's/:.*//'`
    sample=`echo $line | sed -e 's/.*://'`
    file=`echo $line | sed -e 's/.*#//' | sed -e 's/\..*//'`
    file=${sample}_${file}
    bamtofastq inputformat=cram F=${PID}_${LANE}.fastq/$file.1.fastq F2=${PID}_${LANE}.fastq/$file.2.fastq filename=$cram
  done
done

#FASTQ files were gzip-compressed and collected in one directory
```

## 2. FastQC & MultiQC

``` bash
ls --color=never *fastq.gz > samples.txt

while read -r sample ; do
  fastqc ${sample}
done < samples.txt

multiqc .
```

## 3. Trimming (Cutadapt)

Adapters and sequences removed from both reads:

- Illumina adapter: AGATCGGAAGAGC
- [Clontech SMARTer II A
  oligonucleotide](https://www.takarabio.com/documents/User%20Manual/SMARTer%20PCR%20cDNA%20Synthesis%20Kit%20User%20Manual%20%28PT4097/SMARTer%20PCR%20cDNA%20Synthesis%20Kit%20User%20Manual%20%28PT4097-1%29_040114.pdf):
  AAGCAGTGGTATCAACGCAGAGTAC, and its reverse complement
  GTACTCTGCGTTGATACCACTGCTT
- Homopolymer tails: poly-A, poly-T, poly-C and poly-G (10 nt)

``` bash
# samples.txt: one sample name per line; input files are <sample>*.1.fastq.gz and <sample>*.2.fastq.gz
mkdir -p cutadapt_minimalist

while read -r sample ; do
cutadapt \
  -a AGATCGGAAGAGC \
  -a AAGCAGTGGTATCAACGCAGAGTAC \
  -a GTACTCTGCGTTGATACCACTGCTT \
  -a AAAAAAAAAA \
  -a TTTTTTTTTT \
  -a CCCCCCCCCC \
  -a GGGGGGGGGG \
  -A AGATCGGAAGAGC \
  -A AAGCAGTGGTATCAACGCAGAGTAC \
  -A GTACTCTGCGTTGATACCACTGCTT \
  -A AAAAAAAAAA \
  -A TTTTTTTTTT \
  -A CCCCCCCCCC \
  -A GGGGGGGGGG \
  --times 2 \
  --overlap 1 \
  --error-rate 0.1 \
  --quality-cutoff 20 \
  --minimum-length 20 \
  --trim-n \
  --output cutadapt_minimalist/${sample}.1.fastq.gz \
  --paired-output cutadapt_minimalist/${sample}.2.fastq.gz \
  ${sample}*.1.fastq.gz \
  ${sample}*.2.fastq.gz
done < samples.txt
```

## 4. FastQC & MultiQC (trimmed reads)

``` bash
# Same QC as in step 2, run on the trimmed reads in cutadapt_minimalist/
cd cutadapt_minimalist
ls --color=never *fastq.gz > samples.txt

while read -r sample ; do
  fastqc ${sample}
done < samples.txt

multiqc .
```

## 5. STAR alignment and BAM indexing

Trimmed FASTQ files were moved to a directory called `fastq/`.

``` bash
mkdir star_bam

# Alignment (STAR v2.5.2a; genome index: GRCh37d5, Ensembl 75)
for sample in $(ls --color=never fastq/*.1.fastq.gz | sed -e 's/\.1.fastq.gz//' | xargs -n 1 basename);
do
STAR --runThreadN 4 --outSAMstrandField intronMotif --outFileNamePrefix ./star_bam/$sample --outSAMattributes NH HI NM MD AS XS --limitBAMsortRAM 25000000000 --outSAMtype BAM SortedByCoordinate --genomeDir path/to/GRCh37d5/star/e75/ --readFilesCommand zcat --readFilesIn fastq/$sample.1.fastq.gz fastq/$sample.2.fastq.gz
done

# Indexing (run within star_bam/)
for sample in $(ls *.bam | sed -e 's/Aligned.sortedByCoord.out.bam//' | xargs -n 1 basename);
do
samtools index "$sample"Aligned.sortedByCoord.out.bam
done
```

## 6. Gene counts (featureCounts)

``` bash
mkdir -p featurecounts
featureCounts -T 4 -Q 30 -p --countReadPairs -C -B -t exon -g gene_name -a path/to/GRCh37d5/ensembl_e75.gtf -o ./featurecounts/GRCh37_FeatureCounts.txt ./star_bam/*.bam
```
