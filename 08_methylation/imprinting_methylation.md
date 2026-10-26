DNA methylation at imprinted loci (EM-seq, wgbstools)
================

EM-seq reads were aligned to the GRCh37 (hg19) reference genome with
Bismark v0.22.2 (Krueger & Andrews, 2011), which uses Bowtie2 (Langmead
& Salzberg, 2012) as its underlying aligner. The Bismark-aligned BAMs
are the input to the wgbstools (v0.3.0) steps below.

# 1. Alignment (Bismark v0.22.2)

``` bash
# Alignment: Bismark v0.22.2 (Bowtie2 backend) against GRCh37.
# The exact Bismark command line is recorded in each BAM header:
samtools view -H "$bam" | grep '^@PG'
```

# 2. Convert Bismark BAMs to .pat (compact fragment-level format)

``` bash
# wgbstools v0.3.0, DOI: 10.26508/lsa.202503514
wgbstools bam2pat "$bam" --genome hg19 --out_dir "$OUT_DIR" --threads "${LSB_DJOB_NUMPROC:-4}" -f
```

# 3. Methylation at imprinted loci

``` bash
# Run for each sample and each imprinted DMR in imprinted_dmrs.bed (hg19; regions from PMID 27911167).
# --strict: keep only CpGs inside the region
# --strip: drop trailing uninformative positions
# --uxm 0.65: reads with >=65% methylated CpGs = methylated, <=35% = unmethylated, otherwise intermediate
# The average methylation reported by wgbstools vis was recorded per sample and region.
wgbstools vis <sample>.pat.gz -r <chr:start-end> --strict --strip --uxm 0.65
```

The average methylation reported was used for downstream plotting.
