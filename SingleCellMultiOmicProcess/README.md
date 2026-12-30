## barcodefile
```
zcat ${cellranger path}/lib/python/cellranger/barcodes/737K-arc-v1.txt.gz > barcodefile/RNA.737K-arc-v1.txt
zcat ${cellranger-atac path}/lib/python/atac/barcodes/737K-arc-v1.txt.gz > barcodefile/DNA.737K-arc-v1.txt
paste RNA.737K-arc-v1.txt DNA.737K-arc-v1.txt | sed 's/\t/,/' > barcodefile/RNADNA.737K.barcodetranslate.txt
```
## geneinfo
```
perl -lane 'if($F[2] eq "gene"){if(/gene_id "(.+?)";.+?gene_type "(.+?)";.+?gene_name "(.+?)";/){print "$F[0]\t".($F[3]-1)."\t$F[4]\t$1\t.\t$F[6]\t$3\t$2"}}' ${cellranger path}/genome/refdata-gex-mm10-2020-A/genes/genes.gtf > geneinfo/mm10.info
```


## scRNA
In the software parameter, cellranger is used to proccess scRNA data. [cellranger](https://www.10xgenomics.com/support/software/cell-ranger/latest)

## scATAC
- 1. Splitting large files into smaller chunk, trimming [Nextera Transposase Sequence](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) by using [Trimmomatic](https://github.com/usadellab/Trimmomatic).
- 2. Detecting barcode by using STARsolo, aligning by using [BWA-MEM](https://github.com/lh3/bwa).
- 3. Removing PCR reads by using [Picard](https://broadinstitute.github.io/picard/).
- 4. Peak calling by using [MACS2](https://github.com/macs3-project/MACS).
- 5. Generating the single cell fragment (+4, -5) result and the peak count matrix.

## scHi-C
- 1. Splitting large files into smaller chunk, trimming [Nextera Transposase Sequence](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) by using [Trimmomatic](https://github.com/usadellab/Trimmomatic).
- 2. Detecting barcode by using STARsolo, aligning by using [BWA-MEM](https://github.com/lh3/bwa), selecting uu|UU|Uu|uU|UR|RU type reads in [pairtools](https://github.com/open2c/pairtools) result.
- 3. Removing PCR reads by using [Picard](https://broadinstitute.github.io/picard/).
- 4. Generating the single cell contact and hic/cool file.

## ChAIR-DNA
- 1. Splitting large files into smaller chunk, trimming [Nextera Transposase Sequence](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) by using [Trimmomatic](https://github.com/usadellab/Trimmomatic), linker calling and removing by using [cutadapt](https://github.com/marcelm/cutadapt).
- 2. Detecting barcode by using STARsolo, aligning by using [BWA-MEM and BWA-aln](https://github.com/lh3/bwa).
- 3. Removing PCR reads by using [Picard](https://broadinstitute.github.io/picard/).
- 4. Extract the ATAC signal reads, Peak calling by using [MACS2](https://github.com/macs3-project/MACS), Generating the single cell fragment (+4, -5) result and the peak count matrix.
- 5. Extract the interaction signal reads, Generating the single cell contact and hic/cool file.

## Tips
#### 1. Determine barcode location and orientation (eg. ChAIR).
```
zcat SCG0074-15872_SI-NA-D6_S5_L003_R2_001.fastq.gz | awk 'NR%4==2' | head -1000000 | cut -c 1-16 | sort | uniq | cat - ATAC.737K-arc-v1.txt | sort | uniq -d | wc -l
zcat SCG0074-15872_SI-NA-D6_S5_L003_R2_001.fastq.gz | awk 'NR%4==2' | head -1000000 | cut -c 9-24 | sort | uniq | cat - ATAC.737K-arc-v1.txt | sort | uniq -d | wc -l 
zcat SCG0074-15872_SI-NA-D6_S5_L003_R2_001.fastq.gz | awk 'NR%4==2' | head -1000000 | cut -c 1-16 | tr ACGT TGCA | rev | sort | uniq | cat - ATAC.737K-arc-v1.txt | sort | uniq -d | wc -l 
zcat SCG0074-15872_SI-NA-D6_S5_L003_R2_001.fastq.gz | awk 'NR%4==2' | head -1000000 | cut -c 9-24 | tr ACGT TGCA | rev | sort | uniq | cat - ATAC.737K-arc-v1.txt | sort | uniq -d | wc -l
```
