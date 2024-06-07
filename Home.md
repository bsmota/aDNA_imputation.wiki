# Imputation of ancient human genomes tutorial

You can find in this tutorial the necessary steps to assess imputation accuracy for ancient human genomes. In what follows, we will use the genome build37 and we will restrict the analysis to chromosome 20. The code below can be applied to different genome builds and can be easily adapted to include all autosomes. This tutorial describes how to perform imputation using either GLIMPSE1 or GLIMPSE2. 

## References
### 1. GLIMPSE1 
Rubinacci et al. Efficient phasing and imputation of low-coverage sequencing data using large reference panels. *Nat Genet* **53**, 120–126 (2021). 
https://doi.org/10.1038/s41588-020-00756-0

https://odelaneau.github.io/GLIMPSE/glimpse1/tutorial_b38.html#run_preliminaries

### 2. GLIMPSE2
Rubinacci et al. Imputation of low-coverage sequencing data from 150,119 UK Biobank genomes. *Nat Genet* **55**, 1088–1090 (2023). 
https://doi.org/10.1038/s41588-023-01438-3

https://odelaneau.github.io/GLIMPSE/docs/tutorials/getting_started/

### 3. Imputation of ancient human genomes 
Sousa da Mota et al. Imputation of ancient human genomes. *Nat Commun* **14**, 3660 (2023). 
https://doi.org/10.1038/s41467-023-39202-0

https://github.com/bsmota/aDNA_imputation

### 4. Assessing the impact of post-mortem damage and contamination on imputation performance in ancient DNA
Garrido Marques et al. Assessing the impact of post-mortem damage and contamination on imputation performance in ancient DNA. *Sci Rep* **14**, 6227 (2024). 
https://doi.org/10.1038/s41598-024-56584-3

https://github.com/TozeMarques/PMD_Contamination_Impact_on_aDNA_Imputation

## Required software
* samtools
* bcftools
* GLIMPSE v1
* GLIMPSE v2

### bamUtil

We will use this tool to trim the ends of the reads from the bam files. 

How to use bamUtil to trim reads: https://genome.sph.umich.edu/wiki/BamUtil:_trimBam

GitHub page: https://github.com/statgen/bamUtil

**Installation:**

```bash
git clone https://github.com/statgen/bamUtil.git
make cloneLib; make
make install INSTALLDIR=pathToInstall
```


## Required data
### Two example high-coverage ancient genomes

**RISE1159 (4726-4830 ypb, Poland):** ancient genome (27.5x) from Schroeder et al., *PNAS* 2019 (https://doi.org/10.1073/pnas.1820210116) and Sousa da Mota et al., *Nat Comm* 2023 (https://doi.org/10.1038/s41467-023-39202-0)

**Yana (30950-32950 ybp, Siberia):** ancient genome (26.5x) from Sikora et al., *Nature* 2019  (https://doi.org/10.1038/s41586-019-1279-z)
```
# RISE1159
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR112/ERR11270548/RISE1159.bam
samtools index RISE1159.bam

#Extract chromosome 20 
samtools view RISE1159.bam 20 -b > RISE1159.chr20.bam
samtools index RISE1159.chr20.bam

# Yana
wget ftp://ftp.sra.ebi.ac.uk/vol1/run/ERR335/ERR3350997/Yana_old.sort.rmdup.realign.md.bam
samtools index Yana_old.sort.rmdup.realign.md.bam

#Extract chromosome 20 
samtools view Yana_old.sort.rmdup.realign.md.bam 20 -b > Yana.chr20.bam
samtools index Yana.chr20.bam

```
## 1000 Genomes reference panel

### hg19 1000G phase 3 (for this tutorial)

Download chromosome 20

```bash
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
```

### hg38 high-coverage 1000G, re-sequenced to 30x (for your information)

Download chromosome 20

## Acknowledgments


