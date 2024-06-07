# Imputation of ancient human genomes tutorial

You can find in this tutorial the necessary steps to assess imputation accuracy for ancient human genomes. In what follows, we will use the genome build37 and we will restrict the analysis to chromosome 20. The code below can be applied to different genome builds and can be easily adapted to include all autosomes. This tutorial describes how to impute with both GLIMPSE 1 and GLIMPSE 2. 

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


## Part 1: prepare reference panel for imputation

### Step 1.1: remove singletons and restrict to bi-allelic SNPs

For the hg19 case (number of reference genomes = 2504)

```bash
#Specify path
PATH=PATHTOREFPANEL
#Input file: chr20 of 1000G
INP=${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
OUT=${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz

#Remove singletons: -e'AC=1 && AC=5007'
#Keep bi-allelic SNPs: -m 2 -M 2 --types=snps 
bcftools view -e'AC=1 | AC=5007' -m 2 -M 2 --types=snps $INP -Oz -o $OUT
bcftools index -f $OUT
```

### Step 1.2: generate position files required for generating genotype likelihoods

```bash
INP=${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz
VCF=${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz
TSV=${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.tsv.gz

#VCF file without genotypes, positions only 
bcftools view -G  $INP -Oz -o $VCF
bcftools index -f $VCF

#generate tab separated file with list of SNPs (3 columns)
#CHROM POS REF,ALT
bcftools query -f '%CHROM\t%POS\t%REF,%ALT\n' $INP | bgzip -c > $TSV
tabix $TSV
```

At this point, for chromosome 20, you should have files containing 971,479 SNPs:

```bash
#Count number of variants in genotype file:
zgrep -v '#' ${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz | wc -l

#Count number of variants in position tsv file
zcat ${PATH}/ALL.chr20.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.tsv.gz | wc -l
```

## Part 2: downsample ancient genomes

To assess imputation accuracy, at this step we will downsample high-coverage ancient genomes to three different coverages—0.1x, 0.5x and 1x—and we will use the high-coverage genotypes as ground truth. For that, we need to i) estimate depth of coverage at the imputation reference panel sites and ii) calculate the downsampling fraction *fr* and iii) dowsample using *samtools -s seed.fr. Step i) entails genotype calling at the reference panel sites using the files we produced before (step 1.2) and extract the INFO/DP field for the ancient genome calls to a file. 

In step ii) we will estimate depth of coverage and calculate the required fraction to obtain the downsampling fraction:

*s:* read depth sum across all sites in the reference panel

*l:* number of sites

*c:* dowsampling coverage

Depth of coverage: $DoC=s/l$

Fraction of reads remaining so that the final genome has an average genome coverage equal to *c :* 

$$
fr=c/DoC=cl/s
$$

Write a bash script step2_downsample.sh:

```bash
#!/bin/bash
#Sample ID
SPL=$1
#BAM
BAM=$2
#CHR
CHR=20

#Pointer to project
PDIR1=${PATH}/calls
mkdir -p ${PDIR1}/chr${CHR}/

#fasta file
FASTA=${PATH}/hs.build37.1/hs.build37.1.fa

#Reference panel position files	
VCF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz
TSV=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.tsv.gz

#Output VCF and LOG files
SPL1=${PDIR1}/chr${CHR}/${SPL}.raw.calls.spl
OUT=${PDIR1}/chr${CHR}/${SPL}.raw.calls.vcf.gz
TMP=${PDIR1}/chr${CHR}/${SPL}.raw.calls.tmp.vcf.gz
LOG=${PDIR1}/chr${CHR}/${SPL}.raw.calls.log

#Step i) call genotypes using bcftools for the original high-coverage ancient genome
echo ${BAM} $SPL > $SPL1
bcftools mpileup -f $FASTA -I -E -a 'FORMAT/DP' --ignore-RG -T $VCF  -r $CHR ${BAM} | bcftools call -Aim -C alleles -T $TSV -Oz -o $OUT
bcftools reheader -s $SPL1 -o $TMP $OUT
mv $TMP $OUT
bcftools index -f $OUT
echo $CHR $BAM $? >> $LOG

# Extract the read depth for all sites 
bcftools query -f '%INFO/DP\n' ${PDIR1}/chr${CHR}/${SPL}.raw.calls.vcf.gz | gzip -c >> ${PDIR1}/${SPL}.cov.gz

# Three downsampling coverages
for COV in 0.1 0.5 1.0; do
	mkdir -p ${PDIR1}/cov${COV}/bams
	# Output downsampled bam file
	DS_BAM=${PDIR1}/cov${COV}/bams/${SPL}.bam

	#Step ii) compute fraction of reads from INFO/DP: FRAC=seed.fr (seed=1)
	FRAC=$(zcat ${PDIR1}/${SPL}.cov.gz | awk -v c=$COV 'BEGIN { s = 0; l=0; } { s+=$1; l++; } END { print 1+c*l/s; }')
	echo $FRAC > ${PDIR1}/cov${COV}/bams/${SPL}.frac
	echo "Fraction=" $FRAC

	#Step iii) DOWNSAMPLING SEQUENCING READS
	echo "Downsampling Reads Coverage = " $COV "x ********************************"
	echo "DS_BAM = " $DS_BAM
 
	samtools view -T $FASTA -s $FRAC -bo $DS_BAM ${BAM}
	samtools index $DS_BAM
done
echo "END & DOWNSAMPLING";
```

Run script for each individual:

```bash
#make bash script executable
chmod u+x step2_downsampling.sh

./step2_downsampling.sh RISE1159 RISE1159.chr20.bam
./step2_downsampling.sh Yana Yana.chr20.bam
```

## Step 3: trim downsampled bam files

At this step we will trim 5 base pairs from the ends of the reads at bam files we downsampled in step 2.

Write a script step3_trimDownsampledBams.sh

```bash
# Sample ID
SPL=$1

for COV in 0.1 0.5 1.0; do
	INP=${PATH}/calls/cov${COV}/bams/${SPL}.bam
	OUT=${PATH}/calls/cov${COV}/bams/${SPL}.trim5.bam
	${PATHBIN}/bamUtil/bam trimBam $INP $OUT 5
	samtools index $OUT
done
```

Launch script for each individual sample


