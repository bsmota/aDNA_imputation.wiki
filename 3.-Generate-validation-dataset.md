# Step 1: trim high-coverage bam files
At this step, it is important to know how much post-mortem damage in the form of C-to-T substitutions exists in the ancient genomes. The figure below depicts the frequencies of the different base substitutions as a function of the position in the reads for the two example genomes:

 <img src="https://github.com/bsmota/aDNA_imputation/assets/69356354/e29db2ba-5d13-4c5f-ba5d-85b9b9b4fcea" width="800" height="800">

The libraries of RISE1159 underwent a partial UDG-treatment and only the first (and last) positions in the reads show an excess of C-to-T substitutions. As such, we can be less stringent when trimming the ends of the reads for this genome. In this tutorial, we will trim 5 and 10 base pairs at the ends of the reads for RISE1159 and Yana, respectively.

```bash
BAMDIR=PATHTOHIGHCOVERAGE
#RISE1159
bamUtil/bam trimBam ${BAMDIR}/RISE1159.chr20.bam ${BAMDIR}/RISE1159.trim.chr20.bam 5
samtools index ${BAMDIR}/RISE1159.trim.chr20.bam

#Yana
bamUtil/bam ${BAMDIR}/trimBam ${BAMDIR}/Yana.chr20.bam Yana.trim.chr20.bam 5
samtools index Yana.trim.chr20.bam
```

# Step 2: genotype calling at the 1000 Genomes sites 

```bash
PDIR1=validation/calls
SPL=$1
CHR=20
BAM=${SPL}.trim.chr20.bam
FASTA=hs.build37.1/hs.build37.1.fa

#Position file	
VCF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz
TSV=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.tsv.gz

mkdir -p ${PDIR1}/chr${CHR}/

#Output VCF and LOG files
SPL1=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.calls.spl
OUT=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.calls.vcf.gz
TMP=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.calls.tmp.vcf.gz
LOG=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.calls.log

#Call genotypes using bcftools
echo ${BAMDIR}/${BAM} $SPL > $SPL1
bcftools mpileup -f $FASTA -I -E -a 'FORMAT/DP' --ignore-RG -T $VCF  -Q 20 -q 30 -C 50 -r $CHR ${BAMDIR}/${BAM} | bcftools call -Aim -C alleles -T $TSV -Oz -o $OUT
bcftools reheader -s $SPL1 -o $TMP $OUT
mv $TMP $OUT
bcftools index -f $OUT
echo $CHR $BAM $? >> $LOG
```

# Step 3: restrict to the 1000 Genomes accessible genome mask
```bash
SPL=$1
CHR=20
MSK=accessible_genome_masks/chr${CHR}.bed.gz
HEA=accessible_genome_masks/header.txt

INP=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.calls.vcf.gz
OUT=${PDIR1}/chr${CHR}/${SPL}.trimmed.Q20.q30.1000G.mask.calls.vcf.gz

bcftools annotate -a $MSK -m MASK=strict -h $HEA -c CHROM,POS,FROM,TO $INP | bcftools view -i 'INFO/MASK="strict"' -Oz -o $OUT
bcftools index -f $OUT

```
