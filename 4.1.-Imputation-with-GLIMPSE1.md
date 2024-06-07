## Step 1: genotype likelihoods

Write script step1_calling.sh:

```bash
#Pointer to project
PDIR1=PATHTOPROJECT

mkdir -p ${PDIR1}

CHR=20
#Sample ID
SPL=$1
#Downsampling coverage
COV=$2
#Untrimmed bam
BAM1=${PATH}/cov${COV}/bams/${SPL}.bam
#Trimmed bam
BAM2=${PATH}/cov${COV}/bams/${SPL}.trim5.bam

#Reference fasta
FASTA=${PATH}/hs.build37.1.fa

#Just SNPs for now
VTYPE=snps_only
REF=1000GP_nygc_umich
#Position file	
VCF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz
TSV=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.tsv.gz

#Calling
DIR=${PDIR1}/calls/cov${COV}/chr${CHR}

mkdir -p $DIR

# Generate genotype likelihoods for untrimmed bam file

#Output VCF and LOG files
SPL1=${DIR}/${SPL}.calls.spl
OUT1=${DIR}/${SPL}.calls.vcf.gz
TMP=${DIR}/${SPL}.calls.tmp.vcf.gz
LOG=${DIR}/${SPL}.calls.log

#Call genotypes using bcftools
echo ${BAM1} $SPL > $SPL1
bcftools mpileup -f $FASTA -I -E -a 'FORMAT/DP' --ignore-RG -T $VCF -r $CHR ${BAM1} | bcftools call -Aim -C alleles -T $TSV -Oz -o $OUT1
bcftools reheader -s $SPL1 -o $TMP $OUT1
mv $TMP $OUT1
bcftools index -f $OUT1
echo $CHR $BAM1 $? >> $LOG

# Generate genotype likelihoods for trimmed bam file

#Output VCF and LOG files
SPL1=${DIR}/${SPL}.trim5.calls.spl
OUT2=${DIR}/${SPL}.trim5.calls.vcf.gz
TMP=${DIR}/${SPL}.trim5.calls.tmp.vcf.gz
LOG=${DIR}/${SPL}.trim5.calls.log

#Call genotypes using bcftools
echo ${BAM2} $SPL > $SPL1
bcftools mpileup -f $FASTA -I -E -a 'FORMAT/DP' --ignore-RG -T $VCF -r $CHR ${BAM2} | bcftools call -Aim -C alleles -T $TSV -Oz -o $OUT2
bcftools reheader -s $SPL1 -o $TMP $OUT2
mv $TMP $OUT2
bcftools index -f $OUT2
echo $CHR $BAM2 $? >> $LOG
```

Launch script for each individual and coverage:

```bash
chmod u+x step1_calling.sh

for SPL in RISE1159 Yana; do
	for COV in 0.1 0.5 1.0; do
		./step1_calling.sh $SPL $COV
	done
done
```

## Step 2: chunking reference panel

We will use GLIMPSE_chunk the split the genome into chunks with a minimum size of 2,000,000 base pairs (*--window-size 2000000*) and with a buffer region of at least 200,000 bp (*--buffer-size 200000*). We will perform imputation on the regions of the target genomes defined by the coordinates of which chunk. 

```bash
CHR=20 
static_bins/GLIMPSE_chunk_static --input ${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz --region ${CHR} --window-size 2000000 --buffer-size 200000 --output chunks.chr20.txt
```

This command outputs a file with information for the chunks (17 chunks) in chromosome 20 in 6 columns:

chunkNumber CHR CHR:(startpos-buffer)-(endpos+buffer) CHR:startpos-endpos chunksize(bp)

```
0	20	20:60479-3920037	20:60479-3720037	365559	60719
1	20	20:3519935-7471682	20:3720042-7271629	3551588	60717
2	20	20:7071660-11405636	20:7271668-11205460	3933793	60718
3	20	20:11005416-15365242	20:11205474-15165236	3959763	60717
4	20	20:14965152-18961690	20:15165261-18761659	3596399	60718
5	20	20:18561602-22866944	20:18761682-22666855	3905174	60717
6	20	20:22466816-29419740	20:22666860-26133800	3466941	60718
7	20	20:25933971-31495381	20:26134051-31295366	5161316	30359
8	20	20:31095438-33668582	20:31295441-33468513	2173073	30357
9	20	20:33268295-37968973	20:33468552-37768954	4300403	60719
10	20	20:37568777-41911191	20:37768962-41711192	3942231	60717
11	20	20:41511208-45790505	20:41711226-45590503	3879278	60718
12	20	20:45390523-49472669	20:45590545-49272669	3682125	60716
13	20	20:49072946-53199278	20:49272957-52999146	3726190	60718
14	20	20:52799237-56589530	20:52999240-56389458	3390219	60717
15	20	20:56189454-60076089	20:56389460-59876038	3486579	60718
16	20	20:59676006-62965354	20:59876042-62965354	3089313	60716
```
## Step3: imputation

```bash
SPL=$1
COV=$2
CHR=20
VCF=${PDIR1}/calls/cov${COV}/chr${CHR}/${SPL}.calls.vcf.gz
REF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz
MAP=${PATH}/GMAP_shapeit4/chr${CHR}.b37.gmap.gz

while IFS="" read -r LINE || [ -n "$LINE" ];do

	printf -v ID "%02d" $(echo $LINE | cut -d" " -f1)
	IRG=$(echo $LINE | cut -d" " -f3)
	ORG=$(echo $LINE | cut -d" " -f4)
	OUT=GLIMPSE_imputed/${SPL}.chr${CHR}.${COV}x.${ID}.bcf
	static_bin/GLIMPSE_phase_static --input ${VCF} --reference ${REF} --map ${MAP} --input-region ${IRG} --output-region ${ORG} --output ${OUT}
	bcftools index -f ${OUT}
	
done < chunks.chr${CHR}.txt
```
## Step 4: ligate imputed chunks

```bash
#working directory
PDIR=PATH
CHR=20
# Sample ID
SPL=$1
# Coverage
COV=$2

mkdir -p ${PDIR}/step2_ligate/lists
mkdir -p ${PDIR}/step2_ligate/ligated

LST=${PDIR}/step2_ligate/lists/chr$CHR.${SPL}.${COV}x.list.txt

ls GLIMPSE_imputed/${SPL}.chr${CHR}.${COV}x.*.bcf > $LST

OUT=${PDIR}/GLIMPSE_ligate/ligated/chr$CHR.${SPL}.${COV}x.ligated.vcf.gz
OUL=${PDIR}/GLIMPSE_ligate/ligated/chr$CHR.${SPL}.${COV}x.ligated.log

static_bins/GLIMPSE_ligate_static --input $LST --output $OUT --log $OUL
bcftools index -f $OUT
```
## Step 5: GLIMPSE_concordance

Write script to generate list with input data for GLIMPSE_concordance (make_concordanceList.sh):

```bash
#!/bin/bash
#Sample ID
SPL=$1

COV=$2
CHR=20
DIR=concordance/lists

mkdir -p ${DIR}

LST=${DIR}/concordance.${SPL}.cov${COV}.lst

REF=ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.snpsOnly.noSingletons.vcf.gz
VAL=validation/chr${CHR}/${SPL}.trimmed.Q20.q30.1000G.mask.noRepeats.DP.qual.calls.bcf
IMP=GLIMPSE_ligate/ligated/chr$CHR.${SPL}.${COV}x.ligated.vcf.gz

echo "$CHR $REF $VAL $IMP" > $LST
```
Assess imputation accuracy:

```bash
#!/bin/bash

LST=concordance/concordance.${SPL}.cov${COV}.lst
#PATH + FILE PREFIX
OUT=${SPL}.cov${COV}x

mkdir -p $PDIR
static_bins/GLIMPSE_concordance_static --input $LST --minDP 8 --output $OUT --minPROB 0.9999 --bins 0.000 0.001 0.010 0.020 0.050 0.100 0.200 0.300 0.400 0.500 --af-tag AF
```