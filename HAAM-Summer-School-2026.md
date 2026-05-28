The following tutorial was devised for a class on imputation of ancient genomes for the [HAAM](https://haam-community.github.io) Summer School. The content covered here does not substantially differ from the other pages in this wiki. 

In this session, we start directly from the genotype likelihoods generated for downsampled bam files with coverages 0.1x, 0.25x, 0.5x, 1.0x. Please consult [2. Downsample high‐coverage ancient genomes](https://github.com/bsmota/aDNA_imputation/wiki/2.-Downsample-high%E2%80%90coverage-ancient-genomes) to access the code used to downsample genomes, and consult Step1 from [4.1.-Imputation-with-GLIMPSE1](https://github.com/bsmota/aDNA_imputation/wiki/4.1.-Imputation-with-GLIMPSE1) for code to generate genotype likelihoods from downsampled bam files.

Here, we are going to impute using GLIMPSE2. For GLIMPSE2 imputation, we have the following steps:
1. Reference panel preparation (GLIMPSE2_chunk & GLIMPSE2_split_reference)
2. Imputation (GLIMPSE2_phase) and ligation (GLIMPSE2_ligate)

# Step0: Familiarizing yourself with the data
Open the provided files for this class using bcftools. Throughout this class (and your own research) always open the input and generated output files and inspect their content.
```bash
# Genotype likelihoods path
GLS=/vol/volume/imputation/gls

# Reference panel path
REF=/vol/volume/imputation/1000Genomes
```
How many individual samples' genomes are represented in the genotype likelihoods file? How many reference genomes will we use for imputation? How many SNPs will we impute?
# Step1: Reference panel preparation

## Making a list of chunk coordinates & splitting reference panel into chunks

```bash
#!/bin/bash

###----------Params----------
CHR=20
DIR=/vol/volume/imputation

# make a project path where you will save your files
PDIR=yourPath

### Input files
REF=${DIR}/1000Genomes/1000GP_nygc_umich_chr${CHR}_snps_only_genotypes.vcf.gz
MAP=${DIR}/genetic_map/chr${CHR}.b37.gmap.gz

### Output files
CHUNK=${PDIR}/imputation_chunks/chunks.chr${CHR}.txt
OUT=${PDIR}/imputation_chunks/kg_imputation

mkdir -p ${PDIR}/imputation_chunks/

# make chunk file
GLIMPSE2_chunk --input $REF --region ${CHR} --sequential --output ${CHUNK} --map ${MAP}

# split reference panel file into chunks with coordinates generated in previous command

while IFS="" read -r LINE || [ -n "$LINE" ]; do
    printf -v ID "%02d" $(echo $LINE | cut -d" " -f1)
    IRG=$(echo $LINE | cut -d" " -f3)
    ORG=$(echo $LINE | cut -d" " -f4)

    GLIMPSE2_split_reference \
        --reference ${REF} \
        --map ${MAP} \
        --input-region ${IRG} \
        --output-region ${ORG} \
        --output ${OUT}
done < ${CHUNK}
```

# Step2: Imputation
