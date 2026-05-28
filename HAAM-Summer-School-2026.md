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

## Make list of chunk coordinates

## Chunk the reference panel

# Step2: Imputation
