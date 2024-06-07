### Step1: chunking

```bash
CHR=20
BIN=${PATH}/GLIMPSE2/bin/GLIMPSE2_chunk_static
REF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz
OUT=${PATH}/imputation_chunks/chunks.chr${CHR}.txt
MAP=${PATH}/GMAP_shapeit4/chr${CHR}.b37.gmap.gz

mkdir -p ${PATH}/imputation_chunks
#make chunk file
${BIN} --input $REF --region ${CHR} --sequential --output ${OUT} --map ${MAP}
```

### Step2: binary reference panel

```bash
CHR=20
BIN=${PATH}/GLIMPSE2/bin/GLIMPSE2_split_reference_static
REF=${PATH}/ALL.chr${CHR}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.snpsOnly.noSingletons.vcf.gz
MAP=${PATH}/GMAP_shapeit4/chr${CHR}.b37.gmap.gz
OUT=${PATH}/imputation_panel/1000GP_nygc_umich_chr${CHR}_snps_only_genotypes
CHUNK=${PATH}/imputation_chunks/chunks.chr${CHR}.txt

mkdir -p ${PATH}/imputation_panel

while IFS="" read -r LINE || [ -n "$LINE" ];do
	printf -v ID "%02d" $(echo $LINE | cut -d" " -f1)
	IRG=$(echo $LINE | cut -d" " -f3)
	ORG=$(echo $LINE | cut -d" " -f4)

	${BIN} --reference ${REF} --map ${MAP} --input-region ${IRG} --output-region ${ORG} --output ${OUT}
done < ${CHUNK}
```