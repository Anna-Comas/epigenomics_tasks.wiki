## Task 4 — EN-TEx ATAC-seq downstream analyses

### 4.1 Folder setup

```bash
cd /home/me/epigenomics_uvic/ATAC-seq
mkdir -p data/bigBed.files data/bed.files analyses/peaks.analysis
```

### 4.2 Download ATAC-seq peaks from ENCODE

```bash
wget -q -O data/metadata.tsv "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_title=ATAC-seq"

grep "bigBed" data/metadata.tsv | grep "pseudoreplicated" | cut -f1,2,5,6,11
```
**Result:** ENCFF762IFP (stomach), ENCFF287UHP (sigmoid colon)

```bash
wget -P data/bigBed.files "https://www.encodeproject.org/files/ENCFF762IFP/@@download/ENCFF762IFP.bigBed"
wget -P data/bigBed.files "https://www.encodeproject.org/files/ENCFF287UHP/@@download/ENCFF287UHP.bigBed"
```

**md5sums match :** ENCFF762IFP: f6a97407b6ba4697108e74451fb3eaf4 | ENCFF287UHP: 46f2ae76779da5be7de09b63d5c2ceb9

### 4.3 Intersection analyses

```bash
bigBedToBed data/bigBed.files/ENCFF762IFP.bigBed data/bed.files/ENCFF762IFP.bed
bigBedToBed data/bigBed.files/ENCFF287UHP.bigBed data/bed.files/ENCFF287UHP.bed
```
**Peaks:** Stomach: 103,609 | Sigmoid colon: 110,999

```bash
mkdir -p annotation
wget --no-check-certificate -P annotation "https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed"
wget -P annotation "https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz"
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz
awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" | cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' | sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed

for tissue in stomach sigmoid_colon; do
  if [ "$tissue" == "stomach" ]; then filename="ENCFF762IFP"; else filename="ENCFF287UHP"; fi
  bedtools intersect -a data/bed.files/"$filename".bed \
    -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u | wc -l
done
```
**Peaks intersecting promoters:** Stomach: **44,749** | Sigmoid colon: **47,871**

```bash
for tissue in stomach sigmoid_colon; do
  if [ "$tissue" == "stomach" ]; then filename="ENCFF762IFP"; else filename="ENCFF287UHP"; fi
  bedtools intersect -a data/bed.files/"$filename".bed \
    -b annotation/gencode.v24.protein.coding.gene.body.bed -v | wc -l
done
```
**Peaks outside gene body:** Stomach: **34,537** | Sigmoid colon: **37,035**