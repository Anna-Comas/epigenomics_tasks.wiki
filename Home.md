# Epigenomics UVic — Tasks 3.2, 4 & 5 Report
**Author:** Anna Comas  
**GitHub:** [Anna-Comas](https://github.com/Anna-Comas)  
**Date:** March 2026  
**Reference:** [bborsari/epigenomics_uvic](https://github.com/bborsari/epigenomics_uvic)

---

## Task 3.2 — EN-TEx ChIP-seq downstream analyses

### Setup

```bash
git clone https://github.com/bborsari/epigenomics_uvic
cd epigenomics_uvic
docker run --platform linux/amd64 -v $PWD:/home/me/epigenomics_uvic -w /home/me/epigenomics_uvic -it epigenomics_uvic /bin/bash
cd ChIP-seq
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+binding"
```
**Result:** metadata.tsv with 598 lines.

---

### 1. Download peak calling and fold-change signal files

```bash
mkdir analyses
mkdir data/bigBed.files data/bigWig.files

grep -F H3K4me3 metadata.tsv | grep -F "bigBed_narrowPeak" | grep -F "pseudoreplicated_peaks" | grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
```
**Result:** ENCFF668DFB (sigmoid_colon), ENCFF502IJF (stomach)

```bash
cut -f1 analyses/bigBed.peaks.ids.txt | while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done

grep -F H3K4me3 metadata.tsv | grep -F "bigWig" | grep -F "fold_change_over_control" | grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' | sort -k2,2 -k1,1r | sort -k2,2 -u > analyses/bigWig.FC.ids.txt
```
**Result:** ENCFF886LUE (sigmoid_colon), ENCFF391KDD (stomach)

```bash
cut -f1 analyses/bigWig.FC.ids.txt | while read filename; do
  wget -P data/bigWig.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigWig"
done

for file_type in bigBed bigWig; do
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt
  cat data/"$file_type".files/md5sum.txt | while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp && mv tmp data/"$file_type".files/md5sum.txt
  awk '$2!=$3' data/"$file_type".files/md5sum.txt
done
```
**Result:** No output — all md5sums match

---

### 2. Aggregation plot

```bash
mkdir annotation
wget -P annotation "https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz"
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz

awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" | cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' | sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed
```
**Result:** 19,831 protein-coding genes.

```bash
echo -e "ENCFF268RWA\tsigmoid_colon\nENCFF918KPC\tstomach" > analyses/tsv.totalRNASeq.ids.txt
mkdir data/tsv.files
cut -f1 analyses/tsv.totalRNASeq.ids.txt | while read filename; do
  wget -P data/tsv.files "https://www.encodeproject.org/files/$filename/@@download/$filename.tsv"
done

cut -f1 analyses/tsv.totalRNASeq.ids.txt | while read filename; do 
  ../bin/selectRows.sh <(cut -f4 annotation/gencode.v24.protein.coding.gene.body.bed) <(cut -f1,6 data/tsv.files/"$filename".tsv) > tmp
  mv tmp data/tsv.files/"$filename".tsv
done

cat analyses/tsv.totalRNASeq.ids.txt | while read filename tissue; do
  sort -k2,2gr data/tsv.files/"$filename".tsv | head -1000 | cut -f1 > analyses/"$tissue".1000.most.expressed.genes.txt
done
cat analyses/tsv.totalRNASeq.ids.txt | while read filename tissue; do 
  sort -k2,2gr data/tsv.files/"$filename".tsv | tail -1000 | cut -f1 > analyses/"$tissue".1000.least.expressed.genes.txt
done

for tissue in stomach sigmoid_colon; do
  ../bin/selectRows.sh analyses/"$tissue".1000.least.expressed.genes.txt \
    <(awk 'BEGIN{FS=OFS="\t"}{print $4, $0}' annotation/gencode.v24.protein.coding.gene.body.bed) |\
  cut -f2- > annotation/"$tissue".1000.least.expressed.genes.bed
  ../bin/selectRows.sh analyses/"$tissue".1000.most.expressed.genes.txt \
    <(awk 'BEGIN{FS=OFS="\t"}{print $4, $0}' annotation/gencode.v24.protein.coding.gene.body.bed) |\
  cut -f2- > annotation/"$tissue".1000.most.expressed.genes.bed
done

mkdir -p analyses/aggregation.plot
for tissue in stomach sigmoid_colon; do
  if [ "$tissue" == "stomach" ]; then bw="ENCFF391KDD"; else bw="ENCFF886LUE"; fi
  bwtool aggregate 2000:2000 -starts -keep-bed annotation/"$tissue".1000.most.expressed.genes.bed data/bigWig.files/"$bw".bigWig analyses/aggregation.plot/"$tissue".1000.most.expressed.genes.aggregate.tsv
  bwtool aggregate 2000:2000 -starts -keep-bed annotation/"$tissue".1000.least.expressed.genes.bed data/bigWig.files/"$bw".bigWig analyses/aggregation.plot/"$tissue".1000.least.expressed.genes.aggregate.tsv
done

for tissue in stomach sigmoid_colon; do 
  Rscript ../bin/aggregation.plot.R \
    --most analyses/aggregation.plot/"$tissue".1000.most.expressed.genes.aggregate.tsv \
    --least analyses/aggregation.plot/"$tissue".1000.least.expressed.genes.aggregate.tsv \
    --tissue "$tissue" --output analyses/aggregation.plot/aggregation.plot."$tissue".pdf
done
```
**Result:** H3K4me3 signal enriched at TSS of highly expressed genes vs lowly expressed genes in both tissues.

---

### 3. Download H3K4me3 matrix

```bash
wget --no-check-certificate -P analyses "https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/H3K4me3.matrix.tsv"
```

---

### 4. Correlation between expression and H3K4me3

```bash
paste data/tsv.files/ENCFF268RWA.tsv <(cut -f2 data/tsv.files/ENCFF918KPC.tsv) |\
awk 'BEGIN{FS=OFS="\t"; print "sigmoid_colon\tstomach"}{print}' > analyses/expression.matrix.tsv

mkdir -p analyses/scatterplot.correlation
for tissue in sigmoid_colon stomach; do
  Rscript ../bin/scatterplot.correlation.R \
    --expression analyses/expression.matrix.tsv --mark analyses/H3K4me3.matrix.tsv \
    --tissue "$tissue" --output analyses/scatterplot.correlation/scatterplot.correlation."$tissue".pdf
done
```
**Result:** Scatterplots generated 

**Correlation values:**
| Tissue | Pearson | Spearman |
|--------|---------|----------|
| Sigmoid colon | 0.11 | 0.741 |
| Stomach | 0.12 | 0.670 |

The low Pearson but high Spearman correlation indicates a monotonic but non-linear relationship between expression and H3K4me3 signal — consistent with H3K4me3 being a good rank-order predictor of active gene expression.

---

### 5. Tissue-specific marking

```bash
mkdir -p data/bed.files
cut -f1 analyses/bigBed.peaks.ids.txt | while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done

wget --no-check-certificate -P annotation "https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed"

mkdir -p analyses/peaks.analysis
cut -f-2 analyses/bigBed.peaks.ids.txt | while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed \
    -b data/bed.files/"$filename".bed -u | cut -f7 | sort -u \
    > analyses/peaks.analysis/genes.with.peaks."$tissue".H3K4me3.txt
done
```
**Result:** Sigmoid colon: 15,032 genes | Stomach: 15,557 genes with H3K4me3 at promoters.

```bash
../bin/selectRows.sh analyses/peaks.analysis/genes.with.peaks.stomach.H3K4me3.txt \
  analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.H3K4me3.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.marked.both.tissues.H3K4me3.txt

../bin/discardRows.sh analyses/peaks.analysis/genes.with.peaks.stomach.H3K4me3.txt \
  analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.H3K4me3.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.with.sigmoid_colon.specific.peaks.H3K4me3.txt

../bin/discardRows.sh analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.H3K4me3.txt \
  analyses/peaks.analysis/genes.with.peaks.stomach.H3K4me3.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.with.stomach.specific.peaks.H3K4me3.txt

../bin/discardRows.sh \
  <(cat analyses/peaks.analysis/genes.marked.both.tissues.H3K4me3.txt \
    analyses/peaks.analysis/genes.with.stomach.specific.peaks.H3K4me3.txt \
    analyses/peaks.analysis/genes.with.sigmoid_colon.specific.peaks.H3K4me3.txt) \
  <(cut -f7 annotation/gencode.v24.protein.coding.gene.body.bed | cut -d "." -f1) \
  > analyses/peaks.analysis/genes.not.marked.H3K4me3.txt
```

**Result:**
| Gene set | Count |
|----------|-------|
| Marked in both tissues | 14,922 |
| Sigmoid colon-specific | 110 |
| Stomach-specific | 635 |
| Not marked | 4,164 |

```bash
R -e 'install.packages("reshape2", repos="http://cloud.r-project.org/")'
Rscript ../bin/boxplot.expression.R \
  --expression analyses/expression.matrix.tsv \
  --marked_both_tissues analyses/peaks.analysis/genes.marked.both.tissues.H3K4me3.txt \
  --stomach_specific analyses/peaks.analysis/genes.with.stomach.specific.peaks.H3K4me3.txt \
  --sigmoid_colon_specific analyses/peaks.analysis/genes.with.sigmoid_colon.specific.peaks.H3K4me3.txt \
  --not_marked analyses/peaks.analysis/genes.not.marked.H3K4me3.txt \
  --output analyses/peaks.analysis/boxplot.expression.pdf
```
**Result:** Genes marked in both tissues show highest expression; not-marked genes show lowest.

---

### 6. Genes with H3K4me3 and POLR2A peaks

```bash
grep -F POLR2A-human metadata.tsv | grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_IDR_thresholded_peaks" | grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' | sort -k2,2 -k1,1r |\
sort -k2,2 -u >> analyses/bigBed.peaks.ids.txt
```
**Result:** ENCFF477DXO (sigmoid_colon), ENCFF979WAV (stomach)

```bash
awk '$3=="POLR2A-human"{print $1}' analyses/bigBed.peaks.ids.txt | while read filename; do 
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done

grep -F POLR2A analyses/bigBed.peaks.ids.txt | cut -f-2 | while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed \
    -b data/bed.files/"$filename".bed -u | cut -f7 | sort -u \
    > analyses/peaks.analysis/genes.with.peaks."$tissue".POLR2A.txt
done

Rscript ../bin/VennDiagram.4groups.R \
  --setA analyses/peaks.analysis/genes.with.peaks.stomach.H3K4me3.txt \
  --setB analyses/peaks.analysis/genes.with.peaks.stomach.POLR2A.txt \
  --setC analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.H3K4me3.txt \
  --setD analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.POLR2A.txt \
  --output analyses/peaks.analysis/Venn.Diagram.H3K4me3.POLR2A.png
```

**Result:**
| Tissue | Genes with POLR2A peaks | Genes with both H3K4me3 and POLR2A | % of total protein-coding genes |
|--------|------------------------|-------------------------------------|----------------------------------|
| Stomach | 6,339 | 6,334 | 31.9% |
| Sigmoid colon | 9,238 | 9,120 | 46.0% |

The large overlap between H3K4me3 and POLR2A peaks is consistent with their co-occurrence at actively transcribed promoters. Venn diagram generated.

---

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

---

## Task 5 — Distal regulatory activity

### 5.1 Folder setup

```bash
mkdir -p /home/me/epigenomics_uvic/regulatory_elements
cd /home/me/epigenomics_uvic/regulatory_elements
```

### 5.2 Candidate distal regulatory elements

```bash
wget -q -O metadata.tsv "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_title=Histone+ChIP-seq&target.label=H3K27ac&target.label=H3K4me1"
```

**Selected files:** ENCFF977LBD (stomach H3K27ac), ENCFF844XRN (stomach H3K4me1), ENCFF872UHN (sigmoid colon H3K27ac), ENCFF724ZOF (sigmoid colon H3K4me1)

```bash
mkdir -p data/bigBed.files data/bed.files
for file in ENCFF977LBD ENCFF844XRN ENCFF872UHN ENCFF724ZOF; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$file/@@download/$file.bigBed"
  bigBedToBed data/bigBed.files/"$file".bigBed data/bed.files/"$file".bed
done

bedtools intersect -a /home/me/epigenomics_uvic/ATAC-seq/analyses/peaks.analysis/stomach.peaks.outside.gene.body.bed \
  -b data/bed.files/ENCFF977LBD.bed -u | bedtools intersect -a stdin -b data/bed.files/ENCFF844XRN.bed -u \
  > data/bed.files/stomach.distal.regulatory.elements.bed

bedtools intersect -a /home/me/epigenomics_uvic/ATAC-seq/analyses/peaks.analysis/sigmoid_colon.peaks.outside.gene.body.bed \
  -b data/bed.files/ENCFF872UHN.bed -u | bedtools intersect -a stdin -b data/bed.files/ENCFF724ZOF.bed -u \
  > data/bed.files/sigmoid_colon.distal.regulatory.elements.bed
```
**Result:** Stomach: **8,022** | Sigmoid colon: **14,215** candidate distal regulatory elements.

### 5.3 Regulatory elements on chromosome 1

```bash
awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4, $2}' data/bed.files/stomach.distal.regulatory.elements.bed > stomach.regulatory.elements.starts.tsv
awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4, $2}' data/bed.files/sigmoid_colon.distal.regulatory.elements.bed > sigmoid_colon.regulatory.elements.starts.tsv
```
**Result:** Stomach: **987** | Sigmoid colon: **1,521** regulatory elements on chr1.

### 5.4 Gene starts on chromosome 1

```bash
awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' \
  /home/me/epigenomics_uvic/ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed > gene.starts.tsv
```
**Result:** **2,047** protein-coding genes on chr1.

### 5.5 Python script to compute distances

Completed `get.distance.py` (Python 3 compatible, missing logic added):

```python
#!/usr/bin/env python
import sys
from optparse import OptionParser

parser = OptionParser()
parser.add_option("-i", "--input", dest="input")
parser.add_option("-s", "--start", dest="start")
options, args = parser.parse_args()

open_input = open(options.input)
enhancer_start = int(options.start)

x = 1000000
selectedGene = ""
selectedGeneStart = 0

for line in open_input.readlines():
    gene, y = line.strip().split('\t')
    position = int(y)
    distance = abs(position - enhancer_start)
    if distance < x:
        x = distance
        selectedGene = gene
        selectedGeneStart = position

print("\t".join([selectedGene, str(selectedGeneStart), str(x)]))
```

```bash
python /home/me/epigenomics_uvic/bin/get.distance.py --input gene.starts.tsv --start 980000
# Output: ENSG00000187642.9    982093    2093  
```

### 5.6 Distance to closest gene

```bash
cat stomach.regulatory.elements.starts.tsv | while read element start; do
  python /home/me/epigenomics_uvic/bin/get.distance.py --input gene.starts.tsv --start "$start"
done > stomach.regulatoryElements.genes.distances.tsv

cat sigmoid_colon.regulatory.elements.starts.tsv | while read element start; do
  python /home/me/epigenomics_uvic/bin/get.distance.py --input gene.starts.tsv --start "$start"
done > sigmoid_colon.regulatoryElements.genes.distances.tsv
```

### 5.7 Mean and median distances

```bash
Rscript -e '
stomach <- read.table("stomach.regulatoryElements.genes.distances.tsv", header=FALSE, sep="\t")
sigmoid_colon <- read.table("sigmoid_colon.regulatoryElements.genes.distances.tsv", header=FALSE, sep="\t")
cat("Stomach - Mean:", mean(stomach$V3), "Median:", median(stomach$V3), "\n")
cat("Sigmoid colon - Mean:", mean(sigmoid_colon$V3), "Median:", median(sigmoid_colon$V3), "\n")
'
```

**Result:**

| Tissue | Mean distance (bp) | Median distance (bp) |
|--------|-------------------|---------------------|
| Stomach | 45,227 | 27,735 |
| Sigmoid colon | 73,636 | 35,802 |

Both tissues show distal regulatory elements located tens of kilobases from the nearest gene TSS, consistent with enhancer biology. The median is more robust given the skewed distance distribution.

---
*Epigenomics UVic practical course — March 2026*
