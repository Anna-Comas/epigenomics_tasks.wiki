## 5 — Distal regulatory activity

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
# Output: ENSG00000187642.9    982093    2093  ✅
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
