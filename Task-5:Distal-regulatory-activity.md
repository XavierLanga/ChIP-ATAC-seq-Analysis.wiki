# **Task 5:Distal regulatory activity**

***

## **Task 1: Create Directory Structure**

Create a folder called *regulatory_elements* inside *epigenomics_uvic*. This folder will store all subsequent results.

```bash
mkdir -p ~/epigenomics_uvic/regulatory_elements/{analyses,data/{bigBed_files,bed_files},results}
cd ~/epigenomics_uvic/regulatory_elements || exit 1
```

## **Task 2: Identify Distal Regulatory Regions**

Download the metadata from *ENCODE* (Histone ChIP-seq data) for stomach and sigmoid colon. Distal regulatory regions are defined as open regions (from ATAC-seq peaks outside gene coordinates) that overlap peaks for both H3K27ac and H3K4me1—histone marks typically associated with enhancers.

```bash
wget -O metadata.tsv "https://www.encodeproject.org/metadata/?type=Experiment&assay_title=Histone+ChIP-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&status=released&files.file_type=bigBed+narrowPeak"
```
Filter the metadata for *bigBed narrowPeak* files from the GRCh38 assembly, and extract the file accession, tissue (column 11), and a third relevant field (column 23):

```bash
grep "bigBed narrowPeak" metadata.tsv | grep "GRCh38" |
awk 'BEGIN{FS=OFS="\t"}{print $1,$11,$23}' | sort -k2,2 -k3,3 -u > analyses/bigBed_peaks_ids_H3K27ac_H3K4me1.txt
ls -lh metadata.tsv
head -n 10 metadata.tsv
```

### **Download and Convert bigBed Files**

Download the candidate regulatory peaks and convert them from bigBed to BED format:

```bash
mkdir -p data/bigBed_files
cut -f1 analyses/bigBed_peaks_ids_H3K27ac_H3K4me1.txt | while read file; do
    wget -P data/bigBed_files "https://www.encodeproject.org/files/$file/@@download/$file.bigBed"
done
```
```bash
mkdir -p data/bed_files
for file in data/bigBed_files/*.bigBed; do
    bigBedToBed "$file" data/bed_files/"$(basename "$file" .bigBed).bed"
done
```

Verify the downloaded and converted files:

```bash
ls -lh data/bigBed_files/ | head -n 10
ls -lh data/bed_files/ | head -n 10
```

### **Subtract Gene Coordinates and Identify Regulatory Elements**

Subtract gene coordinates (using your previously generated ATAC-seq non-gene peaks) so that only peaks outside gene bodies are retained:

```bash
for tissue in stomach sigmoid_colon; do
    bedtools subtract -a ~/ATAC-seq/analyses/peaks.analysis/peaks."$tissue".bed \
                      -b ~/ATAC-seq/annotation/gene_body_coordinates_filtered.bed \
                      > ~/ATAC-seq/analyses/peaks.analysis/peaks."$tissue".non_gene.bed
done
```
Next, intersect these non-gene peaks with the H3K27ac and H3K4me1 peaks:

```bash
for tissue in stomach sigmoid_colon; do
    bedtools intersect -a ~/ATAC-seq/analyses/peaks.analysis/peaks."$tissue".non_gene.bed \
                       -b data/bed_files/ENCFF612PJZ.bed -u |
    bedtools intersect -a - -b data/bed_files/ENCFF465AFR.bed -u > results/"$tissue"_distal_regulatory_elements.bed
done
```
Count the candidate distal regulatory elements:

```bash
wc -l results/stomach_distal_regulatory_elements.bed
wc -l results/sigmoid_colon_distal_regulatory_elements.bed
```
*Output*:

- 15,792 candidate distal regulatory elements for stomach
- 14,859 candidate distal regulatory elements for sigmoid colon
Each line corresponds to one candidate region that overlaps both H3K27ac and H3K4me1 peaks.

## **Task 3: Extract Chromosome 1 Regulatory Elements**

Focus on regulatory elements on chromosome 1. Use *awk* to filter and extract the region name (field 4) and the start coordinate (field 2):

```bash
awk '$1 == "chr1" {print $4, $2}' results/stomach_distal_regulatory_elements.bed > results/stomach_regulatory.elements.starts.tsv
awk '$1 == "chr1" {print $4, $2}' results/sigmoid_colon_distal_regulatory_elements.bed > results/sigmoid_colon_regulatory.elements.starts.tsv
cat results/stomach_regulatory.elements.starts.tsv results/sigmoid_colon_regulatory.elements.starts.tsv > regulatory.elements.starts.tsv
head regulatory.elements.starts.tsv
```
This will generate a file containing the regulatory regions on chromosome 1 and their corresponding start coordinates.

## **Task 4: Focus on Protein-Coding Genes on Chromosome 1**

Parse your gene body coordinates file (filtered for chromosome 1) to obtain gene names and start coordinates. For plus-strand genes, the start is column 2; for minus-strand genes, the start is column 3:

```bash
awk 'BEGIN{FS=OFS="\t"} $1 == "chr1" {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ~/ATAC-seq/annotation/gene_body_coordinates_filtered.bed > results/gene.starts.tsv
ls results/gene.starts.tsv
head results/gene.starts.tsv
```
This will generate a file gene.starts.tsv containing the names and start coordinates of the protein-coding genes located on chromosome 1.

## **Task 5: Distance Calculation Script**
A Python script *get.distance.py* will calculate the distance between a regulatory element and the closest gene. It takes two arguments:

--input: the gene starts file (results/gene.starts.tsv)
--start: the 5′ coordinate of a regulatory element

Create the script:

```bash
mkdir -p ~/epigenomics_uvic/bin
nano ~/epigenomics_uvic/bin/get.distance.py
```
Paste the following script:

```bash
#!/usr/bin/env python3

import sys
from optparse import OptionParser

# Parse command-line options
parser = OptionParser()
parser.add_option("-i", "--input", dest="input", help="Input file containing gene start positions")
parser.add_option("-s", "--start", dest="start", help="Start coordinate of the regulatory element")
options, args = parser.parse_args()

# Check if the necessary input file and start position are provided
if not options.input or not options.start:
    print("Error: Missing required arguments. Please provide both --input and --start.")
    sys.exit(1)

# Open the input file containing gene start positions
try:
    open_input = open(options.input)
except FileNotFoundError:
    print(f"Error: The file {options.input} was not found.")
    sys.exit(1)

# Convert the enhancer start position to integer
enhancer_start = int(options.start)

# Initialize variables
x = 1000000  # Set maximum distance to 1 Mb (1000000 base pairs)
selectedGene = ""
selectedGeneStart = 0

# Loop through each line in the input file and compute the distance to the enhancer
for line in open_input:
    gene, pos = line.strip().split('\t')  # Split the line into gene name and start position
    position = int(pos)  # Convert gene start position to integer
    distance = abs(position - enhancer_start)  # Calculate absolute distance

    # Update closest gene if this distance is smaller
    if distance < x:
        x = distance
        selectedGene = gene
        selectedGeneStart = position

# Print the closest gene, its start position, and the distance
print("\t".join([selectedGene, str(selectedGeneStart), str(x)]))
```
Make the script executable:

```bash
chmod +x ~/epigenomics_uvic/bin/get.distance.py
```
Test the script:

```bash
python ~/epigenomics_uvic/bin/get.distance.py --input results/gene.starts.tsv --start 980000
```
*Expected output:*
_ENSG00000187642.9       982093  2093_

## **Task 6: Calculate Distances for All Regulatory Elements**
For each regulatory element in *regulatory.elements.starts.tsv*, calculate the closest gene and the distance using the Python script:

```bash
cat regulatory.elements.starts.tsv | while read element start; do
    python ~/epigenomics_uvic/bin/get.distance.py --input results/gene.starts.tsv --start "$start"
done > regulatoryElements.genes.distances.tsv
sort -u regulatoryElements.genes.distances.tsv > regulatoryElements.genes.distances.unique.tsv
```
```bash
head regulatoryElements.genes.distances.tsv
```
This generates a file where each line contains the closest gene, its start coordinate, and the distance from the regulatory element. 

*Expected output:*
```bash
ENSG00000187634.10      924879  107546
ENSG00000187634.10      924879  107546
ENSG00000187634.10      924879  107546
ENSG00000187634.10      924879  97925
ENSG00000187634.10      924879  97925
ENSG00000187634.10      924879  97925
ENSG00000187634.10      924879  97925
ENSG00000187583.10      966496  415
ENSG00000187583.10      966496  415
ENSG00000188290.10      1000172 0
```

## **Task 7: Compute Mean and Median of Distances in R**
Read the distances file into R, rename the columns, and compute the mean and median distances:

```R
# Read the file
data <- read.table("regulatoryElements.genes.distances.tsv", header = FALSE, sep = "\t")

# Rename columns
colnames(data) <- c("Gene", "GeneStart", "Distance")

# Compute statistics
mean_distance <- mean(data$Distance)
median_distance <- median(data$Distance)

# Print results
cat("Mean distance:", mean_distance, "\n")
cat("Median distance:", median_distance, "\n")
```
*Expected output:*
* Mean distance: 22935.87
* Median distance: 867
---

## **Conclusion**
The refined pipeline provides a comprehensive analysis of distal regulatory elements and their relationship to protein-coding genes on chromosome 1. By integrating histone mark data (H3K27ac and H3K4me1) with ATAC-seq peaks, subtracting gene coordinates, and calculating the nearest gene distances, we gain insights into the regulatory architecture in these tissues. The final statistical summary (mean and median distances) further informs our understanding of enhancer–gene proximities.