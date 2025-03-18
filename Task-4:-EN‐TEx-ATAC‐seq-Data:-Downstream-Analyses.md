# Task 4: EN-TEx ATAC-seq Data: Downstream Analyses

***

## Description:

This document provides the command-line steps used to:

1. Set up the environment and directories.
2. Retrieve and verify metadata for ATAC-seq peaks.
3. Download and process bigBed files.
4. Verify MD5 sums.
5. Generate annotation files (promoter regions and gene body coordinates).
6. Perform intersection analysis using BEDTools.
7. Interpret the results of the intersection analysis.

## 1. Move to Folder ATAC-seq and Organize Files

* Move to the ATAC-seq directory and create folders to store bigBed data files and peak analyses. Ensure that files are structured consistently with the ChIP-seq workflow.

```bash
cd ~
mkdir -p ATAC-seq/{bigBed_files,peaks_analysis,bed_files,annotations,analyses/peaks.analysis}
cd ATAC-seq
```

## 2. Retrieve ATAC-seq Peaks Metadata for Stomach and Sigmoid Colon

### Download and Filter the Metadata File

* Download and filter the metadata file to extract ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, GRCh38) for stomach and sigmoid colon for the same donor.

```bash
wget -O metadata_sigmoid.tsv "https://www.encodeproject.org/metadata/?searchTerm=sigmoid+colon&type=Experiment&assay_title=ATAC-seq&files.file_type=bigBed+narrowPeak"
wget -O metadata_stomach.tsv "https://www.encodeproject.org/metadata/?searchTerm=stomach&type=Experiment&assay_title=ATAC-seq&files.file_type=bigBed+narrowPeak"
cat metadata_sigmoid.tsv metadata_stomach.tsv > metadata.tsv
head -n 5 metadata.tsv
```
### Extract Relevant Data

```bash
grep -F "bigBed narrowPeak" metadata.tsv | \
grep -F "pseudoreplicated peaks" | \
grep -F "GRCh38" | \
awk 'BEGIN {FS="\t"; OFS="\t"} {print $1, $11}' | sort -k2,2 -u > peaks_analysis/bigBed.peaks.ids.txt
```

### Verify Extracted Information

```bash
head -n 5 peaks_analysis/bigBed.peaks.ids.txt
```

### Download bigBed Files

```bash
cut -f1 peaks_analysis/bigBed.peaks.ids.txt | while read filename; do
    if [ ! -f "bigBed_files/${filename}.bigBed" ]; then
        wget -P bigBed_files "https://www.encodeproject.org/files/${filename}/@@download/${filename}.bigBed"
    fi
done
```
```bash
ls -lh bigBed_files
```
### Convert bigBed to BED Format

```bash
cut -f1 peaks_analysis/bigBed.peaks.ids.txt | while read filename; do
    bigBedToBed bigBed_files/"$filename".bigBed bed_files/"$filename".bed
done
```

### Verify Conversion

```bash
ls -lh bed_files
head -n 5 bed_files/ENCFF287UHP.bed
head -n 5 bed_files/ENCFF762IFP.bed
```

### Verify MD5 Sums

```bash
head -n 1 metadata.tsv | awk -F'\t' '{for(i=1;i<=NF;i++) print i, $i}'
```

```bash
awk 'BEGIN {FS="\t"; OFS="\t"} ($1!="File accession") {print $1, $116}' metadata.tsv > peaks_analysis/md5sum_reference.txt
head -n 5 peaks_analysis/md5sum_reference.txt
```

```bash
md5sum bigBed_files/*.bigBed > peaks_analysis/md5sum_downloaded.txt
awk '{print $2, $1}' peaks_analysis/md5sum_downloaded.txt > peaks_analysis/md5sum_downloaded_fixed.txt
sed 's|bigBed_files/||; s|\.bigBed||' peaks_analysis/md5sum_downloaded_fixed.txt > peaks_analysis/md5sum_downloaded_keys.txt
join <(sort peaks_analysis/md5sum_reference.txt) <(sort peaks_analysis/md5sum_downloaded_keys.txt) > peaks_analysis/md5sum_comparison_results.txt
```

### Check if the MD5 Sums Match

```bash
head -n 5 peaks_analysis/md5sum_comparison_results.txt
```

## 3. Intersection Analysis Using BEDTools

### Generate Annotation Files. Download and Process GTF File

```bash
wget -P annotations "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_24/gencode.v24.primary_assembly.annotation.gtf.gz"
gunzip annotations/gencode.v24.primary_assembly.annotation.gtf.gz
```

### Create Promoter Regions (±2000 bp around TSS)

```bash
awk '$3=="gene"' annotations/gencode.v24.primary_assembly.annotation.gtf | \
grep -F "protein_coding" | \
awk 'BEGIN {FS="\t"; OFS="\t"} {
    if ($7=="+") { start = $4 - 2000; end = $4 + 2000 }
    else if ($7=="-") { start = $5 - 2000; end = $5 + 2000 } # Fix minus strand logic
    else { start = $4 - 2000; end = $4 + 2000 }
    if (start < 0) { start = 0 }  # Ensure no negative start positions
    print $1, start, end, $10, 0, $7
}' | sed 's/\"//g' | awk 'BEGIN {FS="\t"; OFS="\t"} $1 ~ /^chr[0-9XY]+$/ {print $0}' > annotations/promoter_regions.bed
```

### Create Gene Body Coordinates

```bash
awk '$3=="gene"' annotations/gencode.v24.primary_assembly.annotation.gtf | \
grep -F "protein_coding" | \
awk 'BEGIN {FS="\t"; OFS="\t"} { print $1, $4-1, $5, $10, 0, $7 }' | \
sed 's/\"//g' | awk 'BEGIN {FS="\t"; OFS="\t"} $1 ~ /^chr[0-9XY]+$/ {print $0}' \
> annotations/gene_body_coordinates.bed
```

```bash
ls -lh annotations/promoter_regions.bed
ls -lh annotations/gene_body_coordinates.bed
head -n 5 annotations/promoter_regions.bed
head -n 5 annotations/gene_body_coordinates.bed
```

### Intersection Analysis with BEDTools

```bash
mkdir -p analyses/peaks.analysis
```

```bash
while read accession tissue; do
    tissue_file=$(echo "$tissue" | tr ' ' '_')
    echo "Processing $accession ($tissue)..."

    # Count intersections with promoter regions
    bedtools intersect -a annotations/promoter_regions.bed \
                       -b bed_files/"$accession".bed -u | wc -l \
        > analyses/peaks.analysis/"${tissue_file}"_promoter_intersections.txt

    # Count peaks that do NOT overlap gene body coordinates
    bedtools intersect -v -a annotations/gene_body_coordinates.bed \
                       -b bed_files/"$accession".bed | wc -l \
        > analyses/peaks.analysis/"${tissue_file}"_non_gene.txt
done < peaks_analysis/bigBed.peaks.ids.txt
```

```bash
head -n 5 analyses/peaks.analysis/sigmoid_colon_promoter_intersections.txt
```
Result: 13609 peaks in promoter regions

```bash
head -n 5 analyses/peaks.analysis/sigmoid_colon_non_gene.txt
```
Result: 4297 peaks outside gene bodies

```bash
head -n 5 analyses/peaks.analysis/stomach_promoter_intersections.txt
```
Result: 13779 peaks in promoter regions

```bash
head -n 5 analyses/peaks.analysis/stomach_non_gene.txt
```
Result: 4036 peaks outside gene bodies

### INTERPRETATION

The task describes a series of steps for performing downstream analysis on ATAC-seq data, with a focus on the intersection of ATAC-seq peaks with promoter and gene body regions. The results indicate that a significant number of peaks overlap with promoter regions, with 13,609 peaks in the sigmoid colon and 13,779 peaks in the stomach, suggesting active regulatory regions in proximity to transcription start sites. Additionally, a portion of peaks is located outside gene bodies (4,297 for sigmoid colon and 4,036 for stomach), indicating the presence of regulatory elements in intergenic or intronic regions. These findings highlight the involvement of both proximal and distal regulatory elements in gene regulation across these tissues.




