# Task 4: EN-TEx ATAC-seq Data: Downstream Analyses

***
This pipeline processes ATAC-seq data by organizing files, retrieving *metadata*, downloading and converting *bigBed files*, verifying file integrity with MD5 sums, generating annotation files, and performing intersection analyses with *BEDTools*.

## 1. Move to Folder ATAC-seq and Organize Files

Move to the ATAC-seq directory and create folders to store *bigBed data files* and peak analyses. Ensure that the directory structure is consistent with the ChIP-seq workflow for reproducibility.

```bash
cd ~
mkdir -p ATAC-seq/{bigBed_files,peaks_analysis,bed_files,annotations,analyses/peaks.analysis}
cd ATAC-seq
```
## 2. Retrieve ATAC-seq Peaks Metadata for Stomach and Sigmoid Colon

### Download and Filter the Metadata File

Download and merge metadata files for stomach and sigmoid colon experiments. These files contain ATAC-seq peaks (bigBed narrowPeak, pseudoreplicated peaks, GRCh38) for the same donor.

```bash
wget -O metadata_sigmoid.tsv "https://www.encodeproject.org/metadata/?searchTerm=sigmoid+colon&type=Experiment&assay_title=ATAC-seq&files.file_type=bigBed+narrowPeak"
wget -O metadata_stomach.tsv "https://www.encodeproject.org/metadata/?searchTerm=stomach&type=Experiment&assay_title=ATAC-seq&files.file_type=bigBed+narrowPeak"
cat metadata_sigmoid.tsv metadata_stomach.tsv > metadata.tsv
head -n 5 metadata.tsv
```
### Extract Relevant Data
Filter the metadata for rows containing “bigBed narrowPeak”, “pseudoreplicated peaks”, and “GRCh38”. Then, extract the file accession (field 1) and tissue name (field 11).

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
Download the bigBed files only if they are not already present to avoid duplicate downloads.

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
Convert the downloaded *bigBed files* to BED format using the UCSC tool *bigBedToBed*.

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
First, examine the header of the metadata file to confirm column assignments.

```bash
head -n 1 metadata.tsv | awk -F'\t' '{for(i=1;i<=NF;i++) print i, $i}'
```
Extract the MD5 sums (column 46) from the metadata (excluding the header), and then generate MD5 sums for the downloaded files. Finally, compare the two sets.

```bash
awk 'BEGIN {FS="\t"; OFS="\t"} ($1!="File accession") {print $1, $46}' metadata.tsv > peaks_analysis/md5sum_reference.txt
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
Download the *GENCODE GTF file* and decompress it.

```bash
wget -P annotations "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_24/gencode.v24.primary_assembly.annotation.gtf.gz"
gunzip annotations/gencode.v24.primary_assembly.annotation.gtf.gz
```

### Create Promoter Regions (±2000 bp around TSS)
Extract protein-coding genes and define promoter regions as ±2000 bp around the transcription start site. For minus-strand genes, use the gene end as the TSS.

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
Generate gene body coordinates for protein-coding genes using a 0-based start coordinate for BED format.

```bash
awk '$3=="gene"' annotations/gencode.v24.primary_assembly.annotation.gtf | \
grep -F "protein_coding" | \
awk 'BEGIN {FS="\t"; OFS="\t"} { print $1, $4-1, $5, $10, 0, $7 }' | \
sed 's/\"//g' | awk 'BEGIN {FS="\t"; OFS="\t"} $1 ~ /^chr[0-9XY]+$/ {print $0}' \
> annotations/gene_body_coordinates.bed
```
### Verify the generated files:
```bash
ls -lh annotations/promoter_regions.bed
ls -lh annotations/gene_body_coordinates.bed
head -n 5 annotations/promoter_regions.bed
head -n 5 annotations/gene_body_coordinates.bed
```

### Intersection Analysis with BEDTools
Create the analysis folder and then perform intersection analysis.

```bash
mkdir -p analyses/peaks.analysis
```
For each file accession and its corresponding tissue (from peaks_analysis/bigBed.peaks.ids.txt), count the number of ATAC-seq peaks overlapping promoter regions and those that do not overlap gene bodies.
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
Verify the results:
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

The analysis reveals that a substantial number of ATAC-seq peaks overlap promoter regions (13,609 in sigmoid colon and 13,779 in stomach), suggesting that these regions are actively involved in transcription initiation. In addition, a significant subset of peaks is located outside gene bodies (4,297 in sigmoid colon and 4,036 in stomach), which is indicative of potential distal regulatory elements (e.g., enhancers) in intergenic or intronic regions.




