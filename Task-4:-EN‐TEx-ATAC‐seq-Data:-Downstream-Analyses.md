# Task 4: EN-TEx ATAC-seq Data: Downstream Analyses

***

## Description:

This document provides the command-line steps used to:

Set up the environment and directories.
Retrieve and verify metadata for ATAC-seq peaks.
Download and process bigBed files.
Verify MD5 sums.
Generate annotation files (promoter regions and gene body coordinates).
Perform intersection analysis using BEDTools.
Interpret the results of the intersection analysis.

## Move to Folder ATAC-seq and Organize Files

* Move to the ATAC-seq directory and create folders to store bigBed data files and peak analyses. Ensure that files are structured consistently with the ChIP-seq workflow.

`cd ~
mkdir -p ATAC-seq/{bigBed_files,peaks_analysis,bed_files,annotations,analyses/peaks.analysis}
cd ATAC-seq`

## Retrieve ATAC-seq Peaks Metadata for Stomach and Sigmoid Colon

### Download and Filter the Metadata File

Download and filter the metadata file to extract ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, GRCh38) for stomach and sigmoid colon for the same donor.

`wget -O metadata.tsv "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+accessibility&type=Experiment&files.file_type=bigBed+narrowPeak"`