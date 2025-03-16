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