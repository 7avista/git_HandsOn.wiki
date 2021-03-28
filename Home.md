# **1. EN‐TEx ATAC‐seq data: downstream analyses**
### 1.1. Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

Three mainn folders are created from ATAC-seq folder, one for data analysis, a second one for data files, and a third one for annotation files.

`mkdir analyses` and `mkdir data` and `mkdir annotation`.


### 1.2. Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. 

Metadata file is downloaded from ENCODE portal: 
* ENTEx data from epigenome one individual (ENCDO451RUA)
* Chromatin accessibility assay type
* Status: released
* Biosamples term names: stomach and sigmoid colon 
* Genome assembly: GRCh38

```
```


### 1.3. For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions).