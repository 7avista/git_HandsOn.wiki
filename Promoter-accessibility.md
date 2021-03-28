# **1. EN‐TEx ATAC‐seq data: downstream analyses**

### Previous Steps.
Set up of the environment. Running the docker container.

```
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```

Git clone the repository.

```
git clone https://github.com/bborsari/epigenomics_uvic
cd epigenomics_uvic
``` 

Inside this folder one can find the working directory for ATAC-seq analyses.

```
cd ATAC-seq
```

### 1.1. Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. 

Three main folders are created from ATAC-seq folder, one for data analysis, a second one for data files, and a third one for annotation files.

`mkdir analyses` and `mkdir data` and `mkdir annotation`.


### 1.2. Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. 

Metadata file is downloaded from ENCODE portal: 
* ENTEx data from epigenome one individual (ENCDO451RUA)
* Chromatin accessibility assay type
* Status: released
* Biosamples term names: stomach and sigmoid colon 
* Genome assembly: GRCh38

```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+accessibility" 
```
In principle, 4 experiments are retrieved (2 for ATAC-seq and 2 for DNase-seq, one per tissue) as no previous filtering for specific ATAC-seq assay was defined when selecting the data set, although it may be also possible. Once data is processed for pseudoreplicated peaks, one can specifically retrieve ATAC-seq experiment data.

ENCODE also warns us that according to ENCODE4 standards the overlap peaks files in ATAC-seq assays processed by the uniform processing pipeline show FRiP scores (fraction of reads in called peak regions) below standards: 0.12 for sigmoid colon and 0.09 for stomach samples. The ideal value is >0.3, with 0.2-0.3 being acceptable and <0.2 being non compliant. 

The downloaded metadata is then checked with the aim to compare if it matches with the one displayed in ENCODE. First of all, let's observe the fields contained in the metadata file.

```
head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'
```
We are interested in the 5th field: `Output_type` of the `bigBed narrow peaks` file format (2nd field).
We can have an initial idea of the number of files with a quick search.

```
grep "pseudoreplicated" metadata.tsv | grep "bigBed" | more
```
We find two lines, one per tissue, corresponding to the two files we are going to analyze. In order to make a more refined search we can also obtain the same results with the following command lines. 

ATAC-seq files (bigBed narrow, pseudoreplicated peaks, assembly GRCh38, most recent file for each tissue):
```
grep -F "bigBed_narrowPeak" metadata.tsv |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt

cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
```
We obtain two files, one per tissue, for the bigBed narrow peaks for pseudoreplicated peaks. This matches with the specific ENTEx files available in ENCODE for this donor.

We can also check the integrity of the downloaded files by looking at `md5sum.txt`.

```
for file_type in bigBed bigWig; do

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files 
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done
```

### 1.3. For each tissue, run an intersection analysis using BEDTools.
### Report: 
### 1) the number of peaks that intersect promoter regions, 

We will start by finding the ATAC-seq peaks that intersect promoter regions for each tissue. Therefore, we convert bigBed files to bed files to perform the intersect. 
bedfiles are going to be stored in a new directory. 

**Genes with ATAC-seq peaks**

```
mkdir data/bed.files/
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```
Before running the intersect we also need the annotation bed file with the non-redundant TSS coordinates. This file can be downloaded by rguigo-lab. Therefore, we are not going to generate it. We proceed with the donwload from the repository with the following line command:

```
cd annotation/
wget "https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed"
```
As this file was previously downloaded at the ChIP-seq analysis, therefore we could have also copied it with the following command line:

```
 cp ../ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed annotation/
```

Or directly, taking into account the path were the file was already available when running the intersection, just considering to replace the intersect command line with 

```
bedtools intersect -a ../ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -u |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".H3K4me3.txt
``` 
inside the iterating loop.

Now we have all the files required for intersection. After filtering for the bigBed peaks ids for whose we are interested in, we can retrieve the genes with peaks of H3K4me3 at the promoter region for each tissue by running:
```
mkdir analyses/peaks.analysis
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -u |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.ATAC.peaks."$tissue".txt
done
```
The resulting files are in a new folder called `peaks.analysis`. Since we have considered non-redundant TSS to cover all the list of promoters ([-2 kb, +2 Kb] from TSS) but unique intersections with flag `-u`, now we can explore the number of ATAC-seq peaks at promoter regions for each tissue.

```
cat analyses/peaks.analysis/genes.with.ATAC.peaks.stomach.txt | wc -l
cat analyses/peaks.analysis/genes.with.ATAC.peaks.sigmoid_colon.txt | wc -l
```
15029 in stomach and 14830 in sigmoid colon.

From these, we can also search how many open chromatin regions in promoters appear to be coincident, tissue specific, and even how many are not accessible in any of the two tissues studied. 

**Tissue-specific open chromatin regions in promoters**

Sigmoid colon-specific accessible promoter regions(by discarding the coincident accessible genes with stomach):

```
../bin/discardRows.sh analyses/peaks.analysis/genes.with.ATAC.peaks.stomach.txt analyses/peaks.analysis/genes.with.ATAC.peaks.sigmoid_colon.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.with.sigmoid_colon.specific.ATAC.peaks.txt
```

Stomach-specific accesible promoter regions (by discarding the coincident accessible genes with sigmoid colon): 
```
../bin/discardRows.sh analyses/peaks.analysis/genes.with.ATAC.peaks.sigmoid_colon.txt analyses/peaks.analysis/genes.with.ATAC.peaks.stomach.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.with.stomach.specific.ATAC.peaks.txt
```
```
cat analyses/peaks.analysis/genes.with.stomach.specific.ATAC.peaks.txt | wc -l
cat analyses/peaks.analysis/genes.with.sigmoid_colon.specific.ATAC.peaks.txt | wc -l
```
1037 genes are found to be specifically accesible for stomach while 838 for sigmoid colon.

**Open chromatin regions in promoters of both tissues**

```
../bin/selectRows.sh analyses/peaks.analysis/genes.with.ATAC.peaks.stomach.txt analyses/peaks.analysis/genes.with.ATAC.peaks.sigmoid_colon.txt |\
cut -d "." -f1 > analyses/peaks.analysis/genes.with.ATAC.peaks.both.tissues.txt
```
```
cat analyses/peaks.analysis/genes.with.ATAC.peaks.both.tissues.txt | wc -l
```
13992 genes are found to be promoter accessible in both tissues.

**Genes with no promoter accessibility in any of the two tissues**

We first need to get the annotation of all protein coding genes. We can download the annotation file, uncompress it and convert it to `.bed` file. 

```
# Manually download of ghe gencode annotation file, v24
cd annotation/
wget https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz 

# Uncompress the annotation file
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz

# Convert to bed format by retrieving gene body coordinates of protein-coding genes (chr, start, end, strand), remove mitochondrial genes (i.e. those located on chrM), and move from a 1-based to a 0-based coordinate system. 

awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" |\
cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed

```

Or simply copy it from the annotation folder of ChIP-seq analysis.
```
cp ../ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed annotation/
```

And then run the analysis.
```
../bin/discardRows.sh <(cat analyses/peaks.analysis/genes.with.ATAC.peaks.both.tissues.txt analyses/peaks.analysis/genes.with.stomach.specific.ATAC.peaks.txt analyses/peaks.analysis/genes.with.sigmoid_colon.specific.ATAC.peaks.txt) <(cut -f7 annotation/gencode.v24.protein.coding.gene.body.bed |\
cut -d "." -f1) > analyses/peaks.analysis/genes.with.no.ATAC.peaks.txt
```
```
cat analyses/peaks.analysis/genes.with.no.ATAC.peaks.txt | wc -l
cat annotation/gencode.v24.protein.coding.gene.body.bed | cut -f7 | wc -l
```
3964 promoter regions of protein coding genes out of 19831 annotated protein coding genes are found to be not accessible in any of both tissues.

**Go enrichment**

we can further explore these genes with GO enrichment analysis. 

```
cut -f7 annotation/gencode.v24.protein.coding.gene.body.bed |\
cut -d "." -f1 > analyses/peaks.analysis/universe.genes.txt
```
And look if we get any meaningful results in [metascape](http://metascape.org/gp/index.html#/main/step).

GO enrichment for stomach tissue
![Heat map of GO enrichment analysis in stomach](C:/Users/avist/Desktop/Enrichment_heatmap_HeatmapSelectedGO_stomach.png)

Go enrichment for sigmoid colon tissue

![bla](file:c:/Users/avist/Desktop/Enrichment_heatmap_HeatmapSelectedGO_scolon.png)

### 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions).






