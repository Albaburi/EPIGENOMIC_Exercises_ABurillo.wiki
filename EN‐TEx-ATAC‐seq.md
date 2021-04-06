Welcome to the EPIGENOMIC_Exercises_ABurillo wiki!

## EN‐TEx ATAC‐seq data: downstream analyses. 

**Tasks**
* Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.
* Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did here. Make sure your md5sum values coincide with the ones provided by ENCODE.
* For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions).

## Run the docker 
```sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course```

### Clone the epigenomics repository 
```git clone https://github.com/bborsari/epigenomics_uvic```

## Create folders inside the docker 
```
cd epigenomics_uvic

cd ATAC-seq
``` 

## Download the data 
Go to En-TEx project download the experiments regarding DNA accessibility for sigmoid colon and stomach tissius.

```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assay_slims=DNA+accessibility&assay_title=ATAC-seq&biosample_ontology.term_name=stomach&biosample_ontology.term_name=sigmoid+colon" 

```


### Fileds we are interested in:
```head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'```

### Create more folders
```
mkdir data

cd data

mkdir bigBed.files

mkdir bed.files

cd ..

mkdir analyses

mkdir annotation
```

Now that the data is downloaded and the folders are created we can download the BigBed files. We want to obtain the peaks from ATAC-seq experiments:

```
awk '$8 == "ATAC-seq"' metadata.tsv |grep -F "bigBed_narrowPeak" |grep -F "pseudoreplicated_peaks" |grep -F "GRCh38" |awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |sort -k2,2 -k1,1r | sort -k2,2 -u > bigBedPeaks.txt
```

Download those files
```
cat metadata.tsv | grep -F "bigBed_narrowPeak" |grep -F "pseudoreplicated_peaks" |grep -F "GRCh38" |awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |sort -k2,2 -k1,1r |sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
```

### Check the integrity 
We can check the integrity by verifying their MD5 hash.




```for file_type in bigBed; do
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt
  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done
```
We can see the document 


```
cd data

cd bigBed.files

head md5sum.txt

```



Convert bigBed files to BED files with bigBedToBed:


```
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

Download the list of promoters ([-2 kb, +2 Kb] from TSS) Store the file in the annotation folder. 

```
cd annotation 

wget https://public-docs.crg.es/rguigo/Data/bborsari/UVIC/epigenomics_course/gencode.v24.protein.coding.non.redundant.TSS.bed

cd ..
```

## Results 
Peaks at the promoter region in each tissue.

```
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -wb|\
  sort -u > analyses/genes.with.peaks."$tissue".ATAC.txt;
done
```
### Genes in Sigmoid Colon:
```
wc -l genes.with.peaks.sigmoid_colon.ATAC.txt
```
225.431 genes.with.peaks.sigmoid_colon.ATAC.txt



### Genes in Stomach:
```
wc -l genes.with.peaks.stomach.ATAC.txt
```		
208.766 genes.with.peaks.stomach.ATAC.txt


### Peaks at the promoter region for each tissue

```
cd analyses 

mkdir peak.analyis 

cd ..

cat analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u -wa |\
  sort -u > analyses/peaks.analysis/peaks.promoters."$tissue".txt
done

```

### Peaks at the promoter region in Sigmoid colon
```
wc -l peaks.promoters.stomach.txt
```
44.749 peaks.promoters.stomach.txt

### Peaks at the promoter region in Stomach
```
wc -l peaks.promoters.sigmoid_colon.txt
```
47.871  peaks.promoters.sigmoid_colon.txt



### BED file with gene body coordinates of protein-coding genes
```
cd annotation

wget https://www.encodeproject.org/files/gencode.v24.primary_assembly.annotation/@@download/gencode.v24.primary_assembly.annotation.gtf.gz
```

### Uncompress the gtf.gz file

```
cd ..
gunzip annotation/gencode.v24.primary_assembly.annotation.gtf.gz
```

### Peaks outside gene coordinates 

```
awk '$3=="gene"' annotation/gencode.v24.primary_assembly.annotation.gtf |\
grep -F "protein_coding" |\
cut -d ";" -f1 |\
awk 'BEGIN{OFS="\t"}{print $1, $4, $5, $10, 0, $7, $10}' |\
sed 's/\"//g' |\
awk 'BEGIN{FS=OFS="\t"}$1!="chrM"{$2=($2-1); print $0}' > annotation/gencode.v24.protein.coding.gene.body.bed

cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.gene.body.bed -b data/bed.files/"$filename".bed -wb|\
  sort -u > analyses/genes.with.peaks."$tissue"_outside.bed
done
```


### Number of peaks that fall outside gene coordinates for Sigmoid Colon:
```
wc -l genes.with.peaks.sigmoid_colon_outside.bed
```
83.958 genes.with.peaks.sigmoid_colon_outside.bed


### Number of peaks that fall outside gene coordinates for Stomach: 
```
wc -l genes.with.peaks.stomach_outside.bed
```
78.332 genes.with.peaks.stomach_outside.bed






