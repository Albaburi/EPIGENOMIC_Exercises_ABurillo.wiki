

### Study distal regulatory activity

* Task 1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.
* Task 2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?
* Task 3: Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did here), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.
* Task 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column.
* Task 5: Download or copy this python script inside the epigenomics_uvic/bin folder. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.
* Task 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. 
* Task 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

### Run the docker

```
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```

### Clone the epigenomics repository

```
git clone https://github.com/bborsari/epigenomics_uvic
```

### TASK 1 
```
cd ..

mkdir regulatory_elements

cd regulatory_elements
```

### TASK 2

```
mkdir analyses

mkdir data

cd data 

mkdir bigBed.files

cd ..
```
### We download the metadata

```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assembly=GRCh38&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&assay_slims=DNA+binding"
```

### H3K4me1 

```
grep -F H3K4me1 metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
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

### Convert them into bed files

```
cut -f1 analyses/bigBed.peaks.ids.txt|\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done

```

### H3K27ac

```
grep -F H3K27ac metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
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

### Convert them into bed files

```

cut -f1 analyses/bigBed.peaks.ids.txt|\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

### Intersecting the peaks of H3K27ac and H3K4me1 from the sigmoid colon sample.

```
cd analyses

mkdir peaks.analysis

cd ..

for tissue in stomach sigmoid_colon; do   cat ../ATAC-seq/analyses/genes.with.peaks."$tissue"_outside.bed > annotation/open.outside.genes."$tissue".bed; done
```
### List of candidate distal regulatory elements for each tissue

```
cut -f-2 analyses/bigBed.peaks.ids.txt |while read filename tissue; do    bedtools intersect -a data/bed.files/"$filename".bed -b analyses/peaks.analysis/genes.outside.peaks.stomach.txt -wa|  sort -u > analyses/peaks.analysis/regulatory_elements."$tissue".txt; done
```


### List of candidate distal regulatory elements for Sigmoid Colon 

```
wc -l regulatory_elements.sigmoid_colon.txt
``` 


22.515 regulatory_elements.sigmoid_colon.txt



### List of candidate distal regulatory elements for Stomach
```
wc -l regulatory_elements.stomach.txt
```

31.510 regulatory_elements.stomach.txt

### TASK 3 
Chr 1 regulatory elements


### In stomach
```
cd ..

awk '$1=="chr1"' analyses/peaks.analysis/regulatory_elements.stomach.txt | awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' > regulatory_elements.chr1.stomach.tsv

wc -l regulatory_elements.chr1.stomach.tsv
```
3.340 regulatory_elements.chr1.stomach.tsv


### In Sigmoid colon
```
cd ..

awk '$1=="chr1"' analyses/peaks.analysis/regulatory_elements.sigmoid_colon.txt | awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' > regulatory_elements.chr1.sigmoid_colon.tsv

wc -l regulatory_elements.chr1.sigmoid_colon.tsv
```
2.403 regulatory_elements.chr1.sigmoid_colon.tsv


### TASK 4
We copy the file to the current directory.

```
cp ../ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed annotation/

cd annotation 

ls #We see if the file is in the folder

cd ..

cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.gene.body.bed -b data/bed.files/"$filename".bed -wb|\
  sort -u > analyses/chr1.peaks."$tissue"_outside.bed
done
```

### We create the gene.starts.sigmoid_colon.tsv

```
cd analyses

awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' chr1.peaks.sigmoid_colon_outside.bed > gene.starts.sigmoid_colon.tsv

head gene.starts.sigmoid_colon.tsv
```

[head_sigmoid_colon](https://drive.google.com/file/d/1EpjnSW1UjyDNy2Hq-ihpsX8I4VPeoLM1/view?usp=sharing)

### We create the gene.starts.stomach.tsv

```
cd analyses

awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' chr1.peaks.stomach_outside.bed > gene.starts.sigmoid_colon.tsv

head gene.starts.stomach.tsv
```

[head_stomach](https://drive.google.com/file/d/1y2S5FsrfgHxLUImg-T2I95hdjfrOc0ie/view?usp=sharing)

### TASK 5
Modified the script
```
nano ../bin/get.distance.py
```

Python modified script

```
#!/usr/bin/env python


#************
# LIBRARIES *
#************

import sys
from optparse import OptionParser

#*****************
# OPTION PARSING *
#*****************

parser = OptionParser()
parser.add_option("-i", "--input", dest="input")
parser.add_option("-s", "--start", dest="start")
options, args = parser.parse_args()

open_input = open(options.input)
enhancer_start = int(options.start)


#********
# BEGIN *
#********

X = 1000000 # set maximum distance to 1 Mb
selectedGene = "" # initialize the gene as empty
selectedGeneStart = 0 # initialize the start coordinate of the gene as empty

for line in open_input.readlines(): # for each line in the input file
	gene, y = line.strip().split('\t') # split the line into two columns based on a tab 
	position = int(y) # define a variable called position that correspond to the integer of the start of the gene
	difference = abs(position - enhancer_start) # compute the absolute value of the difference between position and enhancer_start
if difference < X: # if this absolute value is lower than maximumDistance
		X = difference # this value will now be your current maximumDistance
		selectedGene = gene # save gene as selectedGene
		selectedGeneStart = position # save position as selectedGeneStart

print "\t".join([selectedGene, str(selectedGeneStart), str(X)])

```

[script_modified](https://drive.google.com/file/d/1IQtjvIaGZbGaMrrIwsrr1faK_Gu3GaxM/view?usp=sharing)

### Make sure that the Script is working

```
python get.distance.py --input analyses/gene.starts.sigmoid_colon.tsv --start 980000
```

### TASK 6
```
for tissue in stomach sigmoid_colon; do
 cat regulatory.elements.starts."$tissue".tsv | while read element start; do 
    python get.distance.py --input gene.starts.tsv --start $start; done > regulatoryElements.genes.distances."$tissue".tsv
done
```


### TASK 7 
First we open R inside shell's environment
```
$R
```

We obtain the mean an the median for each tissue

```
for (tissue in c("sigmoid_colon", "stomach")){
 my_table <- read.table(paste0("regulatoryElements.genes.distances.", tissue, ".tsv"))
 result <- paste(tissue, "Mean=", mean(my_table$V3), "Median=", median(my_table$V3))
 print(result)
}

```







