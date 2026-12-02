# Bioinformatics Exam 4: RNA-Seq Analysis!

**Path to Working Directory**: `/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq`

**Server**: I ran most of this on _mandrake_, but the Rstudio was run on the HPC. I ran everything in the foreground, so I did not make slurm scripts.

## Set up
```
#set up conda
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq

#create working directory
mkdir rna_seq
cd rna_seq/
```

## Quality control
```
#output directory
mkdir 01.quality_control

#fastqdc
fastqc --outdir ./01.quality_control -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

#multiqc
multiqc ./01.quality_control
```
**Output**: `/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/01.quality_control/multiqc_report.html`
<img width="500" alt="MultiQC of RNA reads" src="https://github.com/user-attachments/assets/0d39d134-93c9-4920-8774-c31f911a2ede" />


## Build the Star Reference
```
#prep
conda install subread
mkdir 02.star_index
mkdir 03.map

#index the reference genome
STAR \
--runMode genomeGenerate \
--genomeDir /lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/02.star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
--runThreadN 20 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
--sjdbGTFtagExonParentTranscript Parent \
--sjdbGTFtagExonParentGene gene \
--sjdbGTFtagExonParentGeneName locus_tag \
--sjdbOverhang 149
```

## Count the Number of Reads with FeatureCounts

### Map to Reference Genome
```
#map reads to the genome
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fastq.gz
do
    # Get R2 name by switching the _1 with _2, retaining the full path
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"

    STAR \
     --genomeDir /lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/02.star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 40 \
     --outTmpDir /lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/03.map/tmp_${SAMPLE}

done
```
**Output**: `/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/03.map`
<img width="1010" height="393" alt="image" src="https://github.com/user-attachments/assets/1099feb3-63d0-4ff4-91e5-ec95dfc7d05e" />

### Feature Counts
```
for BAM in /lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/03.map/*bam
do

    # Build a short sample name. ../02_star/Col_0h_rep1Aligned.sortedByCoord.out.bam
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    echo "$BAM $SAMPLE"

    featureCounts \
    -p \
    -s 2 \
    -T 60 \
    -t gene \
    -g ID \
    -F GTF \
    -a /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
    -o ${SAMPLE}.counts.txt \
    $BAM
done
```
**Output**: `/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/04.feature_counts`
<img width="1013" height="393" alt="image" src="https://github.com/user-attachments/assets/f2d4a728-2c81-4b1f-afa0-4910782ebd3a" />

## Analyze for Differential Expression
This part is done in Rstudio using an interactive window [here](https://login2.isaac.utk.edu/pun/sys/dashboard/).

```
#### set up ####
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))
library(tidyverse)
library(tximport)
library(GenomicFeatures)
library(txdbmaker)
library(pheatmap)
library(DESeq2)
library(apeglm)
library(EnhancedVolcano)
library(ggpubr)
library(pheatmap)

###import count files
count_files=list.files("/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/04.feature_counts", pattern = "\\.counts\\.txt$", full.names = TRUE)

###clean and export names
##clean the sample names
sample_names=gsub("\\..counts\\.txt$", "", basename(count_files))
sample_names
#subset to important info
count_list=lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]          # last column = counts for this sample's bam
})
count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names

###assign gene IDs
gene_ids <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                row.names = 1, comment.char = "#",
                                check.names = FALSE))
rownames(count_matrix) <- gene_ids

##make sure they are integers
count_matrix[] <- lapply(count_matrix, as.integer)
str(count_matrix)

###generate metadata
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)
)

##convert fields to factors, set ref at 0hr
samples$time <- factor(samples$time, levels = c("0h", "3h"))
samples$replicate <- factor(samples$replicate)

##sanity check: make sure sample order is the same in metadata and matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))
samples


#### Build DESeq2 Object ####
dds=DESeqDataSetFromMatrix(countData = count_matrix, colData = samples, design = ~time)
dds=DESeq(dds)
plotDispEsts(dds)

#### Summarize Results ####
###extract results
res=results(dds)
summary(res)

##reorder results: smallest padj, largest absolute log change
res_ord=res[order(res$padj, -abs(res$log2FoldChange)),]

##export the file
#write.csv(res_ord, "star_featurecunts_results.csv")

##extract list of contrasts
resultsNames(dds)

###perform variance stabilization transformation
vsd=vst(dds)

##plot PCA 
plotPCA(vsd, intgroup = c("time"))

##create contrast with alpha cutoff
res_time=results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))
plotMA(res_time, main = "3h, 0h")

##create a contrast in the opposite direction
res_time2=results(dds, alpha = 0.05, contrast = c("time", "0h", "3h"))
plotMA(res_time2, main = "0h, 3h")

###manually filter to desired padj
res_sig=as.data.frame(res[which(res$padj<0.05),])
##sort
res_sig=res_sig[order(res_sig$padj, -abs(res_sig$log2FoldChange)),]
##save to file
#write.csv(res_sig, "star_featurecounts_sig_results.csv")

###make a volcano plot
EnhancedVolcano(res, x = 'log2FoldChange',
                lab = rownames(res),
                pCutoff = 1e-100,
                FCcutoff = 2,
                y = 'padj',)

###for a single gene
plotCounts(dds, gene = "gene-AT4G25480", intgroup = "time")
plotCounts(dds, gene = "gene-AT1G07135", intgroup = "time")

###heatmap from the top 20 genes
top_genes=rownames(res_sig)[head(order(res_sig$padj, -abs(res_sig$log2FoldChange)), 20)]
mat=assay(vsd)[top_genes,]
mat=mat-rowMeans(mat)
mat=as.data.frame(mat)

pheatmap(mat, cluster_rows = TRUE, show_rownames = TRUE, cluster_cols = TRUE, show_colnames = TRUE)
```

