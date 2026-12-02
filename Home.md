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
**Output**: `/lustre/isaac24/scratch/mquigg1/bioinformatics_class/rna_seq/05.deseq`

There are a total of 8,130 significantly differentially expressed genes (adjusted p-value < 0.05). These are the top 20:

| Gene | baseMean | log2FoldChange | lfcSE | stat | pvalue | padj |
|---|---|---|---|---|---|---|
| gene-AT4G25470 | 16302.832 | 9.487003 | 0.22790144 | 41.62766 | 0 | 0 |
| gene-AT1G11210 | 3600.185 | 7.407336 | 0.14243123 | 52.00641 | 0 | 0 |
| gene-AT1G76650 | 3287.387 | 6.795399 | 0.12779234 | 53.17532 | 0 | 0 |
| gene-AT5G37260 | 14588.909 | 6.015619 | 0.06468053 | 93.00509 | 0 | 0 |
| gene-AT1G22570 | 2432.657 | 5.698948 | 0.11884685 | 47.95203 | 0 | 0 |
| gene-AT1G27730 | 2691.111 | 5.546158 | 0.10966783 | 50.57233 | 0 | 0 |
| gene-AT1G51090 | 2113.962 | 5.527017 | 0.12732468 | 43.40884 | 0 | 0 |
| gene-AT1G07135 | 1614.146 | 5.491190 | 0.13294092 | 41.30549 | 0 | 0 |
| gene-AT4G29780 | 4741.844 | 5.411150 | 0.09116495 | 59.35559 | 0 | 0 |
| gene-AT5G20230 | 4272.075 | 5.229719 | 0.08700352 | 60.10928 | 0 | 0 |
| gene-AT1G70420 | 4430.051 | 5.216379 | 0.08116183 | 64.27133 | 0 | 0 |
| gene-AT5G45340 | 3460.578 | 5.208581 | 0.08578568 | 60.71621 | 0 | 0 |
| gene-AT5G05410 | 1664.158 | 5.171521 | 0.11898039 | 43.46532 | 0 | 0 |
| gene-AT1G04770 | 1872.448 | -4.957907 | 0.11432233 | -43.36779 | 0 | 0 |
| gene-AT4G36010 | 2542.252 | 4.945023 | 0.10281180 | 48.09781 | 0 | 0 |
| gene-AT3G04640 | 2463.096 | 4.759104 | 0.09189350 | 51.78934 | 0 | 0 |
| gene-AT5G59820 | 1542.161 | 4.701544 | 0.12005602 | 39.16125 | 0 | 0 |
| gene-AT3G07650 | 1731.026 | 4.472790 | 0.10452588 | 42.79122 | 0 | 0 |
| gene-AT1G18300 | 2247.857 | 4.467175 | 0.09031943 | 49.45973 | 0 | 0 |
| gene-AT5G48250 | 1528.432 | 4.412705 | 0.10896665 | 40.49592 | 0 | 0 |

<img width="700" alt="image" src="https://github.com/user-attachments/assets/5f1b4bd3-67e8-4a44-a751-999d72002be2" />
<img width="700" alt="image" src="https://github.com/user-attachments/assets/51091a0f-a8a8-47c3-bdef-2a7d5d53c1d3" />

## GO Enrichment
This was also done in Rstudio on the HPC.
```
#### Set up ####
# Manually tell RStudio Server where to find the pre-installed R Packages
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

# Load up the packages
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(pathview)
library(DOSE)
library(gage)
library(pathview)
library("org.At.tair.db", character.only = TRUE)
library(AnnotationDbi)
library(dplyr)

#check that the GO database works
keytypes(org.At.tair.db)

###import data
df=read.csv("star_featurecounts_results.csv")
##fix the gene names
names(df)[names(df) == "X"] <- "gene"
df$Name <- sub("^gene-", "", df$gene)

anno <- AnnotationDbi::select(
  org.At.tair.db,
  keys      = unique(df$Name),
  keytype   = "TAIR",
  columns   = c("SYMBOL", "GENENAME")
) %>%
  group_by(TAIR) %>%
  summarise(
    gene_name        = paste(unique(na.omit(SYMBOL)), collapse = "; "),
    gene_description = paste(unique(na.omit(GENENAME)), collapse = "; "),
    .groups = "drop"
  )

df <- merge(df, anno, by.x = "Name", by.y = "TAIR", all.x = TRUE, sort = FALSE)
df <- df[order(df$padj), ]  # or match back to your original order if preferred

df$gene_name[df$gene_name == ""] <- NA
df$gene_description[df$gene_description == ""] <- NA

symbols <- AnnotationDbi::select(
  org.At.tair.db,
  keys     = df$Name,
  keytype  = "TAIR",
  columns  = c("SYMBOL")
) %>%
  group_by(TAIR) %>%
  summarise(symbol = paste(unique(na.omit(SYMBOL)), collapse = "; "), .groups = "drop")

df <- merge(df, symbols, by.x = "Name", by.y = "TAIR", all.x = TRUE)

#write.csv(df, "star_featurecounts_results_annotated.csv", row.names = FALSE)

#### Process the list of genes with log fold changes ####
# manually make a list of the log2fold change values only
l2f_gene_list <- df$log2FoldChange
length(l2f_gene_list)

# make this a named list by adding the Name column (in same order as list we just made)
names(l2f_gene_list) <- df$Name

# remove any missing genes from our list
gene_list<-na.omit(l2f_gene_list)
length(l2f_gene_list)

# sort the list from greatest to least log2fold change values (this is critical!)
gene_list = sort(gene_list, decreasing = TRUE)

#### Extract GO terms ####
gsea <- gseGO(geneList=gene_list,
              ont ="ALL",
              keyType = "TAIR",
              minGSSize = 10,
              maxGSSize = 1000,
              pvalueCutoff = 0.01,
              verbose = TRUE,
              OrgDb = org.At.tair.db,
              pAdjustMethod = "BH")

dotplot(gsea, showCategory=10, split=".sign") + facet_grid(.~.sign)
ridgeplot(gsea) + labs(x = "enrichment distribution")
```
<img height="500" alt="image" src="https://github.com/user-attachments/assets/301f2903-57f7-42bd-8340-09130abdd1cc" />
<img height="500" alt="image" src="https://github.com/user-attachments/assets/5081c52f-9ed3-418c-937f-d07663e18d1f" />

## Reflection
**1) Within your list of top DEGs, what is the log 2 fold expression between normal and cold stress for COR and CBF? (See figure 9 in the paper) Are the COR and CBF up or down regulated in the cold stressed samples? (To answer, look at the top 200 DEGs, not just the top 20. You can check your output csv file.)**

There is one CBF gene that is differentially expressed, and it is upregulated in the cold-stressed samples. There are six COR genes that are differentially expressed, five of which are upregulated in the cold-stressed samples.

**2) Walk through your mapping qc and featureCounts output. From STAR, what fraction of reads mapped uniquely, unmapped, and multimapped? Is anything in those numbers a red flag, and how would you know? For featureCounts, what percent of reads have features (assigned), unassigned due to multimapping, unassigned due to lack of a feature, and unassigned due to ambiguity? What do each of these categories mean? Is anything in those numbers a red flag, and how would you know?**

Across all six replicates, the vast majority (>97%) of reads are uniquely mapped to the reference genome. 1-1.2% of reads are multimapped, and 1.5-1.6% of reads are unmapped. If a notable portion of reads were multimapped, then it could be indicative of genes being split across the reference genome. Unassigned features can be attributed to three different reasons: multimapping, no features, ambiguity. Multimapping occurs when the read maps to multiple places across the genome, so it cannot be assigned to a single feature. A feature not being present at a location could be caused by the annotation pipeline not defining that location as a gene. Ambiguity occurs when the read spans multiple features. 96.2-96.5% of features are assigned, 2.5-2.8% of features are unassigned due to multimapping, 0.5-0.7% of features are unassigned due to no features, and 0.3% of features are unassigned due to ambiguity.

**3) Look at your PCA or sample-distance plot. Do the samples group by treatment? If a replicate misbehaves in an RNASeq analysis, what would you do about it in a real project and what are the consequences of dropping it?**

Yes, the samples are grouped in the PCA. They are separated by PC1, which explains 96% of the variance. If a sample were to misbehave, I would go back through the quality control pipeline before sequencing to ensure nothing was mislabeled. If the sample were dropped, but it reflects the biological outcomes and not a labeling error, then you would ignore a very important and real pattern present in the data.

**4) Counting reads per gene requires an annotation. Name one specific way your annotation choice (its completeness, how it handles isoforms, how reads on feature boundaries are assigned) could change which genes come out significant.**

For exam 3, I compared how the specificity of protein evidence impacts the quality of the annotation in a blue ash genome. I found that more specific protein evidence (RNA-seq from the organism of interest) led to a higher-quality annotation with more annotated genes. If using an annotation without specific protein evidence, some genes unique to that organism may not be annotated, so they would not be assigned as differentially expressed in this pipeline.