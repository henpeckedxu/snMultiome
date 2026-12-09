##This program is to create a single-cell ATAC assay following the instructions on https://stuartlab.org/signac/articles/merging
#BiocManager::install("BSgenome.Drerio.UCSC.danRer11")
library(BSgenome.Drerio.UCSC.danRer11)
library(ensembldb)
library(Signac)
library(Seurat)
library(stringr)
library(JASPAR2022)
library(RSQLite)
library(TFBSTools)
library(patchwork)
library(chromVAR)
library(tibble)
library(motifmatchr)
#############Part 1. Construct an ATAC assay by merging multiple individual single-cell ATAC seq data#######
##### integrate multiple samples with multiome data####

#step 1. create a common peak set from multiple samples##
##step 1.1. read peak files
peaks.s02<- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s02_atac_peaks.bed",
  col.names = c("chr", "start", "end")
)
peaks.s03<- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s03_atac_peaks.bed",
  col.names = c("chr", "start", "end")
)
peaks.s04<- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s04_atac_peaks.bed",
  col.names = c("chr", "start", "end")
)
peaks.s05<- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s05_atac_peaks.bed",
  col.names = c("chr", "start", "end")
)
peaks.s07<- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s07_atac_peaks.bed",
  col.names = c("chr", "start", "end")
)

##step 1.2 convert to genomic ranges
gr.s02 <- makeGRangesFromDataFrame(peaks.s02)
gr.s03 <- makeGRangesFromDataFrame(peaks.s03)
gr.s04 <- makeGRangesFromDataFrame(peaks.s04)
gr.s05 <- makeGRangesFromDataFrame(peaks.s05)
gr.s07 <- makeGRangesFromDataFrame(peaks.s07)

##step 1.3 create a unified set of peaks and filter the peaks based on width
combined.peaks <- GenomicRanges::reduce(x = c(gr.s02, gr.s03, gr.s04, gr.s05, gr.s07))
peakwidths <- GenomicRanges::width(combined.peaks)
combined.peaks <- combined.peaks[peakwidths  < 10000 & peakwidths > 20]

#step 2. create fragment objects
##step 2.1 load  metadata for each cell
md.s02 <- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s02_per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)

md.s03 <- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s03_per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)

md.s04 <- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s04_per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)

md.s05 <- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s05_per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)

md.s07 <- read.table(
  file = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s07_per_barcode_metrics.csv",
  stringsAsFactors = FALSE,
  sep = ",",
  header = TRUE,
  row.names = 1
)

##step 2.2 filter cells defined by 10x genomics pipeline
md.s02<-md.s02[md.s02$is_cell==1,]
md.s03<-md.s03[md.s03$is_cell==1,]
md.s04<-md.s04[md.s04$is_cell==1,]
md.s05<-md.s05[md.s05$is_cell==1,]
md.s07<-md.s07[md.s07$is_cell==1,]

##step 2.3 import RNA expression objects and keep the cells overlapped between both datasets
gex.combined.hicat <- readRDS('./processed_data/gex.combined.hicat.rds')
s02_gex <- subset(gex.combined.hicat, subset=orig.ident=="GEX_s02")
colnames(s02_gex)<-str_split_i(colnames(s02_gex),"s02_",-1)
s02_shared_cells<-intersect(colnames(s02_gex), rownames(md.s02))
s02_gex <- subset(s02_gex, cells=s02_shared_cells)

s03_gex <- subset(gex.combined.hicat, subset=orig.ident=="GEX_s03")
colnames(s03_gex)<-str_split_i(colnames(s03_gex),"s03_",-1)
s03_shared_cells<-intersect(colnames(s03_gex), rownames(md.s03))
s03_gex <- subset(s03_gex, cells=s03_shared_cells)

s04_gex <- subset(gex.combined.hicat, subset=orig.ident=="GEX_s04")
colnames(s04_gex)<-str_split_i(colnames(s04_gex),"s04_",-1)
s04_shared_cells<-intersect(colnames(s04_gex), rownames(md.s04))
s04_gex <- subset(s04_gex, cells=s04_shared_cells)

s05_gex <- subset(gex.combined.hicat, subset=orig.ident=="GEX_s05")
colnames(s05_gex)<-str_split_i(colnames(s05_gex),"s05_",-1)
s05_shared_cells<-intersect(colnames(s05_gex), rownames(md.s05))
s05_gex <- subset(s05_gex, cells=s05_shared_cells)

s07_gex <- subset(gex.combined.hicat, subset=orig.ident=="GEX_s07")
colnames(s07_gex)<-str_split_i(colnames(s07_gex),"s07_",-1)
s07_shared_cells<-intersect(colnames(s07_gex), rownames(md.s07))
s07_gex <- subset(s07_gex, cells=s07_shared_cells)

##step 2.4 read fragment files 
frags.s02 <- CreateFragmentObject(
  path = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s02_atac_fragments.tsv.gz",
  cells = s02_shared_cells
)

frags.s03 <- CreateFragmentObject(
  path = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s03_atac_fragments.tsv.gz",
  cells = s03_shared_cells
)

frags.s04 <- CreateFragmentObject(
  path = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s04_atac_fragments.tsv.gz",
  cells = s04_shared_cells
)

frags.s05 <- CreateFragmentObject(
  path = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s05_atac_fragments.tsv.gz",
  cells = s05_shared_cells
)

frags.s07 <- CreateFragmentObject(
  path = "/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/multiome_cell_clustering/s07_atac_fragments.tsv.gz",
  cells = s07_shared_cells
)

##step 2.5 compute a matrix of peaks x cell 
s02.counts <- FeatureMatrix(
  fragments = frags.s02,
  features = combined.peaks,
  cells = s02_shared_cells
)
temp<-StringToGRanges(rownames(s02.counts), sep = c(":", "-"))
s02.counts<-s02.counts[as.vector(seqnames(temp) %in% standardChromosomes(temp)),]

s03.counts <- FeatureMatrix(
  fragments = frags.s03,
  features = combined.peaks,
  cells = s03_shared_cells
)
temp<-StringToGRanges(rownames(s03.counts), sep = c(":", "-"))
s03.counts<-s03.counts[as.vector(seqnames(temp) %in% standardChromosomes(temp)),]

s04.counts <- FeatureMatrix(
  fragments = frags.s04,
  features = combined.peaks,
  cells = s04_shared_cells
)
temp<-StringToGRanges(rownames(s04.counts), sep = c(":", "-"))
s04.counts<-s04.counts[as.vector(seqnames(temp) %in% standardChromosomes(temp)),]

s05.counts <- FeatureMatrix(
  fragments = frags.s05,
  features = combined.peaks,
  cells = s05_shared_cells
)
temp<-StringToGRanges(rownames(s05.counts), sep = c(":", "-"))
s05.counts<-s05.counts[as.vector(seqnames(temp) %in% standardChromosomes(temp)),]

s07.counts <- FeatureMatrix(
  fragments = frags.s07,
  features = combined.peaks,
  cells = s07_shared_cells
)
temp<-StringToGRanges(rownames(s07.counts), sep = c(":", "-"))
s07.counts<-s07.counts[as.vector(seqnames(temp) %in% standardChromosomes(temp)),]

##step 2.6 create a Seurat object with the ATAC data and combine it with GEX data
##2.6.1 making annotation file for zebrafish genome
library(ensembldb)
gtffile <- "/Users/jialexu/Desktop/Project11MultiomeRNAseq/raw_reads_alignment/reference_genome_build/Danio_rerio.GRCz11.112.gtf.gz"
Drerio.v112 <- ensDbFromGtf(gtf = gtffile)
Drerio.v112 <- EnsDb(Drerio.v112)
zebrafish_annotations <- GetGRangesFromEnsDb(ensdb = Drerio.v112)
seqlevelsStyle(BSgenome.Drerio.UCSC.danRer11) <- "NCBI" ## !!important ##
##2.6.2 create ATAC seurat objects for each sample
s02_atac_adj <- CreateChromatinAssay(s02.counts, fragments = frags.s02,
                                     sep = c(":", "-"),
                                     genome = 'GRCz11',
                                     min.cells = 10,
                                     annotation = zebrafish_annotations
                                     )
s02_multi<-s02_gex
s02_multi[["ATAC"]]<-s02_atac_adj

s03_atac_adj <- CreateChromatinAssay(s03.counts, fragments = frags.s03,
                                     sep = c(":", "-"),
                                     genome = 'GRCz11',
                                     min.cells = 10,
                                     annotation = zebrafish_annotations
                                     )
s03_multi<-s03_gex
s03_multi[["ATAC"]]<-s03_atac_adj

s04_atac_adj <- CreateChromatinAssay(s04.counts, fragments = frags.s04,
                                     sep = c(":", "-"),
                                     genome = 'GRCz11',
                                     min.cells = 10,
                                     annotation = zebrafish_annotations
)
s04_multi<-s04_gex
s04_multi[["ATAC"]]<-s04_atac_adj

s05_atac_adj <- CreateChromatinAssay(s05.counts, fragments = frags.s05,
                                     sep = c(":", "-"),
                                     genome = 'GRCz11',
                                     min.cells = 10,
                                     annotation = zebrafish_annotations
)
s05_multi<-s05_gex
s05_multi[["ATAC"]]<-s05_atac_adj

s07_atac_adj <- CreateChromatinAssay(s07.counts, fragments = frags.s07,
                                     sep = c(":", "-"),
                                     genome = 'GRCz11',
                                     min.cells = 10,
                                     annotation = zebrafish_annotations
)
s07_multi<-s07_gex
s07_multi[["ATAC"]]<-s07_atac_adj

##step 2.7 combine all the 
multi.combined<-merge(
  x=s02_multi,
  y=list(s03_multi, s04_multi, s05_multi, s07_multi),
  add.cell.ids = c("s02","s03", "s04", "s05", "s07")
)

multi.combined[['ATAC']]@annotation$gene_name <- paste0(multi.combined[['ATAC']]@annotation$gene_name, '-', multi.combined[['ATAC']]@annotation$gene_id)
multi.combined <- RegionStats(multi.combined, genome = BSgenome.Drerio.UCSC.danRer11,assay="ATAC")
multi.combined <-JoinLayers(multi.combined)
saveRDS(multi.combined, "./processed_data/multi.combined_v2.rds")
temp <- readRDS("./processed_data/multi.combined_v2.rds")
##### construct motifs for the object #####
## step 1. add motif information into multiome object
# Get a list of motif position frequency matrices from the JASPAR database


pfm <- TFBSTools::getMatrixSet(
  x = JASPAR2022,
  opts = list(collection = "CORE", tax_group = 'vertebrates', all_versions = FALSE)
)
# add motif information
multi.combined <- AddMotifs(
  object = multi.combined,
  genome = BSgenome.Drerio.UCSC.danRer11,
  pfm = pfm, assay ='ATAC'
)
# compute accessibility of every motif at per-cell level
multi.combined <- RunChromVAR(
  object = multi.combined,
  genome = BSgenome.Drerio.UCSC.danRer11, assay = 'ATAC'
)

#saveRDS(multi.combined, "./processed_data/multi.combined_v3.rds")


########## Part 2. QC of the constructed single-cell ATAC assay ##########
multi.combined <- readRDS('./processed_data/multi.combined_v3.rds')
multi.combined <- NucleosomeSignal(object = multi.combined, assay ='ATAC')


VlnPlot(
  object = multi.combined,assay='ATAC',
  features = c('nCount_ATAC','nFeature_ATAC','TSS.enrichment', 'nucleosome_signal'),
  group.by = 'orig.ident',
  pt.size = 0.1,
  ncol = 4, 
)+NoLegend()


########## Part 3. peak-gene link analysis ##########
## prepare input data ####
multi.combined <- readRDS('./processed_data/multi.combined_v3.rds')
de_target_genes <- readRDS('./processed_data/deg_goea.rds')
##identify cell-type-specific peaks for each of the clusters related to DEGs for GO terms##
## 3.1. develop a function ####
Idents(multi.combined) <- "cluster"
find_da_peak <- function(selected_cluster){
  da_peaks<- FindMarkers(
    object = multi.combined,
    assay='ATAC',
    ident.1 = selected_cluster,
    only.pos = FALSE,
    test.use = 'LR',
    min.pct = 0.05,
    latent.vars = 'nCount_ATAC'
  )
  da_peaks$chr <- str_split_i(rownames(da_peaks),'-', 1)
  da_peaks$start <- str_split_i(rownames(da_peaks),'-', 2)
  da_peaks$start <- as.numeric(da_peaks$start)
  da_peaks$end <- str_split_i(rownames(da_peaks),'-', 3)
  da_peaks$end <- as.numeric(da_peaks$end)
  saveRDS(da_peaks, paste0('./processed_data/da_peaks_cluster_', selected_cluster,'.rds'))
  return (da_peaks)
}
## 3.2. Find differential accessible peaks (da_peak) to each cluster with DEGs for GO terms ####
for (selected_cluster in unique(de_target_genes$cluster)){
  df_temp <- find_da_peak(selected_cluster)
}

da_peaks_all <- c()
for(selected_cluster in unique(de_target_genes$cluster)){
  da_peak_temp <- readRDS(paste0('./processed_data/da_peaks_cluster_', selected_cluster,'.rds'))
  da_peak_temp <- tibble::rownames_to_column(da_peak_temp, "peak")
  da_peak_temp$cluster <- selected_cluster
  da_peaks_all <- rbind(da_peaks_all, da_peak_temp)
}
saveRDS(da_peaks_all, './processed_data/da_peaks_all_v1.rds')

## 3.3. find peaks inside GWAS loci (analyzed with python) ####

## 3.4. find peak-to-gene links for all the DEGs of the related GO and validated gwas genes####
gene_list<-unique(de_target_genes$gene)
gwas_validated_genes<-read.csv('./processed_data/gwas_validated_genes.csv')
da_peaks_in_gwas <- readRDS('./processed_data/peaks_in_QTLs.rds')
gwas_validated_genes<-merge(gwas_validated_genes, da_peaks_in_gwas[!duplicated(da_peaks_in_gwas$QTL_id),c('QTL_id', 'QTL_no')], by='QTL_id')
##change gene annotation to match GEX with ATAC
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000105529", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"vgf-ENSDARG00000105529"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000091377", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"galn-ENSDARG00000091377"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000032126", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"scg5-ENSDARG00000032126"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000031649", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"cort-ENSDARG00000031649"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000087205", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"akt3b-ENSDARG00000087205"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000094526", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"ksr2-ENSDARG00000094526"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000016788", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"zeb1a-ENSDARG00000016788"
multi.combined[['ATAC']]@annotation[grepl("ENSDARG00000027933", multi.combined[['ATAC']]@annotation$gene_name),]$gene_name<-"glis1b-ENSDARG00000027933"
##find the links for each DEG with the related cell types
df_gene_peak_link <- c()
for(one_cluster in unique(de_target_genes$cluster)){
  if (one_cluster == '069'){next}
  temp_obj <- subset(multi.combined,subset=cluster==one_cluster)
  temp_obj <- LinkPeaks(
    object = temp_obj,
    peak.assay = "ATAC",
    expression.assay = "RNA",
    genes.use = gene_list
  )
  temp_link <- as.data.frame(temp_obj[['ATAC']]@links)
  if(dim(temp_link)[[1]]==0){next}
  temp_link$enriched <- ifelse(temp_link$peak %in% da_peaks_all[(da_peaks_all$cluster==one_cluster)&(da_peaks_all$p_val_adj<0.05),]$peak, 'y', 'n')
  temp_link$cluster <- one_cluster
  df_gene_peak_link <- rbind(df_gene_peak_link,temp_link)
}
df_gene_peak_link <- df_gene_peak_link[paste0(df_gene_peak_link$gene, '-', df_gene_peak_link$cluster) %in% paste0(de_target_genes$gene, '-', de_target_genes$cluster),]
Links(multi.combined[['ATAC']]) <- makeGRangesFromDataFrame(df_gene_peak_link,keep.extra.columns=TRUE)

##find start and end coordinates for DEnpg 
df_gene_peak_link$gene_strand <- sapply(df_gene_peak_link$gene, function(x)multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == x,]@strand@values[[1]])
df_gene_peak_link$gstart <- sapply(df_gene_peak_link$gene, function(x)min(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == x,]@ranges@start))
df_gene_peak_link$gend <- sapply(df_gene_peak_link$gene, function(x)max(as.data.frame(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == x,]@ranges)$end))
df_gene_peak_link$gene_start <- ifelse(df_gene_peak_link$gene_strand=='+', df_gene_peak_link$gstart, df_gene_peak_link$gend)
df_gene_peak_link$gene_end <- ifelse(df_gene_peak_link$gene_strand=='+', df_gene_peak_link$gend, df_gene_peak_link$gstart)
df_gene_peak_link$gstart <- NULL
df_gene_peak_link$gend <- NULL

##characterize the distance from CRE to each DEnpg TSS
cre_to_tss <- function(peak, gene_start){
  peak_mid_point = (as.integer(str_split_i(peak, '-', 2))+as.integer(str_split_i(peak, '-', 3)))/2
  distance = peak_mid_point-gene_start
  return(distance)
}
df_gene_peak_link$cre_distance <- mapply(cre_to_tss, df_gene_peak_link$peak, df_gene_peak_link$gene_start)

df_plot <- df_gene_peak_link[,c('peak', 'zscore','cre_distance', 'pvalue')] %>% distinct(peak,.keep_all = TRUE)
df_plot$relative_pos <- ifelse(df_plot$cre_distance<0, 'up', 'down')
df_plot$reg_effect <- ifelse(df_plot$zscore<0, 'neg', 'pos')
df_plot_temp <- as.data.frame.matrix(table(df_plot$relative_pos, df_plot$reg_effect))
df_plot_temp$total <- rowSums(df_plot_temp)
df_plot_temp <- df_plot_temp[c('up', 'down'), c('total', 'pos', 'neg')]
df_plot_new <- data.frame(
  category = rep(c('cat1','cat2','cat3'), each=2),
  group = rep(c('g1','g2'), times=3),
  value = unlist(df_plot_temp)
)

ggplot(df_plot_new, aes(x=group,y=value, fill = category)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.7), # Adjust width for overlap amount (0.7 means 30% overlap with default bar width 0.9)
    width = 0.9 # Adjust bar width
  ) +
  scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe"))+
  scale_x_discrete(labels = c('Up-CRE', 'Down-CRE'))+
  scale_y_continuous(limits=c(0, 100))+
  theme(axis.text.y = element_text(size=40), axis.text.x = element_text(size=40), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")

df_plot_new <- df_plot
df_plot_new$relative_pos <- factor(df_plot_new$relative_pos, levels = c("up", "down"))
ggplot(df_plot_new, aes(x = relative_pos, y = abs(cre_distance)/1000, fill=relative_pos)) +
  geom_violin()+
  scale_fill_manual(values=c("#6a7d97", "#8bbc83"))+
  geom_jitter(width = 0.2)+
  geom_boxplot(width = 0.1, fill = "white")+
  scale_x_discrete(labels = c('Up-CRE', 'Down-CRE'))+
  theme(axis.text.y = element_text(size=30), axis.text.x = element_text(size=30), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")

df_plot_new$reg_effect <- factor(df_plot_new$reg_effect, levels = c("pos", "neg"))
ggplot(df_plot_new, aes(x = reg_effect, y = abs(cre_distance)/1000, fill=reg_effect)) +
  geom_violin()+
  scale_fill_manual(values=c("#fed700", "#21b0fe"))+
  geom_jitter(width = 0.2)+
  geom_boxplot(width = 0.1, fill = "white")+
  scale_x_discrete(labels = c('Pos-CRE', 'Neg-CRE'))+
  theme(axis.text.y = element_text(size=30), axis.text.x = element_text(size=30), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")

saveRDS(df_gene_peak_link,'./processed_data/CRE_analysis/df_gene_peak_link_v2.rds')
#df_gene_peak_link <- readRDS('./processed_data/df_gene_peak_link.rds')
##find motifs enriched for peaks linked to DEnpgs
deg_peak_enriched_motifs <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = unique(df_gene_peak_link$peak)
)



## 3.5. find motif and TF shared by peaks linked to DEGs regardless of GWAS loci####
#1. find motifs for each peak
QTL_corr <- as.data.frame(read_excel(('./input_data/QTL_corr.xlsx')))
df_deg_peak_motif <- as.data.frame(multi.combined[['ATAC']]@motifs@data[unique(df_gene_peak_link$peak),])
df_deg_peak_motif$peak <- rownames(df_deg_peak_motif)
library(tidyr)
df_deg_peak_motif <- pivot_longer(
  data = df_deg_peak_motif,
  cols = colnames(df_deg_peak_motif)[-length(colnames(df_deg_peak_motif))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "motif", # Name for the new column holding the original column names
  values_to = "exist" # Name for the new column holding the values
)
df_plot <- df_deg_peak_motif
df_plot$peak_size <- as.numeric(str_split_i(df_plot$peak, "-",3))-as.numeric(str_split_i(df_plot$peak, "-",2))
df_plot <- df_plot[!duplicated(df_plot$peak),]
#2. find the tf gene for each motif
df_deg_peak_motif <- as.data.frame(df_deg_peak_motif[df_deg_peak_motif['exist']==TRUE,])
df_deg_peak_motif$tf_name <- sapply(df_deg_peak_motif$motif, function(i) multi.combined[['ATAC']]@motifs@motif.names[[i]])
df_deg_peak_motif <- merge(df_gene_peak_link, df_deg_peak_motif, by='peak')


#2.1 find the tf genes for cell-type specifically enriched motifs
motif_in_enriched_cres <- unique(df_deg_peak_motif[df_deg_peak_motif$peak %in% df_gene_peak_link[(df_gene_peak_link$enriched=='y')&(df_gene_peak_link$score>0),]$peak,'tf_name'])
tf_in_enriched_cres <- toupper(unique(str_split_i(unlist(strsplit(motif_in_enriched_cres, "::")), "[.]",1)))

#2.2 CRE feature data plot
##histgram of size of peaks linked to DEnpg
library(ggplot2)
ggplot(df_plot, aes(x=peak_size)) + geom_histogram(bins=20)+theme(axis.title = element_blank(), axis.text = element_text(size = 30))+ylim(0,50)

##histogram of number of motifs per peak
df_plot <- df_deg_peak_motif
df_plot <- as.data.frame(table(df_plot[!duplicated(paste0(df_plot$peak, "|",df_plot$tf_name)),]$peak))
ggplot(df_plot, aes(x=Freq)) + geom_histogram(bins=10)+theme(axis.title = element_blank(), axis.text = element_text(size = 30))

##assess the number and regulatory effects of CREs that are cell type specific vs. non-specific
temp_gene_list <- names(table(de_target_genes$gene)[table(de_target_genes$gene)>1])#find genes with DE in multiple CTs
temp_gene_list <- temp_gene_list[!temp_gene_list=='pyya-ENSDARG00000053449']#exclude gene pyya
#make a dataframe to plot: 
#column one (y) indicates whether it is a row for CT specific or non-specific
#column two indicates the mean pvalues for all CT specific or non-specific CREs linked to the gene listed in the last column 
#column three indicates the ratio of the two groups of CREs for the gene
df_plot <- c()
for(gene in temp_gene_list){
  
  df_temp <- df_deg_peak_motif[df_deg_peak_motif$gene==gene,]
  df_temp <- df_temp[!duplicated(paste0(df_temp$peak, "|", df_temp$cluster)),]
  spe_peak <- names(table(df_temp$peak)[table(df_temp$peak)==1])
  df_temp <- aggregate(df_temp$pvalue, list(df_temp$peak), FUN=mean)
  colnames(df_temp) <- c('peak', 'mean_pvalue')
  df_temp$cluster_specific <- ifelse(df_temp$peak %in% spe_peak, 'y', 'n')
  df_temp <- merge(aggregate(df_temp$mean_pvalue, list(df_temp$cluster_specific), FUN=mean), as.data.frame(table((df_temp$cluster_specific))/dim(df_temp)[1]), by.x="Group.1", by.y="Var1")
  df_temp$gene <- gene
  df_plot <- rbind(df_plot, df_temp)
}
library(paletteer)
p <- df_plot%>%
  ggplot(aes(Group.1, gene, size = Freq)) +
  geom_point(color=paletteer_c("viridis::plasma", 14)[15-rank(df_plot$x)]) +
  scale_y_discrete(label = sapply(unique(df_plot$gene),function(x)str_split_i(x, "-",1)))+
  scale_x_discrete(position="top", label = c('CT non-specific', 'CT specific'))+
  theme_bw()+NoLegend()+theme(axis.text = element_text(size = 12))
p$labels$x <- ""
p$labels$y <- ""
p 


#3. count popularity of tf genes
count_deg_peak_motif <- sort(table(df_deg_peak_motif[!duplicated(df_deg_peak_motif[c('gene', 'tf_name')]),]$tf_name))
#enriched_deg_tf <- count_deg_peak_motif[count_deg_peak_motif>quantile(count_deg_peak_motif, 0.5)]
enriched_deg_tf_gene <- toupper(unique(str_split_i(unlist(strsplit(names(count_deg_peak_motif), "::")), "[.]",1)))

#4. find zebrafish orthologues for the selected motif
enriched_deg_tf_gene <- bg_genes[bg_genes$human_symbol %in% enriched_deg_tf_gene,]
enriched_deg_tf_gene <- as.data.frame(enriched_deg_tf_gene)
enriched_deg_tf_gene$zebrafish_gene_id <- paste0(enriched_deg_tf_gene$zebrafish_symbol, '-', enriched_deg_tf_gene$zebrafish_ens)
#5. find the genomic coordinates for each tf gene
gene_corr <- function(gene_id){
  df_temp <- multi.combined[['ATAC']]@annotation[grepl(paste0(gene_id,'|',str_split_i(gene_id,'-',-1)), multi.combined[['ATAC']]@annotation$gene_name),]
  chr_no <- as.vector(df_temp@seqnames@values)
  df_temp <- as.data.frame(df_temp@ranges)
  start <- min(df_temp$start)
  end <- max(df_temp$end)
  return(paste0(chr_no, '-', start,'-',end))
}
enriched_deg_tf_gene$chr<- sapply(enriched_deg_tf_gene$zebrafish_gene_id, function(x)gene_corr(x))
enriched_deg_tf_gene$start <- sapply(enriched_deg_tf_gene$chr, function(x)str_split_i(x, '-',2))
enriched_deg_tf_gene$end <- sapply(enriched_deg_tf_gene$chr, function(x)str_split_i(x, '-',3))
enriched_deg_tf_gene$chr <- sapply(enriched_deg_tf_gene$chr, function(x)str_split_i(x, '-',1))
#6. find the QTL where each TF is located
gene_in_gwas_loci <- function(gene_chr, gene_start, gene_end){
  for (QTL_no in unique(QTL_corr$`QTL No.`)){
    QTL_chr <- unique(QTL_corr[QTL_corr$`QTL No.`==QTL_no, ]$chr)
    QTL_start <- unique(QTL_corr[QTL_corr$`QTL No.`==QTL_no, ]$QTL_start)
    QTL_end <- unique(QTL_corr[QTL_corr$`QTL No.`==QTL_no, ]$QTL_end)
    condition_one <- as.numeric(gene_start)>as.numeric(QTL_end)
    condition_two <- as.numeric(gene_end)<as.numeric(QTL_start)
    if (gene_chr==""){
      located_QTL=0
      break
      }
    if (as.numeric(QTL_chr)==as.numeric(gene_chr)){
      if(condition_one|condition_two){located_QTL=0}
      else{
        located_QTL=QTL_no
        break
        }
    }
    else{located_QTL=0}
  }
  return(located_QTL)
}

for(i in 1:dim(enriched_deg_tf_gene)[1]){
  gene_chr <- enriched_deg_tf_gene[i,12]
  gene_start <- enriched_deg_tf_gene[i,13]
  gene_end <- enriched_deg_tf_gene[i,14]
  enriched_deg_tf_gene[i, 'QTL_no'] <- gene_in_gwas_loci(gene_chr, gene_start, gene_end)
}
# zebrafish tf genes inside GWAS loci and regulate DEGnp
enriched_deg_tf_gene['zGWAS_tf'] <- ifelse(enriched_deg_tf_gene$QTL_no>0, 'y','n')
#saveRDS(enriched_deg_tf_gene, './processed_data/enriched_deg_tf_gene_v1.rds')
#enriched_deg_tf_gene<-readRDS('./processed_data/enriched_deg_tf_gene_v1.rds')

##check if other tf genes are inside GWAS loci
all_tf_gene <- toupper(unique(str_split_i(unlist(strsplit(unlist(multi.combined[['ATAC']]@motifs@motif.names), "[::]")),"[.]",1)))
all_tf_gene <- bg_genes[bg_genes$human_symbol %in% setdiff(all_tf_gene, enriched_deg_tf_gene$human_symbol),]
other_tf_gene <- all_tf_gene[all_tf_gene$human_symbol %notin% enriched_deg_tf_gene$human_symbol,]


df_deg_peak_motif$tf_in_GWAS <- sapply(df_deg_peak_motif$tf_name, function(x)intersect(toupper(unique(str_split_i(unlist(strsplit(x, "::")), "[.]",1))), unique(enriched_deg_tf_gene[enriched_deg_tf_gene$QTL>0,]$human_symbol)))
df_deg_peak_motif$tf_in_GWAS <- sapply(df_deg_peak_motif$tf_in_GWAS, function(x)x[1])
#saveRDS(df_deg_peak_motif, './processed_data/df_deg_peak_motif_v1.rds')
#df_deg_peak_motif <- readRDS('./processed_data/CRE_analysis/df_deg_peak_motif_v1.rds')
#df_deg_peak_motif_gwas <- df_deg_peak_motif[!is.na(df_deg_peak_motif$tf_in_GWAS),]
#saveRDS(df_deg_peak_motif_gwas, './processed_data/CRE_analysis/df_deg_peak_motif_gwas_v1.rds')



#output a data frame with pairs of gwas motifs and DEnpgs in human version for analysis in 

##output 1: with all motifs from all linked CREs
df_temp <- df_deg_peak_motif_gwas[,c('gene', 'motif')]
df_temp['zebrafish_ens'] <- sapply(df_temp$gene, function(x)str_split_i(x, '-',2))
df_temp['label'] <- paste0(df_temp$gene, "|",df_temp$motif)
df_temp <- df_temp[!duplicated(df_temp$label),]
df_temp['label'] <- NULL
df_temp <- merge(df_temp, bg_genes[,c('zebrafish_ens', 'human_ens', 'human_symbol')], by='zebrafish_ens')
#saveRDS(df_temp, '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/motif/DEnpgTF_motif_pairs.rds')

##output 2: with all motifs only from cell type enriched CREs with enhancer activities(zscore>0)
df_temp <- df_deg_peak_motif_gwas[(df_deg_peak_motif_gwas$enriched=='y')&(df_deg_peak_motif_gwas$score>0),c('gene', 'motif')]
df_temp['zebrafish_ens'] <- sapply(df_temp$gene, function(x)str_split_i(x, '-',2))
df_temp['label'] <- paste0(df_temp$gene, "|",df_temp$motif)
df_temp <- df_temp[!duplicated(df_temp$label),]
df_temp['label'] <- NULL
df_temp <- merge(df_temp, bg_genes[,c('zebrafish_ens', 'human_ens', 'human_symbol')], by='zebrafish_ens')
saveRDS(df_temp, '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/motif/DEnpg_motif_pairs_ctecre_v1.rds')
df_temp <- readRDS('/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/motif/DEnpg_motif_pairs_ctecre_v1.rds')

write.csv(bg_genes[bg_genes$human_symbol %in% unique(df_deg_peak_motif_gwas$tf_in_GWAS),c('human_symbol', 'human_ens')], '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/motif/DEnpgTFs.csv', row.names = FALSE)
tf_count <- c()
for(tf_gene in unique(df_deg_peak_motif_gwas$tf_in_GWAS)){
  tf_count[tf_gene] <-length(unique(df_deg_peak_motif_gwas[df_deg_peak_motif_gwas$tf_in_GWAS==tf_gene,]$gene))
}

#7. find genomic coordinates of motifs
find_motif_corr <- function(target_motif, target_peak){
  df_temp <- as.data.frame(multi.combined[['ATAC']]@motifs@positions[[target_motif]])
  motif_corr <- df_temp[(df_temp$seqnames==str_split_i(target_peak, '-',1))&(df_temp$start>=str_split_i(target_peak, '-',2))&(df_temp$end<=str_split_i(target_peak, '-',3)),]
  motif_strand <- motif_corr$strand
  motif_corr <- paste0(motif_corr$start, ":", motif_corr$end)
  return(c(paste(motif_corr, collapse = '|'), paste(motif_strand, collapse = '|')))
}
df_deg_peak_motif_gwas<-readRDS('./processed_data/df_deg_peak_motif_gwas_v1.rds')
for(i in 1:dim(df_deg_peak_motif_gwas)[1]){
  target_motif <- df_deg_peak_motif_gwas[i, 'motif']
  target_peak <- df_deg_peak_motif_gwas[i, 'peak']
  df_deg_peak_motif_gwas[i, 'tfbs_corr'] <- find_motif_corr(target_motif, target_peak)[1]
  df_deg_peak_motif_gwas[i, 'strand'] <- find_motif_corr(target_motif, target_peak)[2]
}
#saveRDS(df_deg_peak_motif_gwas, './processed_data/df_deg_peak_motif_gwas_v2.rds')

tfbs_corr_list <- mapply(function(x,y)(paste0(y,"-",unlist(strsplit(x, "|", fixed=TRUE)))), df_deg_peak_motif_gwas$tfbs_corr,df_deg_peak_motif_gwas$seqnames)
tfbs_corr_list <- unique(unlist(tfbs_corr_list))

#8. find overlapping motifs
overlap_tf_list <- vector(length = length(unique(df_deg_peak_motif_gwas$seqnames)), mode='list')
names(overlap_tf_list) <- unique(df_deg_peak_motif_gwas$seqnames)
overlap_tfbs_list <-  vector(length = length(unique(df_deg_peak_motif_gwas$seqnames)), mode='list')
names(overlap_tfbs_list) <- unique(df_deg_peak_motif_gwas$seqnames)
for (chr_no in unique(df_deg_peak_motif_gwas$seqnames)){
  tfbs_list <- c()
  df_temp <- df_deg_peak_motif_gwas[df_deg_peak_motif_gwas$seqnames==chr_no,]
  for (tfbs in df_temp$tfbs_corr){
    tfbs <- unlist(strsplit(tfbs, "|", fixed=TRUE))
    tfbs_list <- c(tfbs_list, tfbs)
  }
  if(length(unique(tfbs_list))<2){next}
  overlap_tfbs_list[[chr_no]] <- c()
  for (i in 1:(length(unique(tfbs_list))-1)){
    print('test')
    tfbs1 <- unique(tfbs_list)[[i]]
    tfbs1_start <- as.numeric(str_split_i(tfbs1, ":",1))
    tfbs1_end <- as.numeric(str_split_i(tfbs1, ":",2))
    for (j in (i+1): length(unique(tfbs_list))){
      tfbs2 <- unique(tfbs_list)[[j]]
      tfbs2_start <- as.numeric(str_split_i(tfbs2, ":",1))
      tfbs2_end <- as.numeric(str_split_i(tfbs2, ":",2))
      if((tfbs1_start>tfbs2_end)|(tfbs1_end<tfbs2_start)){next}
      else{
        
        tf_pair <- unique(df_temp[grepl(paste0(tfbs1, "|", tfbs2), df_temp$motif_corr),]$tf_name)
        tf_pair <- paste(tf_pair, collapse = '|')
        overlap_tf_list[[chr_no]] <- c(overlap_tf_list[[chr_no]], tf_pair)
        if (tf_pair %in% names(overlap_tfbs_list[[chr_no]])){
          overlap_tfbs_list[[chr_no]][[tf_pair]] <- c(overlap_tfbs_list[[chr_no]][[tf_pair]], paste0(tfbs1, "|", tfbs2))
        }
        else(overlap_tfbs_list[[chr_no]][[tf_pair]] <- c(paste0(tfbs1, "|", tfbs2)))
        #overlap_tfbs_list[[chr_no]] <- c(overlap_tfbs_list[[chr_no]], paste0(tfbs1, "|", tfbs2))
        }
    }
  }
}
overlap_tfbs_list <- sapply(names(overlap_tf_list), function(x)paste0(overlap_tf_list[[x]], "-", overlap_tfbs_list[[x]]))
df_temp <- data.frame(matrix(NA,    # Create empty data frame
                             ncol = length(unique(unlist(strsplit(unlist(overlap_tf_list), "|", fixed=TRUE)))),
                             nrow = length(unique(unlist(strsplit(unlist(overlap_tf_list), "|", fixed=TRUE))))))
colnames(df_temp) <- unique(unlist(strsplit(unlist(overlap_tf_list), "|", fixed=TRUE)))
rownames(df_temp) <- unique(unlist(strsplit(unlist(overlap_tf_list), "|", fixed=TRUE)))

##9. plot Motif PWM
MotifPlot(
  object = multi.combined,
  assay = "ATAC",
  motifs = c("MA0488.1", "MA0103.3", "MA0497.1", "MA1558.1")
)

##10. plot TF footprint
selected_regions <- unique(df_deg_peak_motif[df_deg_peak_motif$tf_name=='MEF2C',]$peak)
test_obj <- Footprint(
  subset(multi.combined, subset=cluster %in% c("001","005", '003')),
  assay="ATAC",
  #motif.name = c("MEF2C"),
  regions = multi.combined[['ATAC']]@ranges[multi.combined[['ATAC']]@ranges=='19:19613900-19615032',],
  genome = BSgenome.Drerio.UCSC.danRer11,
  key=c("MEF2C"),
  in.peaks=TRUE
)
Idents(test_obj) <- 'class'
p<-PlotFootprint(test_obj, features = c("MEF2C"), assay='ATAC', show.expected = TRUE)
p[[1]][[1]] <- p[[1]][[1]]+scale_color_manual(values = c("blue", "red", 'green', 'black','yellow'))
p
p + patchwork::plot_layout(ncol = 1)

#11. heatmap of TFBS-gene links count (depreciated)####
df_temp <- data.frame(matrix(NA,    # Create empty data frame
                          ncol = length(unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]),
                          nrow = length(unique(df_deg_peak_motif$gene))))
colnames(df_temp) <- unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]
rownames(df_temp) <- unique(df_deg_peak_motif$gene)
for(gene in rownames(df_temp)){
  for(tf in colnames(df_temp)){
    df_temp[gene, tf]=length(unique(df_deg_peak_motif_gwas[(df_deg_peak_motif_gwas$gene == gene)&(df_deg_peak_motif_gwas$tf_in_GWAS == tf),]$cluster))
  }
}
df_temp<-df_temp[names(sort(rowSums(df_temp), decreasing=TRUE)), tail(enriched_deg_tf_gene[order(enriched_deg_tf_gene$QTL_no),]$human_symbol,10)]
p<-heatmaply(df_temp,
             width=1100, height=600,
             dendrogram = 'none',show_dendrogram = c(FALSE, TRUE),
             showticklabels=TRUE,grid_gap = 0.5,
             colors = c('#EBE0D9', as.vector(paletteer_c("grDevices::Geyser", 30))[25:30]),
             limits = c(0,8),
             margins = c(0,0,10,0),colorbar_xanchor='middle',colorbar_yanchor='top',
             colorbar_xpos=1.0, colorbar_ypos=1.2,plot_method="plotly",colorbar_thickness=20,colorbar_len=0.2
             #ColSideColors = col_colors, 
             #RowSideColors = c(rep('#60ddc8',163),rep('#dd6075',91)),
             #subplot_heights=c(0.02,0.98),subplot_widths=c(0.98,0.02)
)%>%layout(xaxis = list(side = "top"))
p$x$layout$showlegend<-FALSE
p$x$layout$xaxis$tickangle <- 0
p$x$layout$xaxis$tickfont$size <- 20
p$x$layout$yaxis$tickfont$size <- 20
p$x$layout$yaxis$ticktext<-sapply(p$x$layout$yaxis$ticktext, function(x)str_split_i(x, '-',1))
p

#12. Dotmap of TFBS-gene links combined p-value and log2FC of gene expression####
#12.1 compute combined pvalue for each TF-gene link
library(poolr)
df_link_pval <- data.frame(matrix(NA,    # Create empty data frame
                             ncol = length(unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]),
                             nrow = length(unique(df_deg_peak_motif$gene))))
colnames(df_link_pval) <- unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]
rownames(df_link_pval) <- unique(df_deg_peak_motif$gene)
for(gene in rownames(df_link_pval)){
  for(tf in colnames(df_link_pval)){
    df_temp <- df_deg_peak_motif_gwas[(df_deg_peak_motif_gwas$gene==gene)&(df_deg_peak_motif_gwas$tf_in_GWAS==tf), ]
    if (dim(df_temp)[1]==0){df_link_pval[gene, tf]=1}
    else{
      df_temp <- df_temp[!duplicated(paste0(df_temp$peak, "|",df_temp$cluster)),]
      df_link_pval[gene, tf]= fisher(df_temp$pvalue, adjust = "none",size = 10000, side = 2, nearpd = TRUE)[[1]]
    }
  }
}
df_link_pval<- df_link_pval[,tail(enriched_deg_tf_gene[order(enriched_deg_tf_gene$QTL_no),]$human_symbol,13)]
gene_order_temp <- names(sort(rowMeans(df_link_pval),decreasing=TRUE))
df_link_pval$gene <- rownames(df_link_pval)
#saveRDS(df_link_pval, './processed_data/df_link_pval_DEnpgs_v1.rds')
df_link_pval<-pivot_longer(
  data = df_link_pval,
  cols = colnames(df_link_pval)[-length(colnames(df_link_pval))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "tf", # Name for the new column holding the original column names
  values_to = "combined_pval"
)


#12.2 compute absolute log2FC for each TF-gene link 
link_gex_fc <- function(target_gene, target_peak, cluster){
  cells <- colnames(subset(multi.combined, subset=cluster==cluster))
  atac_counts <- multi.combined[['ATAC']]@counts[target_peak,cells]
  active_cells <- names(atac_counts[atac_counts>0])
  silent_cells <- names(atac_counts[atac_counts==0])
  active_cells_exp <- multi.combined[['RNA']]$counts[target_gene, active_cells]
  silent_cells_exp <- multi.combined[['RNA']]$counts[target_gene, silent_cells]
  res <- c()
  res[['active_cells_exp']] <- active_cells_exp
  res[['silent_cells_exp']] <- silent_cells_exp
  res[['log2FC']] <- log(mean(active_cells_exp)/mean(silent_cells_exp))
  return (res[['log2FC']])
}


df_deg_peak_motif_gwas$log2FC_exp_link <- mapply(function(target_gene, target_peak, cluster)link_gex_fc(target_gene, target_peak, cluster), df_deg_peak_motif_gwas$gene, df_deg_peak_motif_gwas$peak, df_deg_peak_motif_gwas$cluster)
#saveRDS(df_deg_peak_motif_gwas, './processed_data/df_deg_peak_motif_gwas_v1.rds')
df_link_log2fc <- data.frame(matrix(NA,    # Create empty data frame
                                  ncol = length(unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]),
                                  nrow = length(unique(df_deg_peak_motif$gene))))
colnames(df_link_log2fc) <- unique(df_deg_peak_motif$tf_in_GWAS)[!is.na(unique(df_deg_peak_motif$tf_in_GWAS))]
rownames(df_link_log2fc) <- unique(df_deg_peak_motif$gene)

for(gene in rownames(df_link_log2fc)){
  for(tf in colnames(df_link_log2fc)){
    df_temp <- df_deg_peak_motif_gwas[(df_deg_peak_motif_gwas$gene==gene)&(df_deg_peak_motif_gwas$tf_in_GWAS==tf), ]
    if (dim(df_temp)[1]==0){df_link_log2fc[gene, tf]=0}
    else{
      df_temp <- df_temp[!duplicated(paste0(df_temp$peak, "|",df_temp$cluster)),]
      df_link_log2fc[gene, tf]= mean(abs(df_temp$log2FC_exp_link))
    }
  }
}
df_link_log2fc<- df_link_log2fc[,tail(enriched_deg_tf_gene[order(enriched_deg_tf_gene$QTL_no),]$human_symbol,13)]
df_link_log2fc$gene <- rownames(df_link_log2fc)
#saveRDS(df_link_log2fc, './processed_data/df_link_log2fc_DEnpgs_v1.rds')
df_link_log2fc<-pivot_longer(
  data = df_link_log2fc,
  cols = colnames(df_link_log2fc)[-length(colnames(df_link_log2fc))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "tf", # Name for the new column holding the original column names
  values_to = "log2fc"
)

#12.3 plot the log2fc and pval for each TF-gene link
df_plot <- cbind(df_link_log2fc, df_link_pval)
df_plot <- df_plot[c('gene', 'tf', 'log2fc','combined_pval')]
df_plot$size <- ifelse(df_plot$log2fc==0, NA, df_plot$log2fc)
library(ggthemes)
library(dplyr)
library(forcats)
p <- df_plot%>%
  mutate(tf = fct_relevel(tf, tail(enriched_deg_tf_gene[order(enriched_deg_tf_gene$QTL_no),]$human_symbol,13))) %>%
  mutate(gene = fct_relevel(gene, gene_order_temp)) %>%
  ggplot(aes(tf, gene, size = size)) +
  geom_point(color=paletteer_c("viridis::plasma", 185)[180-rank(df_plot$combined_pval)]) +
  scale_y_discrete(label = sapply(gene_order_temp,function(x)str_split_i(x, "-",1)))+
  scale_x_discrete(position="top")+
  theme_bw()+NoLegend()+theme(axis.text = element_text(size = 12))
p$labels$x <- ""
p$labels$y <- ""
p
#13. igraph network of TF to gene links
df_network <- c()
for (tf in colnames(df_temp)){
  interactions = data.frame(
    TF_Name = rep(tf, length(rownames(df_temp[df_temp[[tf]]>0,]))),
    Target_Gene = str_split_i(rownames(df_temp[df_temp[[tf]]>0,]), "-ENSDARG", 1)
  )
  df_network = rbind(df_network, interactions)
}

df_network <- graph_from_data_frame(d = df_network, directed = TRUE)
plot(x = df_network, layout=layout.random, main="fruchterman.reingold")


##14. visualize linkage
target_gene <- 'npy-ENSDARG00000036222'
#target_peak <- '15-36135330-36136605'
#cells <- colnames(subset(multi.combined, subset=cluster=='005'))
#atac_counts <- multi.combined[['ATAC']]@counts[target_peak,cells]
#exp_counts <- multi.combined[['RNA']]$counts[target_gene, cells]
#multi.combined[['temp_class']]<-ifelse(colnames(multi.combined) %in% names(atac_counts[atac_counts>0]), 'active_cells', 
                                       #ifelse(colnames(multi.combined) %in% names(atac_counts[atac_counts==0]), 'silent_cells', 'background')
#)
df_plot<-df_gene_peak_link[(df_gene_peak_link$gene==target_gene)&(df_gene_peak_link$cluster %in% c("004", "024")),]
coor_selected<-sort(df_plot[order(df_plot$zscore, decreasing=T),]$peak)
coor_selected<-unique(sort(coor_selected))
chr_no <- str_split_i(coor_selected[[1]],"-",1)
target_peak_start <- min(sapply(coor_selected, function(x)as.numeric(str_split_i(coor_selected,"-",2))))
target_peak_end <- max(sapply(coor_selected, function(x)as.numeric(str_split_i(coor_selected,"-",3))))
gene_start <- min(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges@start)
gene_end <-max(as.data.frame(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges)$end)
coor_start <- min(target_peak_start, gene_start)-1000
coor_end <- max(target_peak_end, gene_end)+1000
#Idents(multi.combined) <- 'temp_class'
Idents(multi.combined) <- 'cluster'
p <- CoveragePlot(
  object = multi.combined,
  features = target_gene,
  expression.assay = "RNA",
  region = "19-19614010-19614224",
  #region = paste(chr_no, as.character(coor_start), as.character(coor_end), sep="-"),
  assay = 'ATAC',
  #region.highlight = multi.combined[['ATAC']]@ranges[grepl("20140084-20141067|20114846-20115647", multi.combined[['ATAC']]@ranges@ranges),],
  #region.highlight = multi.combined[['ATAC']]@ranges[grepl(paste(sapply(coor_selected, function(x)str_split_fixed(x, '-',2)[2]),collapse = "|"), multi.combined[['ATAC']]@ranges@ranges),],
  #idents=c('active_cells','silent_cells', 'background')
  #idents=unique(df_deg_peak_motif_gwas$cluster)
  idents=c("004", "024")
)
p[[1]]<-p[[1]]+plot_layout(height=c(8,2)) ##resize the ratio of each panel
p[[1]][[1]] <- p[[1]][[1]]+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())+labs(y="")
p#scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe"))+labs(y="")+

#p[[1]][[2]] <- p[[1]][[2]]+
  #scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe"))+labs(y="")+
  #theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p[[1]][[2]][[1]] <- p[[1]][[2]][[1]]+labs(y="")+theme(axis.text.x.top = element_blank(), axis.ticks.x.top = element_blank())##remove gene name for the gene expression panel
p[[1]][[3]][[1]]$layers[[4]] <- NULL #remove gene annotation name
p[[1]][[3]] <- p[[1]][[3]]+labs(x="") #remove x axis title
p[[1]][[3]] <- p[[1]][[3]]+plot_layout(height=c(4,2,4))
p




## 3.6 find GWAS loci related regulatory network####
## 3.6.1. Bridges GWAS loci with snDEGs####
#find links for KO validated GWAS genes and tf genes inside GWAS loci and regulate snDEGnp genes
df_gwas_gene_peak_link <- c()
temp_gene_list <- c(gwas_validated_genes$zebrafish_gene_id, enriched_deg_tf_gene[enriched_deg_tf_gene$zGWAS_tf=='y',]$zebrafish_gene_id)
for(one_cluster in unique(de_target_genes$cluster)){
  if (one_cluster == '069'){next}
  temp_obj <- subset(multi.combined,subset=cluster==one_cluster)
  temp_obj <- LinkPeaks(
    object = temp_obj,
    peak.assay = "ATAC",
    expression.assay = "RNA",
    genes.use = temp_gene_list
  )
  temp_link <- as.data.frame(temp_obj[['ATAC']]@links)
  if(dim(temp_link)[[1]]==0){next}
  temp_link$enriched <- ifelse(temp_link$peak %in% da_peaks_all[(da_peaks_all$cluster==one_cluster)&(da_peaks_all$p_val_adj<0.05),]$peak, 'y', 'n')
  temp_link$cluster <- one_cluster
  df_gwas_gene_peak_link <- rbind(df_gwas_gene_peak_link,temp_link)
}
df_gwas_gene_peak_link['ko_validated'] <-ifelse(df_gwas_gene_peak_link$gene %in% gwas_validated_genes$zebrafish_gene_id, 'y', 'n')
df_gwas_gene_peak_link['DEGnp_tf'] <-ifelse(df_gwas_gene_peak_link$gene %in% enriched_deg_tf_gene[enriched_deg_tf_gene$zGWAS_tf=='y',]$zebrafish_gene_id, 'y', 'n')

## find peaks inside gwas loci linking to KO validated genes or DEGnp regulating tf genes inside gwas loci  
da_peaks_in_gwas <- readRDS('./processed_data/peaks_in_QTLs.rds')
df_gwas_gene_peak_link['GWAS_peak'] <-ifelse(df_gwas_gene_peak_link$peak %in% da_peaks_in_gwas$rownames, 'y', 'n')
#saveRDS(df_gwas_gene_peak_link, './processed_data/df_gwas_gene_peak_link_v1.rds')
#df_gwas_gene_peak_link<-readRDS('./processed_data/df_gwas_gene_peak_link_v1.rds')

## find enriched motif for all identified peaks inside GWAS loci
#divide the peaks into two groups using the median of max_gwas_p
df_temp <- da_peaks_in_gwas[!is.na(da_peaks_in_gwas$max_gwas_p),]
df_temp <- df_temp[order(df_temp$max_gwas_p, decreasing=T),]
df_temp <- df_temp[!duplicated(df_temp$rownames),]
#Violin plot the two groups of peaks
df_temp$dot_color <- ifelse(df_temp$max_gwas_p>quantile(df_temp$max_gwas_p, 0.5), '#855000', '#aacdcd')
df_temp[df_temp$max_gwas_p>6.81,]$dot_color <- "#ff9f0f"
p<-ggplot(data = df_temp, aes(y = max_gwas_p, x=1)) +
  geom_violin()+theme_classic()+geom_jitter(shape=16, position=position_jitter(0.2),color=df_temp$dot_color, size=2)+
  theme(axis.line.x = element_blank(), axis.title=element_blank(),axis.text=element_text(size=30),axis.ticks.x = element_blank(),axis.text.x = element_blank())+
  geom_boxplot(width=0.1)+scale_y_continuous(breaks=seq(0,15,5), limits = c(0,10))
p$labels$x <- ""
p$labels$y <- ""
p

#Find motifs enriched specifically by the peaks with max_gwas_p above the median
peak1 <- df_temp[df_temp$max_gwas_p>quantile(df_temp$max_gwas_p, 0.5), ]$rownames
peak2 <- df_temp[df_temp$max_gwas_p<quantile(df_temp$max_gwas_p, 0.5), ]$rownames
peak1_ermf <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = peak1
)

peak2_ermf <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = peak2
)
selected_mf <- intersect(setdiff(peak1_ermf[peak1_ermf$p.adjust<0.05,]$motif.name, peak2_ermf[peak2_ermf$p.adjust<0.05,]$motif.name), df_plot[df_plot$p.adjust<0.05,]$motif.name)

#Find motifs enriched by all the peaks
gwas_peak_enriched_motifs <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = unique(da_peaks_in_gwas$rownames)
)

test <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = c("5-47683385-48760209")
)

test <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = unique(da_peaks_in_gwas[da_peaks_in_gwas$QTL_no %in% c(10,13,15,16,23,30,33),]$rownames)
) 

## find which of the peaks inside GWAS loci is each motif located
df_gwas_peak_motif <- as.data.frame(multi.combined[['ATAC']]@motifs@data[unique(da_peaks_in_gwas$rownames),])
df_gwas_peak_motif$peak <- rownames(df_gwas_peak_motif)
df_gwas_peak_motif <- pivot_longer(
  data = df_gwas_peak_motif,
  cols = colnames(df_gwas_peak_motif)[-length(colnames(df_gwas_peak_motif))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "motif", # Name for the new column holding the original column names
  values_to = "exist" # Name for the new column holding the values
)

df_gwas_peak_motif <- as.data.frame(df_gwas_peak_motif[df_gwas_peak_motif['exist']==TRUE,])
df_gwas_peak_motif$tf_name <- sapply(df_gwas_peak_motif$motif, function(i) multi.combined[['ATAC']]@motifs@motif.names[[i]])

for(i in 1:dim(df_gwas_peak_motif)[1]){
  target_motif <- df_gwas_peak_motif[i, 'motif']
  target_peak <- df_gwas_peak_motif[i, 'peak']
  df_gwas_peak_motif[i, 'tfbs_corr'] <- find_motif_corr(target_motif, target_peak)[1]
  df_gwas_peak_motif[i, 'strand'] <- find_motif_corr(target_motif, target_peak)[2]
}
df_gwas_peak_motif$gwas_peak_enriched <- ifelse(df_gwas_peak_motif$tf_name %in% gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05, ]$motif.name, 'y', 'n')

saveRDS(df_gwas_peak_motif, 'HiTF_motif_corr_v2.rds')
df_gwas_peak_motif<-readRDS('./processed_data/HiTF_motif_corr_v2.rds')

## output DEnpgTFs and their motifs
df_temp <- df_gwas_peak_motif[df_gwas_peak_motif$motif %in% gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05,]$motif,]
df_temp <- merge(df_temp[,c('peak', 'motif', 'tf_name')], df_gwas_gene_peak_link[,c('gene', 'peak', 'DEGnp_tf')], by='peak')
df_temp <- df_temp[df_temp$DEGnp_tf=='y',]
df_temp <- df_temp[!duplicated(paste0(df_temp$motif,'|', df_temp$gene)),]
df_temp$zebrafish_ens <- sapply(df_temp$gene, function(x)str_split_i(x, '-',2))
df_temp <- merge(df_temp, bg_genes[,c('zebrafish_ens', 'human_symbol', 'human_ens')], by='zebrafish_ens')
df_temp <- df_temp[,c('motif', 'tf_name', 'human_symbol', 'human_ens')]
saveRDS(df_temp, '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/motif/DEnpgTF_motif_pairs.rds')

#Dot Plot of enriched motif for TF
## find number of DEnpgs each HiTF is linking to
count_TF_per_HiTF <- function(HiTF){
  df_temp <- df_gwas_gene_peak_link[df_gwas_gene_peak_link$peak %in% df_gwas_peak_motif[df_gwas_peak_motif$tf_name==HiTF, ]$peak,]
  df_temp <- df_temp[df_temp$DEGnp_tf=='y',]
  return(length(unique(df_temp$gene)))
}
df_plot <- gwas_peak_enriched_motifs
colors <- c("#003f5c","#58508d","#8a508f","#bc5090","#de5a79","#ff6361","#ff8531","#ffa600")
df_plot$linked_tf_no <- sapply(df_plot$motif.name, function(x)count_TF_per_HiTF(x))
df_plot$color <- sapply(df_plot$linked_tf_no, function(x)colors[x])
df_plot[df_plot$p.adjust>0.05,]$color <- '#d1dbe4'
df_plot$log10P <- log(df_plot$p.adjust,10)*(-1)
p<-ggplot(df_plot, aes(x=fold.enrichment, y=log10P)) +
  geom_point(shape=16, size=4, color=df_plot$color)+theme_classic()+xlim(0.5,2)+
  scale_y_continuous(breaks=seq(0,10,5), limits = c(0,10))+
  theme(axis.text=element_text(size=20))
p$labels$x <- ""
p$labels$y <- ""
p



## find peaks inside GWAS loci harboring enriched motifs
selected_peaks <- unique(df_gwas_peak_motif[df_gwas_peak_motif$tf_name %in% gwas_peak_enriched_motifs$motif.name, ]$peak)
df_temp <- df_gwas_gene_peak_link[(df_gwas_gene_peak_link$peak %in% selected_peaks)&(df_gwas_gene_peak_link$DEGnp_tf == 'y')&(df_gwas_gene_peak_link$GWAS_peak == 'y'), ]
##compute log2FC of gene expression for each linkage
df_temp$log2FC_exp_link <- mapply(function(target_gene, target_peak, cluster)link_gex_fc(target_gene, target_peak, cluster), df_temp$gene, df_temp$peak, df_temp$cluster)
df_temp<- merge(df_temp, df_gwas_peak_motif[df_gwas_peak_motif$tf_name %in% gwas_peak_enriched_motifs$motif.name, ], by='peak')
df_temp <- df_temp[df_temp$tf_name %in% unique(gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05,]$motif.name),]
#saveRDS(df_temp, './processed_data/log2FC_tf_on_gwas_validated_gene.rds')
#df_temp <- readRDS('./processed_data/log2FC_tf_on_gwas_validated_gene.rds')
df_link_log2fc <- data.frame(matrix(NA,    # Create empty data frame
                                    ncol = length(unique(df_temp$tf_name)),
                                    nrow = length(unique(df_temp$gene))))
colnames(df_link_log2fc) <- unique(df_temp$tf_name)
rownames(df_link_log2fc) <- unique(df_temp$gene)

temp_gene_list <- bg_genes[bg_genes$zebrafish_ens %in% sapply(unique(df_link_log2fc$gene), function(x)str_split_i(x, "-",2)), ]$human_symbol
intersect(temp_gene_list, ptsd_genes)
for(gene in rownames(df_link_log2fc)){
  for(tf in colnames(df_link_log2fc)){
    df <- df_temp[(df_temp$gene==gene)&(df_temp$tf_name==tf), ]
    if (dim(df)[1]==0){df_link_log2fc[gene, tf]=0}
    else{
      df <- df[!duplicated(paste0(df$peak, "|",df$cluster)),]
      df_link_log2fc[gene, tf]= mean(abs(df$log2FC_exp_link))
    }
  }
}
df_link_log2fc$gene <- rownames(df_link_log2fc)
df_link_log2fc<-pivot_longer(
  data = df_link_log2fc,
  cols = colnames(df_link_log2fc)[-length(colnames(df_link_log2fc))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "tf", # Name for the new column holding the original column names
  values_to = "log2fc"
)
##compute combined pvalue of gene expression for each linkage
selected_peaks <- unique(df_gwas_peak_motif[df_gwas_peak_motif$tf_name %in% gwas_peak_enriched_motifs$motif.name, ]$peak)
df_temp <- df_gwas_gene_peak_link[(df_gwas_gene_peak_link$peak %in% selected_peaks)&(df_gwas_gene_peak_link$DEGnp_tf == 'y')&(df_gwas_gene_peak_link$GWAS_peak == 'y'), ]
df_temp<- merge(df_temp, df_gwas_peak_motif[df_gwas_peak_motif$tf_name %in% gwas_peak_enriched_motifs$motif.name, ], by='peak')
df_temp <- df_temp[df_temp$tf_name %in% unique(gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05,]$motif.name),]
df_link_pval <- data.frame(matrix(NA,    # Create empty data frame
                                  ncol = length(unique(df_temp$tf_name)),
                                  nrow = length(unique(df_temp$gene))))
colnames(df_link_pval) <- unique(df_temp$tf_name)
rownames(df_link_pval) <- unique(df_temp$gene)
for(gene in rownames(df_link_pval)){
  for(tf in colnames(df_link_pval)){
    df <- df_temp[(df_temp$gene==gene)&(df_temp$tf_name==tf), ]
    if (dim(df)[1]==0){df_link_pval[gene, tf]=1}
    else{
      df <- df[!duplicated(paste0(df$peak, "|",df$cluster)),]
      df_link_pval[gene, tf]= fisher(df$pvalue, adjust = "none",size = 10000, side = 2, nearpd = TRUE)[[1]]
    }
  }
}
df_link_pval$gene <- rownames(df_link_pval)
df_link_pval<-pivot_longer(
  data = df_link_pval,
  cols = colnames(df_link_pval)[-length(colnames(df_link_pval))], # Specify columns to pivot OR use a range (e.g., col_start:col_end) OR use -column_to_exclude
  names_to = "tf", # Name for the new column holding the original column names
  values_to = "combined_pval"
)


df_plot <- cbind(df_link_log2fc, df_link_pval)
df_plot <- df_plot[c('gene', 'tf', 'log2fc','combined_pval')]
df_plot$size <- ifelse((df_plot$log2fc==0|df_plot$combined_pval>0.05), NA, df_plot$log2fc)
#df_plot <- df_plot[df_plot$tf %in% selected_mf, ]
tf_clusters <- read_csv('./processed_data/gwas_peak_enriched_tf_clusters.csv')
df_plot <- df_plot[df_plot$tf %in% gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05, ]$motif.name, ]


col_order <- aggregate(df_plot$log2fc, list(df_plot$tf), FUN=mean)
col_order <- col_order[order(col_order$x, decreasing =TRUE),'Group.1']
row_order <- aggregate(df_plot$log2fc, list(df_plot$gene), FUN=mean)
row_order <- row_order[order(row_order$x, decreasing =F),'Group.1']
library(ggthemes)
df_plot <- df_plot[df_plot$tf %in% col_order[1:5], ]
p <- df_plot%>%
  #mutate(tf = fct_relevel(tf, selected_mf)) %>%
  mutate(tf = fct_relevel(tf, col_order[1:5])) %>%
  mutate(gene = fct_relevel(gene, row_order))%>%
  ggplot(aes(tf, gene, size = size)) +
  geom_point(color=paletteer_c("viridis::plasma", length(df_plot$combined_pval))[length(df_plot$combined_pval)-rank(df_plot$combined_pval)]) +
  scale_y_discrete(label = sapply(gene_order_temp,function(x)str_split_i(x, "-",1)))+
  scale_x_discrete(position="top")+
  theme_bw()+NoLegend()+theme(axis.text = element_text(size = 30))
p$labels$x <- ""
p$labels$y <- ""
p



##output enriched tf of peaks inside GWAS for PPI using STRING web app
tf_temp <- gwas_peak_enriched_motifs[gwas_peak_enriched_motifs$p.adjust<0.05, ]$motif.name
write_csv(as.data.frame(unique(bg_genes[bg_genes$human_symbol %in% unlist(str_split(tf_temp, "::")),]$human_ens)), './tf_temp_list.csv')


## 3.6.2 develop a function to find peaks across the genome or QTL loci or from DEG linked peaks for each motif of a given list####

motif_bridge <- function(enriched.motifs){
  df_selected_link_per_loci <- c()
  df_selected_gwas_peak_per_loci <- c()
  for (selected_motif in unique(enriched.motifs$motif)){
    ## find all peaks containing one enriched motif across the genome
    peaks_with_one_motif <- rownames(multi.combined[['ATAC']]@motifs@data)[multi.combined[['ATAC']]@motifs@data[,selected_motif]]
    ## find DEG linked peaks contains one enriched motif and their involved genes and clusters
    df_temp1 <- df_gene_peak_link[df_gene_peak_link$peak %in% peaks_with_one_motif,]
    df_temp1 <- df_temp1[paste0(df_temp1$gene, '|',df_temp1$cluster) %in% paste0(de_target_genes$gene, '|',de_target_genes$cluster),]
    ## find peaks inside GWAS loci with the enriched motif
    df_temp2 <- da_peaks[da_peaks$rownames %in% peaks_with_one_motif,]
    df_selected_gwas_peak <- df_temp2[df_temp2$cell_cluster %in% df_temp1$cluster,]
    if (dim(df_selected_gwas_peak)[[1]]==0){
      next
    }
    df_selected_gwas_peak$motif <- selected_motif
    df_selected_gwas_peak_per_loci <- rbind(df_selected_gwas_peak_per_loci, df_selected_gwas_peak)
    df_selected_link <-  df_temp1[df_temp1$cluster %in% df_selected_gwas_peak$cell_cluster,]
    df_selected_link$motif <- selected_motif
    #df_selected_link <- df_selected_link[c('peak','gene','motif','chr','start.y','end.y','cluster','zscore','pvalue','enriched','p_val_adj','avg_log2FC', 'pct.1','pct.2')]
    df_selected_link_per_loci <- rbind(df_selected_link_per_loci,df_selected_link)
  }
  if (!is.null(df_selected_link_per_loci)){
    df_selected_link_per_loci <- merge(df_selected_link_per_loci, enriched.motifs[c('motif', 'motif_enriched')], by='motif')
  }
  if (!is.null(df_selected_gwas_peak_per_loci)){
    df_selected_gwas_peak_per_loci <- merge(df_selected_gwas_peak_per_loci, enriched.motifs[c('motif', 'motif_enriched')], by='motif')
  }
  
  return (list(df_selected_link_per_loci, df_selected_gwas_peak_per_loci))
}
  
##
## 3.6.3. find enriched motifs of the cell-type-specific peaks inside GWAS loci #### 
da_peaks_in_gwas <- readRDS('./processed_data/peaks_in_QTLs.rds')
enriched_motif_gwas_peak <- FindMotifs(
  object = multi.combined,
  assay = 'ATAC',
  features = unique(da_peaks_in_gwas$rownames) 
)
enriched_motif_gwas_peak <- enriched_motif_gwas_peak[enriched_motif_gwas_peak$p.adjust<0.05,]$motif
df_res <- c()
for (i in 1:length(unique(da_peaks_in_gwas$QTL_no))){
  QTL= unique(da_peaks_in_gwas$QTL_no)[i]
  print(QTL)
  da_peaks <- da_peaks_in_gwas[(da_peaks_in_gwas$QTL_no==QTL)&(da_peaks_in_gwas$enriched=='y'),]
  if (dim(da_peaks)[1]==0){
    df_res[[QTL+1]]<-NULL
    next
  }
  top.da.peak <- unique(da_peaks$rownames)
  enriched.motifs <- FindMotifs(
    object = multi.combined,
    assay = 'ATAC',
    features = top.da.peak 
  )
  enriched.motifs$motif_enriched <- ifelse(enriched.motifs$p.adjust<0.05, 'y', 'n')
  df_res_temp <- motif_bridge(enriched.motifs)
  df_res[[QTL+1]] <- df_res_temp
}

## find gwas validated genes linked with bridging motifs
df_gwas_gene_peak_link <- c()
for(one_cluster in unique(de_target_genes$cluster)){
  if (one_cluster == '069'){next}
  temp_obj <- subset(multi.combined,subset=cluster==one_cluster)
  temp_obj <- LinkPeaks(
    object = temp_obj,
    peak.assay = "ATAC",
    expression.assay = "RNA",
    genes.use = gwas_validated_genes$zebrafish_gene_id
  )
  temp_link <- as.data.frame(temp_obj[['ATAC']]@links)
  if(dim(temp_link)[[1]]==0){next}
  temp_link$enriched <- ifelse(temp_link$peak %in% da_peaks_all[(da_peaks_all$cluster==one_cluster)&(da_peaks_all$p_val_adj<0.05),]$peak, 'y', 'n')
  temp_link$cluster <- one_cluster
  df_gwas_gene_peak_link <- rbind(df_gwas_gene_peak_link,temp_link)
}
Links(multi.combined[['ATAC']]) <- makeGRangesFromDataFrame(rbind(df_gwas_gene_peak_link,df_gene_peak_link),keep.extra.columns=TRUE)

## find peaks inside GWAS loci linked to a verified gene and share motifs with peaks linked to the DEGs
overlap_peaks <- c()
for (QTL_no in unique(gwas_validated_genes$QTL_no)){
  if (QTL_no<=6)
  {df_temp = df_res[[QTL_no+1]][[2]]}
  else{df_temp = df_res[[QTL_no+1]][[2]]}
  if (!is.null(df_temp)){
    peaks_temp <- intersect(df_temp$rownames, df_gwas_gene_peak_link$peak)
    overlap_peaks <- c(overlap_peaks, peaks_temp)
  }
}
View(df_gwas_gene_peak_link[(df_gwas_gene_peak_link$peak %in% overlap_peaks),])

##prioritize bridging motifs in links of GWAS validated gene
df_temp <- df_gwas_gene_peak_link[df_gwas_gene_peak_link$peak %in% overlap_peaks,]
df_temp <- merge (x=df_temp, y=gwas_validated_genes, by.x='gene', by.y='zebrafish_gene_id', x.all=FALSE, y.all=FALSE)
df_bridge_deg <-c()
df_bridge_gwas <- c()
for(QTL_no_temp in unique(df_temp$QTL_no)){
  df_temp_gwas <- df_res[[QTL_no_temp+1]][[2]]
  df_temp_gwas <- df_temp_gwas[paste0(df_temp_gwas$rownames,"|",df_temp_gwas$cell_cluster)  %in% paste0(df_temp[df_temp$QTL_no==QTL_no_temp,]$peak, "|",df_temp[df_temp$QTL_no==QTL_no_temp,]$cluster),]
  df_temp_gwas <- merge(df_temp_gwas, df_temp[df_temp$QTL_no==QTL_no_temp,c('gene','peak')]%>%distinct(gene, peak), by.x='rownames', by.y = 'peak',, all = FALSE)
  df_bridge_gwas <- rbind(df_bridge_gwas, df_temp_gwas)
  df_temp_deg <- df_res[[QTL_no_temp+1]][[1]]
  df_temp_deg <- df_temp_deg[paste0(df_temp_deg$motif, "-", df_temp_deg$cluster) %in% paste0(df_temp_gwas$motif, '-', df_temp_gwas$cell_cluster),]
  df_temp_deg$QTL_no <- QTL_no_temp
  df_bridge_deg <- rbind(df_bridge_deg, df_temp_deg)
}
df_bridge_deg$tf_name <- sapply(df_bridge_deg$motif, function(i) multi.combined[['ATAC']]@motifs@motif.names[[i]])
df_bridge_gwas$tf_name <- sapply(df_bridge_gwas$motif, function(i) multi.combined[['ATAC']]@motifs@motif.names[[i]])
df_bridge_deg <- df_bridge_deg[df_bridge_deg$gene %notin% c("adcyap1b-ENSDARG00000027740","ccka-ENSDARG00000070810"),]

tf_pop_overall <- c()
for(tf in unique(c(df_bridge_deg$tf_name,df_bridge_gwas$tf_name))){
  tf_pop_overall[tf] <- length(unique(df_bridge_deg[df_bridge_deg$tf_name==tf, ]$gene))+length(unique(df_bridge_gwas[df_bridge_gwas$tf_name==tf, ]$gene))
}
tf_all<-names(tail(sort(tf_pop_overall),5))

tf_pop_cluster <-c()
for(cluster in unique(c(df_bridge_deg$cluster,df_bridge_gwas$cell_cluster))){
  tf_pop_cluster_temp<-c()
  df_temp1 <- df_bridge_deg[df_bridge_deg$cluster==cluster, ]
  df_temp2 <- df_bridge_deg[df_bridge_gwas$cell_cluster==cluster, ]
  for(tf in unique(c(df_temp1$tf_name, df_temp2$tf_name))){
    tf_pop_cluster_temp[tf] <- length(unique(df_temp1[df_temp1$tf_name==tf, ]$gene))+length(unique(df_temp2[df_temp2$tf_name==tf, ]$gene))
  }
  tf_pop_cluster[[cluster]] <- tf_pop_cluster_temp
}

tf_fb_gaba <- intersect(intersect(names(tf_pop_cluster[['001']]), names(tf_pop_cluster[['003']])), names(tf_pop_cluster[['005']]))
tf_fb_gaba <- sort(rowSums(data.frame(tf_pop_cluster[['001']][tf_fb_gaba],tf_pop_cluster[['003']][tf_fb_gaba], tf_pop_cluster[['005']][tf_fb_gaba])))
tf_fb_gaba <- tf_fb_gaba[names(tf_fb_gaba) %notin% tf_all]

tf_fb_glu <- intersect(intersect(names(tf_pop_cluster[['010']]), names(tf_pop_cluster[['012']])), names(tf_pop_cluster[['013']]))
tf_fb_glu <- sort(rowSums(data.frame(tf_pop_cluster[['010']][tf_fb_glu],tf_pop_cluster[['012']][tf_fb_glu], tf_pop_cluster[['013']][tf_fb_glu])))
tf_fb_glu <- tf_fb_glu[names(tf_fb_glu) %notin% tf_all]

tf_mb <- intersect(names(tf_pop_cluster[['024']]), names(tf_pop_cluster[['028']]))
tf_mb <- sort(rowSums(data.frame(tf_pop_cluster[['024']][tf_mb],tf_pop_cluster[['028']][tf_mb])))
tf_mb <- tf_mb[names(tf_mb) %notin% tf_all]

tf_temp <- setdiff(names(tf_fb_gaba), names(tf_fb_glu))
MotifPlot(
  object = multi.combined,
  assay='ATAC',
  motifs = c('MA0689.1')
)


## plot link for one DEG
target_gene<-'cort-ENSDARG00000031649'
#target_clusters <- de_target_genes[grepl(str_split_i(target_gene,"-",-1),de_target_genes$gene),]%>%
  #top_n(3,log2FoldChange)%>%
  #arrange(-log2FoldChange)
#target_clusters <- target_clusters$cluster
target_clusters <- de_target_genes[grepl(str_split_i(target_gene,"-",-1),de_target_genes$gene),]$cluster
df_plot<-multi.combined[['ATAC']]@links[multi.combined[['ATAC']]@links$gene==target_gene,]
coor_selected<-sort(df_plot[order(df_plot$score, decreasing=T)]$peak)
#coor_selected<-c(df_plot[order(df_plot$score, decreasing=T)][1:3,]$peak,df_plot[df_plot$peak=='2-31024555-31025499',]$peak)
coor_selected<-sort(coor_selected)
chr_no <- str_split_i(coor_selected[1],"-",1)
coor_start <- as.numeric(str_split_i(coor_selected[1],"-",2))+500
coor_end <- as.numeric(str_split_i(coor_selected[length(coor_selected)],"-",3))+500
p <- CoveragePlot(
  object = multi.combined,
  features = target_gene,
  expression.assay = "RNA",
  #region = '15-36130000-36140000',
  region = paste(chr_no, as.character(coor_start), as.character(coor_end), sep="-"),
  assay = 'ATAC',
  region.highlight = multi.combined[['ATAC']]@ranges[multi.combined[['ATAC']]@ranges@ranges == c('28726945-28727985','28749877-28750809'),],
  #idents=c('010','023','001')
  idents=unique(de_target_genes$cluster)
)
p
p[[1]]<-p[[1]]+plot_layout(height=c(4,6))
p[[1]][[1]] <- p[[1]][[1]]+
  scale_fill_manual(values=c("#fed700"))+
  #scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe"))
  +labs(y="")+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
p[[1]][[2]][[1]] <- p[[1]][[2]][[1]]+labs(y="")+theme(axis.text.x.top = element_blank(), axis.ticks.x.top = element_blank())
p[[1]][[3]][[1]]$layers[[4]] <- NULL
p[[1]][[3]] <- p[[1]][[3]]+labs(x="")
  #theme(axis.text.x = element_blank(),axis.ticks.x= element_blank(),axis.line.x = element_blank())+
  #plot_layout(height=c(2,2,4))
p <- p[[1]][[1]]/p[[1]][[3]]+plot_layout(heights= c(4,6))
p[[1]]$theme$text$size <-25
p[[2]][[3]]$theme$legend.position <- 'none'
p[[2]][[1]]$theme$axis.title.y$size <- 18
p[[2]][[2]]$theme$axis.title.y$size <- 18
p[[2]][[3]]$theme$axis.title.y$size <- 18
p
########################################################################################################


# reorganize the motif accessibility 
motif_id <- c()
motif_names <- c()
motif_species_list <- c()
for (motif in names(pfm)){
  motif_gene <- pfm[[motif]]@name
  motif_species <- pfm[[motif]]@tags$species[[1]]
  if (grepl("::", motif_gene)){
    TF_num = length(str_split(motif_gene, "::")[[1]])
    motif_names <- c(motif_names, c(str_split(motif_gene, "::")[[1]][1], str_split(motif_gene, "::")[[1]][2]))
    motif_species_list <- c(motif_species_list, rep(motif_species, TF_num))
    motif_id <- c(motif_id, rep(motif, TF_num))
  }
  else{
    motif_names <- c(motif_names, motif_gene)
    motif_species_list <- c(motif_species_list, motif_species)
    motif_id <- c(motif_id, motif)
  }
}

# link the motif accessibility with the expression of the related TF
hgenes_homo <- read_excel("/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/orthos_genes_20241028.xlsx",
                          sheet = 1)
mgenes_homo <- read_excel("/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/orthos_genes_20241028.xlsx",
                          sheet = 2)
df_temp_list <- c()
for (i in c(1:length(motif_species_list))){
  if (motif_species_list[[i]] == 'Homo sapiens'){
    df_temp = hgenes_homo[hgenes_homo$human_symbol == motif_names[[i]], c('zebrafish_symbol', 'zebrafish_ens')]
  }
  if (motif_species_list[[i]] == 'Mus musculus'){
    if (motif_names[[i]]==toupper(motif_names[[i]])){
      motif_names[[i]] = str_to_title(motif_names[[i]])
    }
    df_temp = mgenes_homo[mgenes_homo$mouse_symbol == motif_names[[i]], c('zebrafish_symbol', 'zebrafish_ens')]
  }
  df_temp$motif_name = motif_names[[i]]
  df_temp$motif_id = motif_id[[i]]
  df_temp$species = motif_species_list[[i]]
  df_temp_list <- rbind(df_temp_list, df_temp)
}
df_chromvar <- as.data.frame(multi.combined[['chromvar']]$data)
df_chromvar <- rownames_to_column(df_chromvar, "motif_id")
df_chrom_activity <- merge(df_temp_list, df_chromvar, by="motif_id")
df_chrom_activity$gene  <- paste0(df_chrom_activity$zebrafish_symbol, "-", df_chrom_activity$zebrafish_ens)
for (i in (1: dim(df_chrom_activity)[1])){
  gene = df_chrom_activity[i, 'gene']
  if (grepl("NA", gene) & str_split_i(gene, "-", 1) %in% str_split_i(rownames(gex.combined), "-",1)){
    new_gene = rownames(gex.combined)[grepl(str_split_i(gene, "-", 1), rownames(gex.combined))]
    df_chrom_activity[i, 'gene'] = new_gene
    }
}
saveRDS(df_chrom_activity, "df_chrom_activity.rds")
selected_genes = intersect(unique(df_chrom_activity$gene), rownames(gex.combined))
temp_gene_list = df_chrom_activity[df_chrom_activity$gene %in% selected_genes, ]$gene
df_chrom_activity_new = df_chrom_activity[df_chrom_activity$gene %in% selected_genes, ]

# compute mean accessibility of each motif in each cluster
library(matrixStats)
multi.combined <- readRDS("multi.combined_v2")
gex.combined<-readRDS("gex.combined_20250108")
df_chrom_activity <- readRDS("df_chrom_activity.rds")
df_chrom_activity_mean <- c()
for (selected_cluster in sort(unique(multi.combined$cluster))){
  print(selected_cluster)
  selected_cells = colnames(subset(multi.combined, subset = cluster == selected_cluster))
  chrom_activity_mean <- as.matrix(rowMeans(df_chrom_activity_new[,selected_cells]))
  df_chrom_activity_mean <-cbind(df_chrom_activity_mean, chrom_activity_mean)
}
df_test <- as.data.frame(df_chrom_activity_mean)
df_test$motif_id <- df_chrom_activity_new$motif_id
df_test$motif_id
df_test <- cbind(df_chrom_activity_new$motif_id, rowVars(df_chrom_activity_mean))
df_test <- na.omit(df_test)
df_test <- df_test[duplicated(df_test),]
df_test <- as.data.frame(df_test)
df_test <- df_test[order(df_test$V2, decreasing=T),]
df_cluster <- as.data.frame(df_chrom_activity_mean)
df_cluster$motif_id <- df_chrom_activity_new$motif_id
df_cluster <- df_cluster[df_cluster$motif_id %in% df_test$V1[1:100],]
df_cluster <- df_cluster[!duplicated(df_cluster$motif_id),]
colnames(df_cluster)[1:83] <- sort(unique(multi.combined$cluster))
rownames(df_cluster) <- df_cluster$motif_id
df_cluster <- df_cluster[,-dim(df_cluster)[2]]
p <-zmo_heatmap(df_cluster, 'both')
p

##step 2. regression analysis between chromatin accessibility of a TF motif and the expression of the TF
exp_reg_actiivty <- function(selected_cluster){
  selected_cluster = selected_cluster
  selected_cells = colnames(subset(multi.combined, subset = cluster == selected_cluster))
  res_all <- c()
  for (i in (1:dim(df_chrom_activity_new)[1])){
    if (i %% 100 == 0){print(i)}
    target_gene = temp_gene_list[[i]]
    df_tf_exp = as.data.frame((GetAssayData(gex.combined,layer = "data")[target_gene, selected_cells]))
    exp_num = length(df_tf_exp[df_tf_exp>0, ])
    exp_pct = length(df_tf_exp[df_tf_exp>0, ])/dim(df_tf_exp)[1]
    
    df_tf_chrom = t(df_chrom_activity_new[i, selected_cells])
    df_linear_reg <- cbind(df_tf_exp, df_tf_chrom)
    colnames(df_linear_reg) <- c('expression', 'activity')
    df_linear_reg$sample <- str_split_i(rownames(df_linear_reg), "_",1)
    model <- lm(activity ~ expression+sample, data = df_linear_reg)
    res <- as.data.frame(summary(model)[["coefficients"]])
    res$test_no = i
    res$exp_num = exp_num
    res$exp_pct = exp_pct
    if ("expression" %in% rownames(res)){
      res_all <- rbind(res_all, res['expression',])
    }
  }
  res_all$gene <- df_chrom_activity_new[res_all$test_no,'gene']
  res_all[,colnames(df_chrom_activity_new)[1:5]] <- df_chrom_activity_new[res_all$test_no,c(1:5)]
  return (res_all)
}



# visualize correlation of one TF in one cluster
selected_cells <- colnames(subset(multi.combined, subset = cluster == "004"))
TF_gene <- 'pou2f2a-ENSDARG00000036816'
df_tf_exp = as.data.frame((GetAssayData(gex.combined,layer = "data")[TF_gene, selected_cells]))
df_tf_chrom = t(df_chrom_activity_new[226, selected_cells])
df_linear_reg <- cbind(df_tf_exp, df_tf_chrom)
colnames(df_linear_reg) <- c('expression', 'activity')
df_linear_reg$sample <- str_split_i(rownames(df_linear_reg), "_",1)
ggplot(df_linear_reg[df_linear_reg$expression>0, ], aes(x = expression, y = activity)) + geom_point()

##step 3. run the function exp_reg_activity on Wynton
##step 4. process results from wynton
files <- list.files(path="TF/", pattern="*.csv", full.names=TRUE, recursive=FALSE)
tf_exp_reg <- c()
for(i in c(1:length(files))){
  tmp <- read.csv(files[[i]], header=TRUE)[, -1]
  tf_exp_reg <- rbind(tf_exp_reg, tmp)
}
tf_exp_reg <- tf_exp_reg[tf_exp_reg$species %in% c("Mus musculus", "Homo sapiens"), ]
tf_exp_reg$padj <- p.adjust(tf_exp_reg$Pr...t.., method = "BH")
tf_exp_reg <- tf_exp_reg[tf_exp_reg$exp_pct>0.1, ]
tf_exp_reg_sig <- tf_exp_reg[tf_exp_reg$padj<0.05, ]
tf_exp_reg_sig <- tf_exp_reg_sig%>%arrange(-abs(Estimate))
tf_exp_reg_sig <- tf_exp_reg_sig [!duplicated(tf_exp_reg_sig[c("gene","cluster")]),]
tf_exp_reg_sig$cluster <- cell_annotation$cluster[tf_exp_reg_sig$cluster]

#plot TF activity heatmap across all clusters
df_tf_reg_by_cluster <- data.frame(matrix(NA, nrow = length(unique(tf_exp_reg_sig$gene)), ncol = length(unique(tf_exp_reg_sig$cluster))))
rownames(df_tf_reg_by_cluster) <- unique(tf_exp_reg_sig$gene)
colnames(df_tf_reg_by_cluster) <- sort(unique(tf_exp_reg_sig$cluster))
for(i in c(1: dim(df_tf_reg_by_cluster)[2])){
  df_tf_reg_by_cluster[tf_exp_reg_sig[tf_exp_reg_sig$cluster == colnames(df_tf_reg_by_cluster)[[i]],]$gene,colnames(df_tf_reg_by_cluster)[[i]]] = tf_exp_reg_sig[tf_exp_reg_sig$cluster == colnames(df_tf_reg_by_cluster)[[i]], "Estimate"]
}
df_tf_reg_by_cluster[is.na(df_tf_reg_by_cluster)] <- 0
saveRDS(df_tf_reg_by_cluster, "df_tf_reg_by_cluster_20250211.rds")
zmo_heatmap(df_tf_reg_by_cluster, 'none')

#heatmap of TF across clusters with DE of neuropeptide genes
#get clusters that are related to DE of neuropeptide genes
df_plot <- tfea('neuropeptide activity', 'all')
zmo_heatmap(df_plot, "none")


bg_genes<-read_csv('/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/human_orthos_20241028.csv')
bg_genes<-bg_genes[bg_genes$Human_ensg!="#N/A",]
dr_gene_list <- str_split_i(unique(tf_exp_reg_sig$gene), "-", 2)
gp_gsea_tf <- gost(bg_genes[bg_genes$Zebrafish_ens %in% dr_gene_list,]$Human_ensg, 
                       organism = "hsapiens",ordered_query = FALSE, correction_method = "g_SCS",
                       evcodes=TRUE,custom_bg = unique(bg_genes$Human_ensg))$result
target_term<-'negative regulation of DNA-templated transcription'
hgenes<-as.list(strsplit(gp_gsea_tf[gp_gsea_tf$term_name==target_term, ]$intersection,",")[[1]])
target_genes<-bg_genes[bg_genes$Human_ensg%in%hgenes & bg_genes$Zebrafish_ens %in% str_split_i(tf_exp_reg_sig$gene,"-",-1), ]
rep_cor <- tf_exp_reg_sig[tf_exp_reg_sig$gene %in% paste0(target_genes$`ZFIN Symbol`, "-", target_genes$Zebrafish_ens), ]$Estimate
p<-heatmaply(df_plot[paste0(target_genes$`ZFIN Symbol`, "-", target_genes$Zebrafish_ens),],
             width=500, height=700,
             dendrogram = 'none',show_dendrogram = c(FALSE, TRUE),
             showticklabels=FALSE,grid_gap = 0.5,
             colors = c(as.vector(paletteer_c("ggthemes::Orange-Blue-White Diverging", 30))[1:3],"#FFFFFFFF", as.vector(paletteer_c("ggthemes::Orange-Blue-White Diverging", 30))[28:30]),
             limits = c(-2,2),
             margins = c(0,0,60,0),colorbar_xanchor='middle',colorbar_yanchor='top',
             colorbar_xpos=1.0, colorbar_ypos=1.2,plot_method="plotly",colorbar_thickness=20,colorbar_len=0.2
             #ColSideColors = col_colors, 
             #RowSideColors = c(rep('#60ddc8',163),rep('#dd6075',91)),
             #subplot_heights=c(0.02,0.98),subplot_widths=c(0.98,0.02)
)
p$x$layout$showlegend<-FALSE
p$x$layout$xaxis2$ticktext<-""
p$x$layout$yaxis$ticktext<-""
p


target_term<-'positive regulation of DNA-templated transcription'
hgenes<-as.list(strsplit(gp_gsea_tf[gp_gsea_tf$term_name==target_term, ]$intersection,",")[[1]])
target_genes<-bg_genes[bg_genes$Human_ensg%in%hgenes & bg_genes$Zebrafish_ens %in% str_split_i(tf_exp_reg_sig$gene,"-",-1), ]
act_cor <- tf_exp_reg_sig[tf_exp_reg_sig$gene %in% paste0(target_genes$`ZFIN Symbol`, "-", target_genes$Zebrafish_ens), ]$Estimate
write.csv(act_cor, 'act_cor.csv')

motif_pos <- multi.combined@assays$ATAC@motifs@positions$MA1528.1
motif_pos <- as.data.frame(motif_pos)
start = 28731379-500000
end = 28732313+500000
motif_pos <- motif_pos[(motif_pos$seqnames==23) & (motif_pos$start > start) & (motif_pos$end < end), ]
motif_pos
####find links for all TF genes and DEG####
####TFs in clusters with DE of neuropeptide genes
multi.combined <- LinkPeaks(
  object = multi.combined,
  peak.assay = "ATAC",
  expression.assay = "RNA",
  genes.use = unique(c(unique(df_deg$gene), tf_genes$zgene_id, "sst7-ENSDARG00000031649"))
)
df_links <- as.data.frame(multi.combined[['ATAC']]@links)
df_links$peak_chr <- as.numeric(str_split_i(df_links$peak, '-', 1))
df_links$peak_start <- as.numeric(str_split_i(df_links$peak, '-', 2))
df_links$peak_end <- as.numeric(str_split_i(df_links$peak, '-', 3))
df_links$peak_center <- (df_links$peak_end+df_links$peak_start)/2

df_pw_pval <- data.frame(matrix(0, ncol = length(unique(df_links$gene)), nrow = length(unique(df_links$gene))))
colnames(df_pw_pval) <- unique(df_links$gene)
rownames(df_pw_pval) <- unique(df_links$gene)
df_pw_score <- data.frame(matrix(0, ncol = length(unique(df_links$gene)), nrow = length(unique(df_links$gene))))
colnames(df_pw_score) <- unique(df_links$gene)
rownames(df_pw_score) <- unique(df_links$gene)
df_pw_linknum <- data.frame(matrix(0, ncol = length(unique(df_links$gene)), nrow = length(unique(df_links$gene))))
colnames(df_pw_linknum) <- unique(df_links$gene)
rownames(df_pw_linknum) <- unique(df_links$gene)


for (gene1 in unique(df_links$gene)){
  peak1_chr = df_links[(df_links$gene == gene1),]$peak_chr
  peak1_centers = df_links[(df_links$gene == gene1),]$peak_center
  border1 = max(min(peak1_centers),1000000)-1000000
  border2 = max(peak1_centers)+1000000
  df_temp = df_links[(df_links$gene != gene1)&(df_links$peak_chr==peak1_chr)&(df_links$peak_center>border1)&(df_links$peak_center<border2),]
  if (!is.null(df_temp)){
    for (gene2 in unique(df_temp$gene)){
      df_pw_pval[gene1, gene2] = log(min(df_temp[df_temp$gene==gene2,]$pvalue),10)*(-1)
      df_pw_score[gene1, gene2] = max(df_temp[df_temp$gene==gene2,]$score)
      df_pw_linknum[gene1, gene2] = dim(df_temp[df_temp$gene==gene2,])[1]
    }
  }
}

df_pw_linknum <- df_pw_linknum[rownames(df_pw_linknum)[rowSums(df_pw_linknum)>0], colnames(df_pw_linknum)[colSums(df_pw_linknum)>0]]
gene_orders <- c(unique(df_links[df_links$gene %in% c(colnames(df_pw_linknum)[colnames(df_pw_linknum) %in% unique(df_deg$gene)],"sst7-ENSDARG00000031649"),]$gene),
                unique(df_links[df_links$gene %in% colnames(df_pw_linknum)[colnames(df_pw_linknum) %in% unique(tf_genes$zgene_id)],]$gene))
df_pw_linknum <- df_pw_linknum[gene_orders,gene_orders]
heatmaply(df_pw_linknum,dendrogram = 'none',show_dendrogram = c(FALSE, FALSE),
          showticklabels=FALSE,grid_gap = 0.1)

heatmaply(df_pw_linknum[rownames(df_pw_linknum) %in% unique(tf_genes$zgene_id),colnames(df_pw_linknum) %in% c("sst7-ENSDARG00000031649",de_target_genes$gene)],dendrogram = 'none',show_dendrogram = c(FALSE, FALSE),
          showticklabels=FALSE,grid_gap = 0.1)
df_pw_pval <- df_pw_pval[gene_orders,gene_orders]
df_pw_score <- df_pw_score[gene_orders,gene_orders]

write_csv(as.data.frame(multi.combined[['ATAC']]@links), "ATAC_links_tf_deg.csv")
write.table(df_pw_linknum, "num_colocalized_links.csv",col.names=TRUE,sep = ",")

target_tf_gene <- "neurod4-ENSDARG00000003469"
target_gene <- "sst7-ENSDARG00000031649"
target_clusters <- de_target_genes[grepl(str_split_i(target_gene,"-",-1),de_target_genes$gene),]%>%top_n(3,log2FoldChange)%>%arrange(-log2FoldChange)%>%select(harmony_clusters_pca_2)
df_plot <- multi.combined[['ATAC']]@links[multi.combined[['ATAC']]@links$gene %in% c(target_tf_gene,target_gene)]
coor_selected<-sort(df_plot[order(df_plot$score, decreasing=T)][1:3,]$peak)
chr_no <- str_split_i(coor_selected[1],"-",1)
coor_start <- as.numeric(str_split_i(coor_selected[1],"-",2))-50000
coor_end <- as.numeric(str_split_i(coor_selected[length(coor_selected)],"-",3))+50000
p <- CoveragePlot(
  object = multi.combined,
  features = c(target_tf_gene,target_gene),
  #features = target_tf_gene,
  expression.assay = "RNA",
  region = paste(chr_no, as.character(coor_start), as.character(coor_end), sep="-"),
  assay = 'ATAC',
  idents=target_clusters[[1]],
  #split.by='category'
)
p



