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
###read input data####

multi.combined <- readRDS('./processed_data/multi.combined_v3.rds')
df_gene_peak_link <- readRDS('./processed_data/df_gene_peak_link.rds')
link_temp <- df_gene_peak_link[df_gene_peak_link$zscore>0,]
link_temp <- link_temp[order(link_temp$cluster),]

###part 1. plot genes with cell type enriched CREs####

target_gene <- 'vgf-ENSDARG00000105529'
target_clusters <- sort(unique(link_temp[link_temp$enriched=='y',]$cluster))
#target_clusters <- c('003', '004', '005','010', '028', '056', '052')
temp_seurat_obj <- subset(multi.combined, subset=cluster %in% target_clusters)
temp_seurat_obj$ordered_cluster <- factor(temp_seurat_obj$cluster, levels = target_clusters)
Links(temp_seurat_obj[['ATAC']]) <- makeGRangesFromDataFrame(link_temp,keep.extra.columns=TRUE)


hl_regions_start <-sapply(link_temp[(link_temp$gene==target_gene)&(link_temp$enriched=='y'),]$peak, function(x)str_split_i(x, '-',2))
hl_regions_end <-sapply(link_temp[(link_temp$gene==target_gene)&(link_temp$enriched=='y'),]$peak, function(x)str_split_i(x, '-',3))
hl_regions_chr <- unique(sapply(link_temp[link_temp$gene==target_gene,]$peak, function(x)str_split_i(x, '-',1)))
chr_no <- paste0("chr", hl_regions_chr)

highlight_regions <- GRanges(
  seqnames = chr_no,
  ranges = IRanges(start = as.integer(as.vector(hl_regions_start)), 
                   end = as.integer(as.vector(hl_regions_end)))
)



#find the start and end of the selected gene
gene_start <- min(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges@start)
gene_end <-max(as.data.frame(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges)$end)

#set up the start and end coordinates for plotting
coor_start <- min(as.integer(hl_regions_start), gene_start)-1000
coor_end <- max(as.integer(hl_regions_end), gene_end)+1000

##step 3. set up identities to groupby cells to plot
Idents(temp_seurat_obj) <- 'ordered_cluster'
p <- CoveragePlot(
  object = temp_seurat_obj,
  features = target_gene,
  expression.assay = "RNA",
  region = paste(hl_regions_chr, as.character(coor_start), as.character(coor_end), sep="-"),
  #region = names(hl_regions_start)[3],
  assay = 'ATAC',
  region.highlight = highlight_regions,
  idents=target_clusters
)
#p
p[[1]]<-p[[1]]+plot_layout(height=c(5,5))
p[[1]][[1]] <- p[[1]][[1]]+
  #scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe")[1:length(target_clusters)])+
  labs(y="ATAC")+
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_text(size = 18))
p[[1]][[2]][[1]] <- p[[1]][[2]][[1]]+labs(y="")+theme(axis.text.x.top = element_blank(), axis.ticks.x.top = element_blank())

#remove gene name in gene track panel
p[[1]][[3]][[1]]$layers[[length(p[[1]][[3]][[1]]$layers)]] <- NULL
#remove x axis title
p[[1]][[3]] <- p[[1]][[3]]+labs(x="")
#theme(axis.text.x = element_blank(),axis.ticks.x= element_blank(),axis.line.x = element_blank())+
#plot_layout(height=c(2,2,4))
p <- p[[1]][[1]]/p[[1]][[3]]+plot_layout(heights= c(5,5))
p[[1]]$theme$text$size <-25
p[[2]][[3]]$theme$legend.position <- 'None'
p[[2]][[1]]$theme$axis.title.y$size <- 18
p[[2]][[2]]$theme$axis.title.y$size <- 18
p[[2]][[3]]$theme$axis.title.y$size <- 18
p[[2]] <- p[[2]][[1]]+p[[2]][[2]]+p[[2]][[3]]+plot_layout(heights= c(3,2,5))
p[[2]][[3]] <- p[[2]][[3]]+theme(axis.text.x = element_text(size=12))
p

###part 2. plot genes without cell type enriched CREs####
link_temp <- df_gene_peak_link[df_gene_peak_link$zscore>0,]
target_gene <- 'penkb-ENSDARG00000036045'
target_clusters <- sort(unique(df_gene_peak_link[df_gene_peak_link$gene == target_gene,]$cluster))
temp_seurat_obj <- subset(multi.combined, subset=cluster %in% target_clusters)
temp_seurat_obj$ordered_cluster <- factor(temp_seurat_obj$cluster, levels = target_clusters)
Links(temp_seurat_obj[['ATAC']]) <- makeGRangesFromDataFrame(link_temp,keep.extra.columns=TRUE)

gene_start <- min(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges@start)
gene_end <-max(as.data.frame(multi.combined[['ATAC']]@annotation[multi.combined[['ATAC']]@annotation$gene_name == target_gene,]@ranges)$end)



