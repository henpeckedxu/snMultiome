library(gprofiler2)
library(readr)
library(stringr)
library(heatmaply)
library(readxl)
##====================================##
###########1. read input data###########
##====================================##
setwd("/Users/jialexu/Desktop/Project11MultiomeRNAseq/Seurat/GEX_analysis")
`%notin%` <- Negate(`%in%`)
gex.combined.hicat <- readRDS('./processed_data/snRNA_Analysis/gex.combined.hicat.rds')
df_deg <- readRDS('./processed_data/df_deg_v1.rds')
df_deg <- df_deg[!grepl("^mt-", df_deg$gene),]
bg_genes <- read_excel('/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/ZebrafishGenomeAnnotation/ortho_genes_20250227.xlsx', sheet = 1)
bg_genes <- bg_genes[bg_genes$human_ens!="#N/A",]

##============================================================================##
###########2. fix gene name inconsistency between different databases###########
##============================================================================##
##find DEGs with Ensembl id in the background gene set but gene name not
temp_list1 <- df_deg[sapply(df_deg$gene, function(x)paste0('ENSDARG0',str_split_i(x,'-ENSDARG0',2))) %in% bg_genes$zebrafish_ens,'gene']
temp_list2 <- df_deg[sapply(df_deg$gene, function(x)str_split_i(x,'-ENSDARG0',1))%notin% bg_genes$zebrafish_symbol,'gene']
gene_list1 <- intersect(temp_list1,temp_list2) 
cat('DEGs with Ensembl id in the background gene set but gene name not: \n', gene_list1)

##find DEGs with gene name in the background gene set but Ensembl id  not
temp_list1 <- df_deg[sapply(df_deg$gene, function(x)paste0('ENSDARG0',str_split_i(x,'-ENSDARG0',2))) %notin% bg_genes$zebrafish_ens,'gene']
temp_list2 <- df_deg[sapply(df_deg$gene, function(x)str_split_i(x,'-ENSDARG0',1))%in% bg_genes$zebrafish_symbol,'gene']
gene_list2 <- intersect(temp_list1,temp_list2)

if(length(gene_list1)>0){
  cat('DEGs with Ensembl id in the background gene set but gene name not: \n', gene_list1)
}else{cat('No such DEGs: \n')}
if(length(gene_list2)>0){
  cat('DEGs with gene name in the background gene set but Ensembl id not: \n', gene_list2)
}else{cat('No such DEGs\n')}

##change gene name for DEGs with Ensembl id in the background gene set but gene name not
for(DEG in gene_list1){
  gene_name_temp = bg_genes[which(bg_genes$zebrafish_ens == paste0('ENSDARG0', str_split_i(DEG, '-ENSDARG0',2))), ]$zebrafish_symbol
  df_deg[df_deg$gene==DEG, 'gene'] = paste0(gene_name_temp,'-',paste0('ENSDARG0', str_split_i(DEG, '-ENSDARG0',2)))
}

##double check if all the gene name gets fixed
temp_list1 <- df_deg[sapply(df_deg$gene, function(x)paste0('ENSDARG0',str_split_i(x,'-ENSDARG0',2))) %in% bg_genes$zebrafish_ens,'gene']
temp_list2 <- df_deg[sapply(df_deg$gene, function(x)str_split_i(x,'-ENSDARG0',1))%notin% bg_genes$zebrafish_symbol,'gene']
gene_list3 <- intersect(temp_list1,temp_list2)
if(length(gene_list3)>0){
  cat('DEGs with Ensembl id in the background gene set but gene name not: \n', gene_list1)
}else{cat('All gene name inconsistencies have beeen fixed for DEGs\n')}

##============================================================================##
###########3. select genes expressed in snRNA-seq dataset used for DEG analysis as background gene set########
##============================================================================##
##find human orthologs for zebrafish genes that are only expressed in our clusters with one or more detected DEGs
temp_gex <- subset(gex.combined.hicat, subset=orig.ident %in% c("GEX_s01","GEX_s02","GEX_s03","GEX_s05","GEX_s06","GEX_s07"))
temp_gex <- subset(temp_gex, subset = cluster %in% df_deg$cluster)
for(DEG in gene_list1){
  temp_ens = paste0('ENSDARG0', str_split_i(DEG, '-ENSDARG0',2))
  temp_name = bg_genes[which(bg_genes$zebrafish_ens == temp_ens), ]$zebrafish_symbol
  rownames(temp_gex)[grepl(temp_ens, rownames(temp_gex))] = paste0(temp_name, '-', temp_ens)
}
bg_genes_temp <- bg_genes[paste0(bg_genes$zebrafish_symbol, '-', bg_genes$zebrafish_ens) %in% rownames(temp_gex)[Matrix::rowSums(temp_gex@assays$RNA@layers$counts)>0],]
bg_genes_temp$zebrafish_gene_id <- paste0(bg_genes_temp$zebrafish_symbol, '-', bg_genes_temp$zebrafish_ens)
cat('when considering genes only expressed in our dataset rather than genome-wide\ntotal nnumber of genes in background changes from ',length(unique(bg_genes$human_ens)), ' to ', length(unique(bg_genes_temp$human_ens)))

##compute mean expression of all genes in background gene set as a covariable for downstream enrichment analysi
counts_matrix <- temp_gex[["RNA"]]$count
overall_mean <- Matrix::rowMeans(counts_matrix)
bg_genes_temp$mean_exp <- sapply(bg_genes_temp$zebrafish_gene_id, function(x)overall_mean[x])
#df_deg$mean_exp <- sapply(df_deg$gene, function(x)overall_mean[x])

##==================================================##
####4. GO enrichment analysis using package goseq#####
##==================================================##
library(goseq)
##4.1 set up pwf object with goseq
bg_genes_temp$DEG <- ifelse(bg_genes_temp$zebrafish_gene_id %in% unique(df_deg$gene), 1, 0)
dat <- bg_genes_temp%>%arrange(desc(DEG), desc(mean_exp))%>%distinct(human_ens, .keep_all=TRUE)
DEgenes <- dat$DEG
names(DEgenes) <- dat$human_ens
expression_bias <- dat$mean_exp
names(expression_bias) <- dat$human_ens
stopifnot(identical(names(DEgenes), names(expression_bias)))
pwf <- nullp(
  DEgenes,
  bias.data = expression_bias,
  plot.fit = TRUE
)

##4.2 enrichment analysis using gprofile archived data
extracted_files <- unzip("/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/gprofiler_source_data/gprofiler_hsapiens.ENSG.zip", exdir = tempdir())
gmt_files <- grep("\\.ENSG\\.gmt$", extracted_files, value = TRUE)
all_gene2cat_list <- lapply(gmt_files, function(f) {
  gmt_split <- strsplit(readLines(f, warn = FALSE), "\t")
  categories <- vapply(gmt_split, function(x) paste0(x[1], " - ", x[2]), character(1))
  genes_list <- lapply(gmt_split, function(x) x[-(1:2)])
  
  data.frame(
    gene = unlist(genes_list, use.names = FALSE),
    category = rep(categories, lengths(genes_list)),
    stringsAsFactors = FALSE
  )
})
full_gprofiler_gene2cat <- do.call(rbind, all_gene2cat_list)
full_gprofiler_gene2cat <- subset(full_gprofiler_gene2cat, !grepl(":0000000 - ", category))
full_gprofiler_gene2cat$category <- sub("^GO:", "GO_", full_gprofiler_gene2cat$category)
go_gmt <- goseq(pwf, gene2cat = full_gprofiler_gene2cat)
id_to_source_list <- lapply(gmt_files, function(f) {
  src <- sub("^hsapiens\\.(.*)\\.ENSG\\.gmt$", "\\1", basename(f))
  ids <- vapply(strsplit(readLines(f, warn = FALSE), "\t"), `[`, character(1), 1)
  data.frame(ID = ids, Source = src, stringsAsFactors = FALSE)
})
id_to_source <- unique(do.call(rbind, id_to_source_list))
go_gmt$ID <- sub("^GO_", "GO:", sub(" - .*", "", go_gmt$category))
go_gmt$Term_Name <- sub("^.*? - ", "", go_gmt$category)
go_gmt$Source <- id_to_source$Source[match(go_gmt$ID, id_to_source$ID)]
go_gmt$padj <- ave(
  go_gmt$over_represented_pvalue,
  go_gmt$Source,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_gmt<- go_gmt[go_gmt$padj<0.05,]
go_gmt$DEgenes <- sapply(go_gmt$category, function(go_id){
  paste(intersect(full_gprofiler_gene2cat[full_gprofiler_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})

##4.3 enrichment analysis using KEGG database
library(msigdbr)
library(limma)
library(org.Hs.eg.db)
kegg_links <- limma::getGeneKEGGLinks(species = "hsa")
kegg_names <- limma::getKEGGPathwayNames(species = "hsa")
kegg_links$ensembl <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = kegg_links$GeneID,
  column = "ENSEMBL",
  keytype = "ENTREZID",
  multiVals = "first"
)
kegg_names$Term_Name <- sub(" - Homo sapiens \\(human\\)$", "", kegg_names$Description)
kegg_merged <- merge(kegg_links, kegg_names[, c("PathwayID", "Term_Name")], by = "PathwayID")

kegg_gene2cat <- na.omit(data.frame(
  gene = kegg_merged$ensembl,
  category = paste0("KEGG:", kegg_merged$PathwayID, " - ", kegg_merged$Term_Name),
  stringsAsFactors = FALSE
))
kegg_gene2cat <- unique(kegg_gene2cat)

go_kegg <- goseq(pwf, gene2cat = kegg_gene2cat)
go_kegg$padj <- ave(
  go_kegg$over_represented_pvalue,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_kegg <- go_kegg[go_kegg$padj<0.05,]
go_kegg$Source <- sub(":.*", "", go_kegg$category)
go_kegg$ID <- sub(" - .*", "", sub("^.*?:", "", go_kegg$category))
go_kegg$Term_Name <- sub("^.*? - ", "", go_kegg$category)

go_kegg$DEgenes <- sapply(go_kegg$category, function(go_id){
  paste(intersect(kegg_gene2cat[kegg_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})

##4.4.combine all enrichment analysis results
go_res <- rbind(go_gmt, go_kegg)
write_csv(go_res, 'GOEA_all_deg_v1.csv')

##==================================================##
####5. GO enrichment analysis using VDA upregulated genes only#####
##==================================================##
##5.1 set up pwf object with goseq
bg_genes_temp$DEG_up <- ifelse(bg_genes_temp$zebrafish_gene_id %in% unique(df_deg[df_deg$log2FoldChange>0, ]$gene), 1, 0)
dat <- bg_genes_temp%>%arrange(desc(DEG),desc(mean_exp))%>%distinct(human_ens, .keep_all=TRUE)
DEgenes <- dat$DEG_up
names(DEgenes) <- dat$human_ens
expression_bias <- dat$mean_exp
names(expression_bias) <- dat$human_ens
stopifnot(identical(names(DEgenes), names(expression_bias)))
pwf <- nullp(
  DEgenes,
  bias.data = expression_bias,
  plot.fit = TRUE
)
##5.2 enrichment analysis using gprofile archived data
go_gmt_up <- goseq(pwf, gene2cat = full_gprofiler_gene2cat)
go_gmt_up$ID <- sub("^GO_", "GO:", sub(" - .*", "", go_gmt_up$category))
go_gmt_up$Term_Name <- sub("^.*? - ", "", go_gmt_up$category)
go_gmt_up$Source <- id_to_source$Source[match(go_gmt_up$ID, id_to_source$ID)]
go_gmt_up$padj <- ave(
  go_gmt_up$over_represented_pvalue,
  go_gmt_up$Source,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_gmt_up<-go_gmt_up[go_gmt_up$padj<0.05,]
go_gmt_up$DEgenes <- sapply(go_gmt_up$category, function(go_id){
  paste(intersect(full_gprofiler_gene2cat[full_gprofiler_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})
##5.3 enrichment analysis using KEGG database
go_kegg_up <- goseq(pwf, gene2cat = kegg_gene2cat)
go_kegg_up$padj <- ave(
  go_kegg_up$over_represented_pvalue,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_kegg_up <- go_kegg_up[go_kegg_up$padj<0.05,]
go_kegg_up$Source <- sub(":.*", "", go_kegg_up$category)
go_kegg_up$ID <- sub(" - .*", "", sub("^.*?:", "", go_kegg_up$category))
go_kegg_up$Term_Name <- sub("^.*? - ", "", go_kegg_up$category)
go_kegg_up$DEgenes <- sapply(go_kegg_up$category, function(go_id){
  paste(intersect(kegg_gene2cat[kegg_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})

##5.4.combine all enrichment analysis results
go_up_res <- rbind(go_gmt_up, go_kegg_up)
write_csv(go_up_res, 'GOEA_up_deg_v1.csv')

##==================================================##
####6. GO enrichment analysis using VDA down-regulated genes only#####
##==================================================##
##6.1 set up pwf object with goseq
bg_genes_temp$DEG_down <- ifelse(bg_genes_temp$zebrafish_gene_id %in% unique(df_deg[df_deg$log2FoldChange<0, ]$gene), 1, 0)
dat <- bg_genes_temp%>%arrange(desc(DEG),desc(mean_exp))%>%distinct(human_ens, .keep_all=TRUE)
DEgenes <- dat$DEG_down
names(DEgenes) <- dat$human_ens
expression_bias <- dat$mean_exp
names(expression_bias) <- dat$human_ens
stopifnot(identical(names(DEgenes), names(expression_bias)))
pwf <- nullp(
  DEgenes,
  bias.data = expression_bias,
  plot.fit = TRUE
)
##6.2 enrichment analysis using gprofile archived data
go_gmt_down <- goseq(pwf, gene2cat = full_gprofiler_gene2cat)
go_gmt_down$ID <- sub("^GO_", "GO:", sub(" - .*", "", go_gmt_down$category))
go_gmt_down$Term_Name <- sub("^.*? - ", "", go_gmt_down$category)
go_gmt_down$Source <- id_to_source$Source[match(go_gmt_down$ID, id_to_source$ID)]
go_gmt_down$padj <- ave(
  go_gmt_down$over_represented_pvalue,
  go_gmt_down$Source,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_gmt_down<-go_gmt_down[go_gmt_down$padj<0.05,]
go_gmt_down$DEgenes <- sapply(go_gmt_down$category, function(go_id){
  paste(intersect(full_gprofiler_gene2cat[full_gprofiler_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})
##6.3 enrichment analysis using KEGG database
go_kegg_down <- goseq(pwf, gene2cat = kegg_gene2cat)
go_kegg_down$padj <- ave(
  go_kegg_down$over_represented_pvalue,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_kegg_down <- go_kegg_down[go_kegg_down$padj<0.05,]
go_kegg_down$Source <- sub(":.*", "", go_kegg_down$category)
go_kegg_down$ID <- sub(" - .*", "", sub("^.*?:", "", go_kegg_down$category))
go_kegg_down$Term_Name <- sub("^.*? - ", "", go_kegg_down$category)
go_kegg_down$DEgenes <- sapply(go_kegg_down$category, function(go_id){
  paste(intersect(kegg_gene2cat[kegg_gene2cat$category==go_id,]$gene, names(DEgenes)[DEgenes==1]), collapse = '|')
})

##6.4.combine all enrichment analysis results
go_down_res <- rbind(go_gmt_down, go_kegg_down)


##===========================##
## 7.Plot Enriched GO terms ##
##===========================##
target_terms<-c('GO:0005184','GO:0007218','GO:0098992','HPA:0260141','hsa04080')
df_plot<-go_res[go_res$ID %in% target_terms,]
df_plot <- df_plot[order(df_plot$Source),]
df_plot$log10_pvalue<-log(df_plot$padj,base=10)*(-1)
df_plot$color<-c("#003f5c","#58508d","#bc5090","#ff6361","#ffa600")
fig <- plot_ly(width=600, height = 600, 
               df_plot, x = ~Term_Name, y = ~log10_pvalue, type = 'bar', name = '',
               marker=list(color = df_plot$color))%>%
  layout(margin = list(l = 0,r = 0,b = 0,t = 0),
         yaxis = list(title = '',showticks=T,showticklabels=F,showgrid=F), xaxis = list(categoryarray=~Term_Name,title='',showticklabels=F)
  )
fig




##===================================================================##
## 7.Enrichment analysis of other NPGs without differential expression ##
##===================================================================##

##7.1 enrichment analysis using GO database
denpg <- go_res[go_res$ID %in% c('GO:0007218', 'GO:0005184','GO:0098992', 'hsa04080', 'HPA:0260141'),]$DEgenes
denpg <- unique(unname(do.call(c,sapply(denpg, function(x)str_split(x, '\\|')))))
denpg <- unique(bg_genes_temp[bg_genes_temp$human_ens %in% denpg,]$human_symbol)
npg <- read_excel('/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/experiments/Database/All_neuropeptide_genes.xlsx')
non_denpg <- setdiff(unique(npg$`Approved symbol`), denpg)

bg_genes_temp$non_denpg <- ifelse(bg_genes_temp$human_symbol %in% non_denpg, 1, 0)
dat <- bg_genes_temp%>%arrange(desc(non_denpg),desc(mean_exp))%>%distinct(human_ens, .keep_all=TRUE)
Ndenpg <- dat$non_denpg
names(Ndenpg) <- dat$human_ens
expression_bias <- dat$mean_exp
names(expression_bias) <- dat$human_ens
stopifnot(identical(names(Ndenpg), names(expression_bias)))

pwf <- nullp(
  Ndenpg,
  bias.data = expression_bias,
  plot.fit = TRUE
)
go_nondenpg <- goseq(pwf, gene2cat = full_gprofiler_gene2cat)
go_nondenpg$ID <- sub("^GO_", "GO:", sub(" - .*", "", go_nondenpg$category))
go_nondenpg$Term_Name <- sub("^.*? - ", "", go_nondenpg$category)
go_nondenpg$Source <- id_to_source$Source[match(go_nondenpg$ID, id_to_source$ID)]
go_nondenpg$padj <- ave(
  go_nondenpg$over_represented_pvalue,
  go_nondenpg$Source,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_nondenpg<-go_nondenpg[go_nondenpg$padj<0.05,]
go_nondenpg$DEgenes <- sapply(go_nondenpg$category, function(go_id){
  paste(intersect(full_gprofiler_gene2cat[full_gprofiler_gene2cat$category==go_id,]$gene, names(Ndenpg)[Ndenpg==1]), collapse = '|')
})

##7.2 enrichment analysis using KEGG database
go_kegg_nondenpg <- goseq(pwf, gene2cat = kegg_gene2cat)
go_kegg_nondenpg$padj <- ave(
  go_kegg_nondenpg$over_represented_pvalue,
  FUN = function(p) p.adjust(p, method = "BH")
)
go_kegg_nondenpg <- go_kegg_nondenpg[go_kegg_nondenpg$padj<0.05,]
go_kegg_nondenpg$Source <- sub(":.*", "", go_kegg_nondenpg$category)
go_kegg_nondenpg$ID <- sub(" - .*", "", sub("^.*?:", "", go_kegg_nondenpg$category))
go_kegg_nondenpg$Term_Name <- sub("^.*? - ", "", go_kegg_nondenpg$category)
go_kegg_nondenpg$DEgenes <- sapply(go_kegg_nondenpg$category, function(go_id){
  paste(intersect(kegg_gene2cat[kegg_gene2cat$category==go_id,]$gene, names(Ndenpg)[Ndenpg==1]), collapse = '|')
})


##6.4.combine all enrichment analysis results
go_nondenpg_res <- rbind(go_nondenpg, go_kegg_nondenpg)
write_csv(go_nondenpg_res, '/Users/jialexu/Desktop/Project2GWAS-BehvaioralGenetics/doc/submission_2025/NC_sub/temp_tables/GOEA_nondenpg_v1.csv')

