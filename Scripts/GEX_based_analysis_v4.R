library(Seurat)
library(SeuratData)
library(cowplot)
library(dplyr)
library(DESeq2)
library(SeuratWrappers)
library(reticulate)
library(scater)
library(readxl)
library(scCustomize)
library("grid") 
library("gridExtra") 
library("cowplot")
`%notin%` <- Negate(`%in%`)

gex.combined.hicat<-readRDS("./processed_data/snRNA_Analysis/gex.combined.hicat.rds")

####PART 1. Seurat object Create####

#step 1. create a function to make Seurat object using h5 file###
seurat_obj_create<-function(h5_filename, project_name, category){
  seurat_object.data<-Read10X_h5(h5_filename, use.names = TRUE, unique.features = TRUE)
  seurat_object<-CreateSeuratObject(counts = seurat_object.data, assay = "RNA", project=project_name, min.cells=3, min.features = 200)
  seurat_object[["category"]]<-category
  seurat_object[["percent.mt"]] <- PercentageFeatureSet(seurat_object, pattern = "^mt-")
  
  ##setup threshold of 3 MADs for nFeature_RNA, nCount_RNA and percent.mt
  lower_nFeature_RNA = attr(isOutlier(seurat_object$nFeature_RNA, log=TRUE, type="both"), "thresholds")[[1]]
  upper_nFeature_RNA = attr(isOutlier(seurat_object$nFeature_RNA, log=TRUE, type="both"), "thresholds")[[2]]
  
  lower_nCount_RNA = attr(isOutlier(seurat_object$nCount_RNA, log=TRUE, type="both"), "thresholds")[[1]]
  upper_nCount_RNA = attr(isOutlier(seurat_object$nCount_RNA, log=TRUE, type="both"), "thresholds")[[2]]
  
  ##filter cells with the thresholds
  seurat_object<-subset(seurat_object,subset = nFeature_RNA>lower_nFeature_RNA & nFeature_RNA<upper_nFeature_RNA)
  seurat_object<-subset(seurat_object,subset = nCount_RNA>lower_nCount_RNA & nCount_RNA<upper_nCount_RNA)
  seurat_object<-subset(seurat_object,subset = percent.mt<5)

  seurat_object.data<-Read10X_h5(h5_filename, use.names = FALSE, unique.features = TRUE)
  seurat_object_new<-CreateSeuratObject(counts = seurat_object.data, assay = "RNA", project=project_name, min.cells=3, min.features = 200)
  seurat_object_new[["category"]]<-category
  seurat_object_new<-subset(seurat_object_new, cells = rownames(seurat_object@meta.data))
  seurat_object_new@meta.data$percent.mt<-seurat_object@meta.data$percent.mt
  return (seurat_object_new)
  #seurat_object<-subset(seurat_object,subset = nFeature_RNA>200 & nFeature_RNA<2500 & percent.mt<5)
  
}

#step 2. create a Seurat object for each GEX library
s01_gex<-seurat_obj_create('s01_filtered_feature_bc_matrix.h5', 'GEX_s01', 'SDA')
s02_gex<-seurat_obj_create('s02_filtered_feature_bc_matrix.h5', 'GEX_s02', 'SDA')
s03_gex<-seurat_obj_create('s03_filtered_feature_bc_matrix.h5', 'GEX_s03', 'VDA')
s04_gex<-seurat_obj_create('s04_filtered_feature_bc_matrix.h5', 'GEX_s04', 'SDA')
s05_gex<-seurat_obj_create('s05_filtered_feature_bc_matrix.h5', 'GEX_s05', 'VDA')
s06_gex<-seurat_obj_create('s06_filtered_feature_bc_matrix.h5', 'GEX_s06', 'SDA')
s07_gex<-seurat_obj_create('s07_filtered_feature_bc_matrix.h5', 'GEX_s07', 'VDA')
s08_gex<-seurat_obj_create('s08_filtered_feature_bc_matrix.h5', 'GEX_s08', 'VDA')

#step 3. put all the libraries together in one seurat object
seurat_obj_list = c(s02_gex,s03_gex,s04_gex,s05_gex,s06_gex,s07_gex,s08_gex)

###step 3.1 exclude doublets using DoubletFinder###
library(DoubletFinder)
DltFd<-function(seurat_obj){
  seurat_obj_norm <- NormalizeData(seurat_obj)
  seurat_obj_norm <- FindVariableFeatures(seurat_obj_norm, selection.method = "vst", nfeatures = 2000)
  seurat_obj_norm <- ScaleData(seurat_obj_norm)
  seurat_obj_norm <- RunPCA(seurat_obj_norm,assay="RNA",npcs= 100, features = VariableFeatures(object = seurat_obj_norm))
  seurat_obj_norm <- RunUMAP(seurat_obj_norm, assay="RNA", dims = 1:dim(seurat_obj_norm@reductions$pca)[2], reduction = "pca", reduction.name = "umap.unintegrated")
  seurat_obj_norm <- FindNeighbors(seurat_obj_norm, assay= "RNA", dims = 1:dim(seurat_obj_norm@reductions$pca)[2], reduction = "pca")
  seurat_obj_norm <- FindClusters(seurat_obj_norm, assay= "RNA", resolution = 0.5, graph.name= 'RNA_snn',cluster.name = "unintegrated_clusters")
  
  sweep.res.s01 <- paramSweep(seurat_obj_norm, PCs = 1:dim(seurat_obj_norm@reductions$pca)[2], sct = FALSE)
  sweep.stats.s01 <- summarizeSweep(sweep.res.s01, GT = FALSE)
  bcmvn.s01 <- find.pK(sweep.stats.s01)
  
  homotypic.prop <- modelHomotypic(seurat_obj_norm@meta.data$unintegrated_clusters)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi <- round(0.075*nrow(seurat_obj_norm@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  seurat_obj_norm <- doubletFinder(seurat_obj_norm, PCs = 1:dim(seurat_obj_norm@reductions$pca)[2], pN = 0.25, 
                                   pK = as.numeric(as.character(bcmvn.s01[order(bcmvn.s01$BCmetric,decreasing=TRUE),]$pK))[[1]], 
                                   nExp = nExp_poi.adj, sct = FALSE)
  
  return (seurat_obj_norm)
}

doublet_cells_all<-list()
for (seurat_obj in c(s01_gex, seurat_obj_list)){
  temp<-DltFd(seurat_obj)
  target_col<-colnames(temp@meta.data)[grepl("DF.classifications_", colnames(temp@meta.data))]
  doublet_cells<-colnames(subset(temp, subset=!!sym(target_col)=='Doublet'))
  doublet_cells<-paste(strsplit(seurat_obj@project.name,"_")[[1]][2], doublet_cells, sep="_")
  doublet_cells_all<-c(unlist(doublet_cells_all),unlist(doublet_cells))
}

gex.combined<-merge(s01_gex,y=seurat_obj_list, add.cell.ids = c("s01", "s02", "s03", "s04", "s05", "s06", "s07", "s08"), project = "gex")
gex.combined$DoubletFinder<-ifelse(test=colnames(gex.combined) %in% doublet_cells_all, yes = 'y', no = 'n')
gex.combined<-subset(gex.combined, subset=DoubletFinder=='n')
gex.combined

#visualize QC
table(gex.combined$category)
VlnPlot(gex.combined, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)
plot1 <- FeatureScatter(gex.combined, feature1 = "nCount_RNA", feature2 = "percent.mt", group.by = 'orig.ident', split.by = 'category')
plot2 <- FeatureScatter(gex.combined, feature1 = "nCount_RNA", feature2 = "nFeature_RNA",group.by = 'orig.ident', split.by = 'category')
plot1
plot2
#step 3.2 reformat gene names
df_genename<-data.frame(rownames(gex.combined@assays$RNA))
colnames(df_genename)<-c('ensembl_id')
ensembl2genesymbol<- read.table("ensembl2genesymbol.txt",sep=",",header=T)
rownames(ensembl2genesymbol)<-paste(ensembl2genesymbol$gene_symbol, ensembl2genesymbol$ensembl_id, sep='-')
df_genename$gene_symbol<-rownames(ensembl2genesymbol[match(df_genename$ensembl_id,table=ensembl2genesymbol$ensembl_id),])
df_genename$final_symbol<-ifelse(grepl('NA', df_genename$gene_symbol), df_genename$ensembl_id, df_genename$gene_symbol)
rownames(gex.combined@assays$RNA)<-df_genename$final_symbol
#step 4. normalize data s
#step 4.1 run regular normalization method
gex.combined<-NormalizeData(gex.combined)
gex.combined<-FindVariableFeatures(gex.combined)
top10 <- head(VariableFeatures(gex.combined), 10)
plot1 <- VariableFeaturePlot(gex.combined)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2
#step 4.2 run PCA with defined variable genes 
###define your own set of variable genes
cluster_genes = unique(c(VariableFeatures(subset_gex.combined), VariableFeatures(gex.combined),X8k_mous_deg$zgene_id))
cluster_genes = intersect(cluster_genes, rownames(gex.combined))
gex.combined<-ScaleData(gex.combined, features = cluster_genes)
gex.combined<-RunPCA(gex.combined, assay="RNA",npcs= 100, features = cluster_genes)

######################## PART 2. Integrate seurat objects ########################
#combine with Harmony###
options(future.globals.maxSize = 3e+09)
gex.combined <- IntegrateLayers(
  object = gex.combined, method = HarmonyIntegration,assay="RNA",
  orig.reduction = "pca", new.reduction = "harmony",
  verbose = FALSE, features = cluster_genes,
)
gex.combined[['RNA']]<- JoinLayers(gex.combined[["RNA"]])
gex.combined <- FindNeighbors(gex.combined, assay="RNA", reduction = "harmony", dims = 1:100)
gex.combined <- FindClusters(gex.combined, assay="RNA", graph.name= 'RNA_snn',resolution = 2, cluster.name = "harmony_clusters_pca_2")
gex.combined <- RunUMAP(gex.combined, assay="RNA", reduction = "harmony", dims = 1:100, 
                        reduction.name = "umap.harmony",set.seed(100),n.epochs = 1000, min.dist = 0.5)
p3 <- DimPlot(
  gex.combined,
  reduction = "umap.harmony",
  group.by = c("harmony_clusters_pca_2"),
  label.size = 5, label = TRUE
)+NoLegend()
p3

#find markers
gex.combined <- readRDS("./processed_data/gex.combined.hicat.rds")
Idents(gex.combined)<-"cluster"
gex.combined<-JoinLayers(gex.combined, assay = "RNA")
markers<-FindAllMarkers(gex.combined, assay = "RNA")
hcr_genes <- read_excel('./processed_data/ClusteringAndAnnotation/cell_annotation.xlsx', sheet = 'HCR_genes')
markers$hcr<-ifelse(markers$gene %in% hcr_genes[[1]], 'y', 'n')
markers$pct_en<-(markers$pct.1-markers$pct.2)/markers$pct.1
write.csv(markers, './processed_data/ClusteringAndAnnotation/marker_genes_20260305.csv')

marker_genes <- read.csv('./processed_data/marker_genes_20241225.csv')
cell_annotation <-read_excel("./processed_data/cell_annotation.xlsx")
marker_genes <- merge(marker_genes, cell_annotation, by='harmony_clusters_pca_2', all.x=TRUE)
marker_genes <- marker_genes[!is.na(marker_genes$`HCR_genes,NN_marker_genes`),]
temp_list <- c()
for(i in 1:length(unique(marker_genes$`HCR_genes,NN_marker_genes`))){
  temp_list <- c(temp_list,str_split(unique(marker_genes$`HCR_genes,NN_marker_genes`)[i], ',')[[1]])
}
temp_list <- unique(temp_list)
df_marker_genes <- c()
for(cluster_id in unique(marker_genes$cluster)){
  temp_marker_gene <- marker_genes[marker_genes$cluster==cluster_id,]$`HCR_genes,NN_marker_genes`[1]
  temp_marker_gene <- str_split(temp_marker_gene, ',')[[1]]
  df_temp <- marker_genes[marker_genes$cluster==cluster_id,]
  df_temp <- df_temp[lapply(df_temp$gene, function(x)str_split_i(x, '-ENSDAR',1)) %in% temp_marker_gene, ]
  df_temp <- df_temp[order(df_temp$pct.1,decreasing = TRUE),][1,]
  df_marker_genes <-rbind(df_marker_genes,df_temp)
}


####Define clusters with neurotrasmitter genes####
##step 1. define nuerotrasimitter type ('nt_type') to each cell cluster
nt_genes <- read_excel('./processed_data/ClusteringAndAnnotation/cell_annotation.xlsx', sheet = "nt_genes")
nt_label<-function(marker_genes, cluster){
  marker_genes<-marker_genes[marker_genes$cluster==cluster,]
  temp<-marker_genes[marker_genes$avg_log2FC>0.5|marker_genes$pct.1>0.15,]
  cluster_nt_genes<-nt_genes[nt_genes$zGene_id %in% intersect(temp$gene, nt_genes$zGene_id),]
  nt_type_list<-list()
  for(nt_type in unique(cluster_nt_genes$nt_type_label)){
    function_genes<-cluster_nt_genes[cluster_nt_genes$nt_type_label==nt_type, ]
    enzyme_genes<-function_genes[grepl('enzyme', function_genes$gene_type),]$gene_type
    tp_genes<-function_genes[function_genes$gene_type=='transporter',]$gene_type
    
    if (nt_type %in% c('Glu', 'Glyc') & "transporter" %in% tp_genes){
      nt_type_list<-paste(nt_type,nt_type_list, sep='-')
    }
    
    if (nt_type %in% c('Dopa','Sero') & "transporter" %in% tp_genes & 'enzyme1' %in% enzyme_genes & 'enzyme2' %in% enzyme_genes){
      nt_type_list<-paste(nt_type,nt_type_list, sep='-')
    }
    if (nt_type %in% c('GABA','Chol', 'Nora','Hist')& "transporter" %in% tp_genes & "enzyme1" %in% enzyme_genes){
      nt_type_list<-paste(nt_type,nt_type_list, sep='-')
    }
    
  }
  if (length(nt_type_list)>0){return (nt_type_list)}
  else {return ("na")}
}


##step 2.1 assign nt_type to each cell##
temp_list<-list()
for (cluster in unique(gex.combined$harmony_clusters_pca_2)){
  temp<-gex.combined@meta.data[colnames(subset(gex.combined,subset=harmony_clusters_pca_2==cluster)),]
  temp$nt_type_pca<-nt_label(markers,cluster)
  temp_list<-rbind(temp_list,temp)
}
gex.combined<-AddMetaData(gex.combined, temp_list)

p <- DimPlot(
  subset(gex.combined),
  reduction = "umap.harmony",
  group.by = c("nt_type_pca"),
  label.size = 5, label = FALSE,
  #cols = DiscretePalette_scCustomize(num_colors = 26, palette = "alphabet2")[c(8,15,19,20,18,25,17,10,7,9,23,24,21)]
)
p

####remove clusters less than 10 cells in one sample####
bad_cluster_list<-c()
for (sample in unique(gex.combined$orig.ident)){
  bad_clusters<-table(subset(gex.combined, subset=orig.ident==sample)$harmony_clusters_pca_2)
  bad_clusters<-as.numeric(names(bad_clusters[bad_clusters<10]))
  bad_cluster_list<-c(bad_cluster_list,bad_clusters)
}
`%notin%` <- Negate(`%in%`)
gex.combined<-subset(gex.combined, subset=harmony_clusters %notin% unique(bad_cluster_list))
p3 <- DimPlot(
  gex.combined,
  reduction = "umap.harmony",
  group.by = c("harmony_clusters"),
  label.size = 5, label = TRUE
)+NoLegend()
p3


####pairwise marker genes between clusters####

gex.combined.hicat <- readRDS('./processed_data/gex.combined.hicat.rds')
Idents(gex.combined.hicat)<-'cluster'

pw_mg<-function(cluster_1, cluster_2, seuobj){
  
  df_temp<-FindMarkers(seuobj, ident.1 = cluster_1, ident.2=cluster_2,logfc.threshold = 1)
  df_temp$pct_en<-ifelse(df_temp$avg_log2FC<0, (df_temp$pct.2-df_temp$pct.1)/df_temp$pct.2,(df_temp$pct.1-df_temp$pct.2)/df_temp$pct.1)
  df_temp$pct_main<-ifelse(df_temp$avg_log2FC<0,df_temp$pct.2, df_temp$pct.1)
  df_temp$up_cluster<-ifelse(df_temp$avg_log2FC<0,cluster_2, cluster_1)
  df_temp$down_cluster<-ifelse(df_temp$avg_log2FC<0,cluster_1, cluster_2)
  df_temp_flt<-df_temp[df_temp$pct_main>0.4&df_temp$pct_en>0.5&df_temp$p_val_adj<0.01,]
  if (dim(df_temp_flt)[1]>0){
    df_temp_flt$gene<-rownames(df_temp_flt)
    return (df_temp_flt)
  }
}
cluster_list<-unique(gex.combined.hicat$cluster)
cluster_list<-cluster_list[!is.na(cluster_list)]
res_list <-c()
for(i in 1:length(cluster_list)){
  cluster_1<-cluster_list[[i]]
  for (j in (i+1):length(cluster_list)){
    cluster_2<-cluster_list[[j]]
    res_list<-rbind(res_list, pw_mg(cluster_1, cluster_2, gex.combined.hicat))
  }
  print(i)
}
saveRDS(res_list, "./processed_data/pairwise_marker_genes_20251117.rds")

#compute pairwise distance between two clusters based on differentially expressed genes
df_distance <- data.frame(matrix(NA,ncol = length(cluster_list),
                                 nrow = length(cluster_list)))
colnames(df_distance) <- cluster_list
rownames(df_distance) <- cluster_list
for(i in 1:length(cluster_list)){
  cluster_1<-cluster_list[[i]]
  for (j in (i+1):length(cluster_list)){
    cluster_2<-cluster_list[[j]]
    df_temp <- rbind(res_list[(res_list$up_cluster==cluster_1)&(res_list$down_cluster==cluster_2),], res_list[(res_list$up_cluster==cluster_2)&(res_list$down_cluster==cluster_1),])
    if(dim(df_temp)[1]>0){
      df_temp$p_val_adj<-sapply(df_temp$p_val_adj, function(x)(log10(x)*-1))
      df_temp$p_val_adj<-sapply(df_temp$p_val_adj, function(x)(min(x, 20)))
      descore <- sum(df_temp$p_val_adj)
      df_distance[cluster_1, cluster_2] = descore
      df_distance[cluster_2, cluster_1] = descore
    }
  }
}
saveRDS(df_distance, "./processed_data/pairwise_distance_20251117.rds")



#find clusters with more than eight DEGs against any other clusters####
onecluster_seu<-JoinLayers(onecluster_seu, assay = "RNA")
Idents(onecluster_seu)<-"rc_1"
deg_num_list_all<-c()
for(test_cluster in unique(onecluster_seu$rc_1)){
  print(test_cluster)
  deg_num_list<-c()
  for (other_cluster in unique(onecluster_seu$rc_1)){
    temp<-FindMarkers(onecluster_seu,ident.1 =0, ident.2 = 1,assay = "RNA")
    if(dim(temp)[[1]]==0){
      deg_num_list<-c(deg_num_list, 0)
    }
    else{
      temp$pct_en<-(temp$pct.1-temp$pct.2)/temp$pct.1
      deg_num<-dim(temp%>%filter(abs(temp$avg_log2FC)>1&temp$`pct.1`>0.4&temp$pct_en>0.7&temp$p_val_adj<0.01)%>%filter(cluster==test_cluster))[[1]]
      deg_num<-c(deg_num_list, deg_num)
    }
  deg_num_list_all<-cbind(deg_num_list_all,deg_num_list)
  }
}



####manually annotate each cluster based on in situ data####
anatomy<-read_excel('cell_annotation.xlsx', sheet = 'anatomical_location',col_names = TRUE, range="A1:D100")
anatomy<-na.omit(anatomy)
test<-subset_gex.combined
test@meta.data['level1_anotomical_mask']<-'NA'
cellnames<-colnames(subset(test, subset=re_harmony_clusters %in% anatomy[anatomy$brain_region=='forebrain',]$main_cluster))
test@meta.data['level1_anotomical_mask']<-ifelse(colnames(test) %in% cellnames, "forebrain", test$level1_anotomical_mask)

cellnames<-colnames(subset(test, subset=re_harmony_clusters %in% anatomy[anatomy$brain_region=='hindbrain',]$main_cluster))
test@meta.data['level1_anotomical_mask']<-ifelse(colnames(test) %in% cellnames, "hindbrain", test$level1_anotomical_mask)

cellnames<-colnames(subset(test, subset=re_harmony_clusters %in% anatomy[anatomy$brain_region=='midbrain',]$main_cluster))
test@meta.data['level1_anotomical_mask']<-ifelse(colnames(test) %in% cellnames, "midbrain", test$level1_anotomical_mask)
table(test$level1_anotomical_mask)

p1 <- DimPlot(
  test,
  reduction = "re_umap.harmony",
  group.by = c("level1_anotomical_mask"),
  label.size = 5, label = TRUE
)+NoLegend()+xlim(-15,10)+ylim(-10,10)
p1

## step 7. find markers between two adjacent clusters
clsuter1<-'re_5'
clsuter2<-'re_6'
temp<-FindMarkers(subset(gex.combined,subset=DoubletFinder=='n'), 
                  ident.1 = colnames(subset(subset_gex.combined, subset=re_harmony_clusters==clsuter1)),
                  ident.2 = colnames(subset(subset_gex.combined, subset=re_harmony_clusters==clsuter2)),
                  assay = "RNA")
temp<-temp[abs(temp$avg_log2FC)>1,]
temp$gene<-rownames(temp)
temp$cluster1<-clsuter1
temp$cluster2<-clsuter2
temp$hcr<-ifelse(str_split_i(temp$gene, "-ENSDARG",1) %in% hcr_genes[[1]], 'y', 'n')
temp$forebrain<-ifelse(str_split_i(temp$gene, "-ENSDARG",1) %in% fb_genes$gene, 'y', 'n')

##save subset object
SaveSeuratRds(subset_gex.combined, file='subset_gex.combined_20241025')



###############################Cell type enrichment analysis##############################
##create a function to perform cell cluster enrichment analysis (ccea) between categories
ccea<-function(seurat_obj, category,clusters){
  
  all_cluster_res<-c()
  ## perform fisher exact test for each cluster
  for (one_cluster in unique(seurat_obj@meta.data[[clusters]])){
    print (one_cluster)
    total<-rbind(total = table(seurat_obj[[category]]))
    total<-table(seurat_obj[[category]])
    res<-table(subset(seurat_obj, subset = !!sym(clusters) == one_cluster)[[category]])
    count_df<-rbind(res,total)
    count_df<-rbind(count_df, count_df[2,]-count_df[1,])[c(1,3),]
    rownames(count_df)<-c("in_cluster", "out_cluster")
    count_df<-cbind(count_df, total = rowSums(count_df))
    final_res_list<-c()
    for(sample_id in colnames(count_df)[(dim(count_df)[2]*(-1))]){
      test_df<-cbind(count_df[,sample_id], count_df[,'total']-count_df[,sample_id])
      p_val<-fisher.test(test_df)$p.value
      final_res<-data.frame(matrix(c(one_cluster, sample_id, test_df[1,], test_df[2,] ,p_val), nrow=1))
      colnames(final_res)<-c('cluster', 'sample_id', 'sample_in_cluster', 'other_in_cluster','sample_out_cluster', 'other_out_cluster', 'pval')
      final_res_list<-rbind(final_res_list, final_res)
    }
    all_cluster_res<-rbind(all_cluster_res, final_res_list)
  }
  all_cluster_res$padj<-p.adjust(all_cluster_res$pval)
  return (all_cluster_res)
}
ccea_sample<-ccea(subset(gex.combined,subset=orig.ident %in% c("GEX_s01","GEX_s02","GEX_s03","GEX_s05","GEX_s06","GEX_s07")),'category', 'harmony_clusters_pca_2')
write.csv(ccea_sample, row.names = FALSE, "ccea_samples_20241225.csv")

###############################Session End######################################

###DoubletFinder####

library(DoubletFinder)
DltFd<-function(seurat_obj){
  seurat_obj_norm <- NormalizeData(seurat_obj)
  seurat_obj_norm <- FindVariableFeatures(seurat_obj_norm, selection.method = "vst", nfeatures = 2000)
  seurat_obj_norm <- ScaleData(seurat_obj_norm)
  seurat_obj_norm <- RunPCA(seurat_obj_norm,assay="RNA",npcs= 100, features = VariableFeatures(object = seurat_obj_norm))
  seurat_obj_norm <- RunUMAP(seurat_obj_norm, assay="RNA", dims = 1:dim(seurat_obj_norm@reductions$pca)[2], reduction = "pca", reduction.name = "umap.unintegrated")
  seurat_obj_norm <- FindNeighbors(seurat_obj_norm, assay= "RNA", dims = 1:dim(seurat_obj_norm@reductions$pca)[2], reduction = "pca")
  seurat_obj_norm <- FindClusters(seurat_obj_norm, assay= "RNA", resolution = 0.5, graph.name= 'RNA_snn',cluster.name = "unintegrated_clusters")
  
  sweep.res.s01 <- paramSweep(seurat_obj_norm, PCs = 1:dim(seurat_obj_norm@reductions$pca)[2], sct = FALSE)
  sweep.stats.s01 <- summarizeSweep(sweep.res.s01, GT = FALSE)
  bcmvn.s01 <- find.pK(sweep.stats.s01)
  
  homotypic.prop <- modelHomotypic(seurat_obj_norm@meta.data$unintegrated_clusters)           ## ex: annotations <- seu_kidney@meta.data$ClusteringResults
  nExp_poi <- round(0.075*nrow(seurat_obj_norm@meta.data))  ## Assuming 7.5% doublet formation rate - tailor for your dataset
  nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  seurat_obj_norm <- doubletFinder(seurat_obj_norm, PCs = 1:dim(seurat_obj_norm@reductions$pca)[2], pN = 0.25, 
                                   pK = as.numeric(as.character(bcmvn.s01[order(bcmvn.s01$BCmetric,decreasing=TRUE),]$pK))[[1]], 
                                   nExp = nExp_poi.adj, sct = FALSE)
  
  return (seurat_obj_norm)
}

doublet_cells_all<-list()
for (seurat_obj in c(s01_gex, seurat_obj_list)){
  temp<-DltFd(seurat_obj)
  target_col<-colnames(temp@meta.data)[grepl("DF.classifications_", colnames(temp@meta.data))]
  doublet_cells<-colnames(subset(temp, subset=!!sym(target_col)=='Doublet'))
  doublet_cells<-paste(strsplit(seurat_obj@project.name,"_")[[1]][2], doublet_cells, sep="_")
  doublet_cells_all<-c(unlist(doublet_cells_all),unlist(doublet_cells))
}
gex.combined$DoubletFinder<-ifelse(test=colnames(gex.combined) %in% doublet_cells_all, yes = 'y', no = 'n')

p3 <- DimPlot(
  subset(gex.combined,subset=DoubletFinder=='n'),
  reduction = "umap.harmony",
  group.by = c("harmony_clusters"),
  label.size = 5, label = TRUE
)+NoLegend()
p3


VlnPlot(gex.combined, group.by = 'category', split.by = "DoubletFinder",
        features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
        ncol = 3, pt.size = 0) + theme(legend.position = 'right')+NoLegend()

gex.combined<-JoinLayers(gex.combined, assay = "RNA")
SaveSeuratRds(subset(gex.combined,subset=DoubletFinder=='n'), file='gex.combined_rd_20241025')

write.csv(markers_rd, row.names = FALSE, "markers_rd.csv")



####add annotation information to the metadata####
#add information about cell types 
temp_list<-list()
for (cluster in unique(cell_annotation$harmony_clusters_pca_2)){
  temp<-gex.combined@meta.data[colnames(subset(gex.combined,subset=harmony_clusters_pca_2==cluster[[1]])),]
  temp$class<-cell_annotation[cell_annotation$harmony_clusters_pca_2==cluster,]$class
  temp$subclass<-cell_annotation[cell_annotation$harmony_clusters_pca_2==cluster,]$subclass
  temp$cluster<-cell_annotation[cell_annotation$harmony_clusters_pca_2==cluster,]$cluster
  temp$anatomy<-cell_annotation[cell_annotation$harmony_clusters_pca_2==cluster,]$anatomy
  temp$nt_type_new<-cell_annotation[cell_annotation$harmony_clusters_pca_2==cluster,]$nt_type
  temp_list<-rbind(temp_list,temp)
}
gex.combined<-AddMetaData(gex.combined, temp_list)

color_list<-c("#DB00FA","#FA0098","#fa0041", "#FF5884",
              "#FF8A00","#ffe000",
              "#116653","#6DCF23","#23CF4E","#23cfa7","#ACF1E1",
              "#6330FF","#318DFF","#31d3ff", "#988298")












