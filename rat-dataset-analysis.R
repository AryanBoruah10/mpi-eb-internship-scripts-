library(dplyr)
library(shiny)
library(Seurat)
library(patchwork)
library(devtools)
library(rlang)
library(usethis)
library(pheatmap)
library(Matrix)
library(RColorBrewer)
library(patchwork)
library(cowplot)
#install.packages("generics")
#ls("package:Seurat") #List out all the functions in a package 
# Exported functions from ggplot2
# getNamespaceExports("Seurat")

#formals(JackStraw)
#remotes::install_github('chris-mcginnis-ucsf/DoubletFinder')
library(DoubletFinder)
library(ggplot2)


############################################




ls()
re8.data <- Read10X(data.dir = "/mnt/vast-standard/home/aryan.boruah/u13675/outs/filtered_feature_bc_matrix") #To access the data 
re8.obj<- CreateSeuratObject(counts = re8.data, project = "re8", min.cells = 3, min.features = 200) #To create seurat object
re8.obj

count.mat <- GetAssayData(object = re8.obj, layer = "counts") #To get the count matrix
count.matrix <- as.matrix(count.mat)
unique(grepl("^Mt-", count.matrix@Dimnames[[1]])) #To check if there is any -MT suffix genes in the rows of the count matrix. 

mt.genes <- rownames(re8.obj)[grep("^Mt-",rownames(re8.obj))]
mt.genes
# Create a column for the mirochondrial genes 
rownames(count.matrix)
re8.obj[["percent.mt"]] <- PercentageFeatureSet(re8.obj, pattern = "^Mt-", )

#Visualize QC metrics as a violin plot.

plot(VlnPlot(re8.obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), group.by = "orig.ident"))


FeaturePlot(re8.obj, features = "percent.mt") + 
  scale_colour_gradient(colours = rev(brewer.pal(n = 11, name = "Spectral"))) +
  ggtitle("")


re8.obj <- subset(re8.obj, subset = nFeature_RNA < 8000) 
re8.obj <- subset(re8.obj, subset = nCount_RNA < 100000)
re8.obj <- subset(re8.obj, subset = percent.mt > 1)
re8.obj <- subset(re8.obj, subset = percent.mt < 3)



cat("Mitochondrial contamination varies between",round(min(re8.obj@meta.data$percent.mt),2), "%",
    "and", round(max(re8.obj@meta.data$percent.mt),2), "%",
    "\n\n Number of cells with mitochondrial contamination < 5%:",
    nrow(re8.obj@meta.data[re8.obj@meta.data$percent.mt < 5, ]),
    "of",nrow(re8.obj@meta.data),
    "\n\n Number of cells with mitochondrial contamination > 10%:",
    nrow(re8.obj@meta.data[re8.obj@meta.data$percent.mt > 10, ]),
    "of",nrow(re8.obj@meta.data))


# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.


plot1 <- FeatureScatter(re8.obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + DarkTheme()
plot2 <- FeatureScatter(re8.obj, feature1 = "nFeature_RNA", feature2 = "percent.mt")
plot2 + DarkTheme()
plot1 + plot2


#check for sparsity 
sparsity <- sum(count.matrix == 0) / (nrow(count.matrix) * ncol(count.matrix)) * 100
cat("Sparsity:", sparsity, "%\n")

#Visualize the sparse data 
pheatmap(as.matrix(count.matrix[1:50, 1:50]), cluster_rows = FALSE, cluster_cols = FALSE)


############################################################


re8.obj <- NormalizeData(re8.obj, normalization.method = "LogNormalize", scale.factor = 10000)

#Identifying highly variable genes 
re8.obj <- FindVariableFeatures(re8.obj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(re8.obj), 10)
top10

# plot variable features with and without labels
Variable.plot <- VariableFeaturePlot(re8.obj)
Variable.label.plot <- LabelPoints(plot = Variable.plot, points = top10, repel = TRUE)
Variable.plot
Variable.label.plot
plot2

# Scale the data
all.genes <- rownames(re8.obj)
all.genes
re8.obj <- ScaleData(re8.obj, features = all.genes)

#Linear dimensionally reduction
re8.obj <- RunPCA(re8.obj, features = VariableFeatures(object = re8.obj))

# Examine and visualize PCA results
print(re8.obj[["pca"]], dims = 1:5, nfeatures = 5)

#Visualise first two components 
VizDimLoadings(re8.obj, dims = 1:2, reduction = "pca")

#Visualize the 
DimPlot(re8.obj, reduction = "pca", group.by = "orig.ident") 


#Determine the dimensionality of the plot 
ElbowPlot(re8.obj, ndims = 30)
re8.obj[["pca"]] 

# re8.obj <- JackStraw(re8.obj, num.replicate = 100, dims = 30)
# re8.obj <- ScoreJackStraw(re8.obj, dims = 1:30)
# JackStrawPlot(re8.obj, dims = 1:30)

#Find min PCs

stdv <- re8.obj[["pca"]]@stdev
percent_stdv <- (stdv/sum(stdv)) * 100
cumulative <- cumsum(percent_stdv)
co1 <- which(cumulative > 90 & percent_stdv < 5)[1]
co2 <- sort(which((percent_stdv[1:length(percent_stdv) - 1] -
                     percent_stdv[2:length(percent_stdv)]) > 0.1),
            decreasing = T)[1] + 1
min_pc <- min(co1, co2)
min_pc



######################################################################




re8.obj <- FindNeighbors(re8.obj, dims = 1:19) #We have taken cut off dimensions of 19
re8.obj <- FindClusters(re8.obj, resolution = c(0.1, 0.2, 0.5, 0.8)) #resolution at 0.09 creates 7 clusters 

View(re8.obj@meta.data)

unique(re8.obj@meta.data[9])

# Look at cluster IDs of the first 5 cells
head(Idents(re8.obj), 5)

#Non-linear dimensionality reduction
re8.obj <- RunUMAP(re8.obj, dims = 1:19, )

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(re8.obj, reduction = "umap", group.by = "RNA_snn_res.0.2", label = TRUE)



####################################################




sweep_list <- paramSweep(re8.obj, PCs = 1:19, sct = FALSE)   
sweep_stats <- summarizeSweep(sweep_list)
bcmvn_re8 <- find.pK(sweep_stats) # computes a metric to find the optimal pK value (max mean variance normalised by modality coefficient)
# Optimal pK is the max of the bimodality coefficient (BCmvn) distribution
optimal.pk <- bcmvn_re8 %>% 
  dplyr::filter(BCmetric == max(BCmetric)) %>%
  dplyr::select(pK)
optimal.pk <- as.numeric(as.character(optimal.pk[[1]]))


# Homotypic doublet proportion estimate
annotations <- re8.obj@meta.data$seurat_clusters # use the clusters as the user-defined cell types
homotypic.prop <- modelHomotypic(annotations) # get proportions of homotypic doublets

if(is.null(multiplet_rate)){
  print('multiplet_rate not provided....... estimating multiplet rate from cells in dataset')}

nExp.poi <- round(optimal.pk * nrow(re8.obj@meta.data)) ## Assuming 7.5% doublet formation rate - tailor for your dataset
nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))  


re8.obj <- doubletFinder(seu = re8.obj, 
                         PCs = 1:19, 
                         pK = optimal.pk,
                         nExp = nExp.poi.adj)  

metadata <- re8.obj@meta.data
# colnames(metadata)[7] <- "RNA_snn_res.0.5"
# re8.obj@meta.data <- metadata 

table((re8.obj@meta.data[,11]))

DimPlot(re8.obj, reduction = "umap", group.by = "pANN_0.25_0.09_453")
re8.singlets.obj <- subset(re8.obj, DF.classifications_0.25_0.09_453 == "Singlet")


DimPlot(re8.obj, reduction = "umap", group.by = colnames(re8.obj@meta.data[11]))
DimPlot(re8.singlets.obj, reduction = "umap")




###########################################################








re8.singlets.obj <- NormalizeData(re8.singlets.obj, normalization.method = "LogNormalize", scale.factor = 10000) #log2 fold normalization. 

#Identifying highly variable genes 
re8.singlets.obj <- FindVariableFeatures(re8.singlets.obj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(re8.singlets.obj), 10)
top10

# plot variable features with and without labels
# Variable.plot <- VariableFeaturePlot(re8.obj)
# Variable.label.plot <- LabelPoints(plot = Variable.plot, points = top10, repel = TRUE)
# Variable.plot
# Variable.label.plot
# plot2


s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes 
s.genes
g2m.genes

# Convert all genes to sentence case (first letter uppercase, rest lowercase)
s.genes_mouse <- stringr::str_to_sentence(s.genes)
g2m.genes_mouse <- stringr::str_to_sentence(g2m.genes)
s.genes_mouse
g2m.genes_mouse

re8.singlets.obj <- CellCycleScoring(re8.singlets.obj, s.features = s.genes_mouse, g2m.features = g2m.genes_mouse, set.ident = TRUE)
head(re8.singlets.obj[[]])


# re8.obj <- CellCycleScoring(re8.obj, s.features = s.genes_mouse, g2m.features = g2m.genes_mouse, set.ident = TRUE)
# head(re8.singlets[[]])


# Visualize the distribution of cell cycle markers across
RidgePlot(re8.singlets.obj, features = c("Pcna", "Tyms", "Mcm2", "Rrm1"), ncol = 2, group.by = "Phase")

View(re8.singlets.obj@meta.data)


all.genes <- rownames(re8.singlets.obj)
all.genes
# re8.singlets.obj <- ScaleData(re8.singlets.obj, features = all.genes, vars.to.regress = c())


re8.singlets.obj$CC.Difference <- re8.singlets.obj$S.Score - re8.singlets.obj$G2M.Score


re8.singlets.obj <- ScaleData(re8.singlets.obj, vars.to.regress = "CC.Difference", features = rownames(re8.singlets.obj))

#Linear dimensionally reduction
re8.singlets.obj <- RunPCA(re8.singlets.obj, features = VariableFeatures(object = re8.singlets.obj))

# Examine and visualize PCA results
print(re8.singlets.obj[["pca"]], dims = 1:5, nfeatures = 5)

#Visualise first two components 
VizDimLoadings(re8.singlets, dims = 1:2, reduction = "pca")

#Visualize the 
PCA <- DimPlot(re8.singlets.obj, reduction = "pca", ) 
PCA + DarkTheme()
# #Determine the dimensionality of the plot 
# ElbowPlot(re8.singlets, ndims = 30)
# re8.obj[["pca"]] 

# re8.obj <- JackStraw(re8.obj, num.replicate = 100, dims = 30)
# re8.obj <- ScoreJackStraw(re8.obj, dims = 1:30)
# JackStrawPlot(re8.obj, dims = 1:30)

#Find min PCs

stdv <- re8.singlets[["pca"]]@stdev
percent_stdv <- (stdv/sum(stdv)) * 100
cumulative <- cumsum(percent_stdv)
co1 <- which(cumulative > 90 & percent_stdv < 5)[1] 
co2 <- sort(which((percent_stdv[1:length(percent_stdv) - 1] - 
                     percent_stdv[2:length(percent_stdv)]) > 0.1), 
            decreasing = T)[1] + 1
min_pc <- min(co1, co2)



#Reclustering and annotation 

re8.singlets.obj <- FindNeighbors(re8.singlets.obj, dims = 1:19) #We have taken cut off dimensions of 19
re8.singlets.obj <- FindClusters(re8.singlets.obj, resolution = 1.3) #resolution at 0.09 creates 7 clusters 


# Look at cluster IDs of the first 5 cells
head(Idents(re8.singlets.obj), 5)

#Non-linear dimensionality reduction
re8.singlets.obj <- RunUMAP(re8.singlets.obj, dims = 1:19)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(re8.singlets.obj, reduction = "umap", label = T, group.by = "RNA_snn_res.1.3")
DimPlot(re8.singlets.obj, reduction = "umap", label = T, group.by = "Phase")
View(re8.singlets@meta.data)



###########################################################




Idents(re8.singlets.obj)
View(re8.singlets.obj@meta.data)
library(ggplot2)
re8.singlets.markers <- FindMarkers(re8.singlets.obj, only.pos = TRUE, ident.1 = 8)

re8.markers_list <- list()

for (i in (0:19)){
  
  temp <- FindMarkers(re8.singlets.obj, only.pos = TRUE, ident.1 = i)
  temp["cluster"] <- i
  temp["gene"] <- rownames(temp)
  temp1 <- subset(temp, p_val_adj < 0.05)
  temp2 <- sort_within_cluster(temp1)
  re8.markers_list[[paste0("cluster_", i)]] <- temp2
  print(paste0("cluster", i, "stored in the list"))
}


re8.singlets.markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 2.5)


re8.singlets.markers <- rbind(re8.singlets.markers, re8.singlets.markers.8)


re8.genes.less.0.05 <- subset(sorted_df, p_val_adj < 0.05)
re8.genes.more.0.05 <- subset(re8.singlets.markers, p_val_adj > 0.05)
re8.genes.less.0.05.padj.2.5 <- subset(re8.genes.less.0.05, avg_log2FC > 2.5)
subset(re8.singlets.markers, avg_log2FC > 2.5)

re8.top.markers <- re8.genes.less.0.05.padj.2.5 %>%
  group_by(cluster) %>%
  top_n(n = 20, wt = avg_log2FC)

head(top.markers.singlets)

FeaturePlot()

