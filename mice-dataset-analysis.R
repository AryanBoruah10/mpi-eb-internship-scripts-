---
title: "scRNA seq analysis ME8 dataset"
output:
  pdf_document: default
  html_document: default
date: "2025-02-10"
---


#Libraries 

```{r}
#Packages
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
```


#Loading and visualizing the data 

```{r}

ls()
ME8.data <- Read10X(data.dir = "/mnt/vast-standard/home/aryan.boruah/u13675/outs/filtered_feature_bc_matrix") #To access the data 
me8.obj<- CreateSeuratObject(counts = ME8.data, project = "ME8", min.cells = 3, min.features = 200) #To create seurat object
me8.obj

count.mat <- GetAssayData(object = me8.obj, layer = "counts") #To get the count matrix
count.matrix <- as.matrix(count.mat)
unique(grepl("^mt-", count.matrix.filtered@Dimnames[[1]])) #To check if there is any -MT suffix genes in the rows of the count matrix. 

#mt.genes <- rownames(me8.obj)[grep("^mt-",rownames(me8.obj))]

# Create a column for the mirochondrial genes 

me8.obj[["percent.mt"]] <- PercentageFeatureSet(me8.obj, pattern = "^mt-")

#Visualize QC metrics as a violin plot.

plot(VlnPlot(me8.obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), group.by = "orig.ident"))


FeaturePlot(me8.obj, features = "percent.mt") + 
  scale_colour_gradient(colours = rev(brewer.pal(n = 11, name = "Spectral"))) +
  ggtitle("")


me8.obj <- subset(me8.obj, subset = nFeature_RNA > 3000 & nCount_RNA < 100000 & percent.mt < 4)

me8.obj <- subset(me8.obj, subset = percent.mt > 0.5)
me8.obj <- subset(me8.obj, subset = percent.mt < 3)



cat("Mitochondrial contamination varies between",round(min(me8.obj@meta.data$percent.mt),2), "%",
    "and", round(max(me8.obj@meta.data$percent.mt),2), "%",
    "\n\n Number of cells with mitochondrial contamination < 5%:",
    nrow(me8.obj@meta.data[me8.obj@meta.data$percent.mt < 5, ]),
    "of",nrow(me8.obj@meta.data),
    "\n\n Number of cells with mitochondrial contamination > 10%:",
    nrow(me8.obj@meta.data[me8.obj@meta.data$percent.mt > 10, ]),
    "of",nrow(me8.obj@meta.data))


# FeatureScatter is typically used to visualize feature-feature relationships, but can be used
# for anything calculated by the object, i.e. columns in object metadata, PC scores etc.


plot1 <- FeatureScatter(me8.obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + DarkTheme()
plot2 <- FeatureScatter(me8.obj, feature1 = "nFeature_RNA", feature2 = "percent.mt")
plot2 + DarkTheme()
plot1 + plot2


#check for sparsity 
sparsity <- sum(count.matrix == 0) / (nrow(count.matrix) * ncol(count.matrix)) * 100
cat("Sparsity:", sparsity, "%\n")

#Visualize the sparse data 
pheatmap(as.matrix(count.matrix[1:50, 1:50]), cluster_rows = FALSE, cluster_cols = FALSE)

```

#Preprocessing

```{r}
me8.obj <- NormalizeData(me8.obj, normalization.method = "LogNormalize", scale.factor = 10000)

#Identifying highly variable genes 
me8.obj <- FindVariableFeatures(me8.obj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(me8.obj), 10)
top10

# plot variable features with and without labels
Variable.plot <- VariableFeaturePlot(me8.obj)
Variable.label.plot <- LabelPoints(plot = Variable.plot, points = top10, repel = TRUE)
Variable.plot
Variable.label.plot
plot2

# Scale the data
all.genes <- rownames(me8.obj)
all.genes
me8.obj <- ScaleData(me8.obj, features = all.genes)

#Linear dimensionally reduction
me8.obj <- RunPCA(me8.obj, features = VariableFeatures(object = me8.obj))

# Examine and visualize PCA results
print(me8.obj[["pca"]], dims = 1:5, nfeatures = 5)

#Visualise first two components 
VizDimLoadings(me8.obj, dims = 1:2, reduction = "pca")

#Visualize the 
DimPlot(me8.obj, reduction = "pca", group.by = "orig.ident") 


#Determine the dimensionality of the plot 
ElbowPlot(me8.obj, ndims = 30)
me8.obj[["pca"]] 

# me8.obj <- JackStraw(me8.obj, num.replicate = 100, dims = 30)
# me8.obj <- ScoreJackStraw(me8.obj, dims = 1:30)
# JackStrawPlot(me8.obj, dims = 1:30)

#Find min PCs

 stdv <- me8.obj[["pca"]]@stdev
 percent_stdv <- (stdv/sum(stdv)) * 100
 cumulative <- cumsum(percent_stdv)
 co1 <- which(cumulative > 90 & percent_stdv < 5)[1]
 co2 <- sort(which((percent_stdv[1:length(percent_stdv) - 1] -
                      percent_stdv[2:length(percent_stdv)]) > 0.1),
             decreasing = T)[1] + 1
 min_pc <- min(co1, co2)
 min_pc

```


#Clustering

```{r}
me8.obj <- FindNeighbors(me8.obj, dims = 1:19) #We have taken cut off dimensions of 19
me8.obj <- FindClusters(me8.obj, resolution = c(0.1, 0.2, 0.5, 0.8)) #resolution at 0.09 creates 7 clusters 

View(me8.obj@meta.data)

unique(me8.obj@meta.data[9])

# Look at cluster IDs of the first 5 cells
head(Idents(me8.obj), 5)

#Non-linear dimensionality reduction
me8.obj <- RunUMAP(me8.obj, dims = 1:19, )

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(me8.obj, reduction = "umap", group.by = "RNA_snn_res.0.2", label = TRUE)


# DimHeatmap(me8.obj, reduction = "pca", dims = c(1,2,8,10))



```

#Doublet detection and removal

```{r}
sweep_list <- paramSweep(me8.obj, PCs = 1:19, sct = FALSE)   
sweep_stats <- summarizeSweep(sweep_list)
bcmvn_me8 <- find.pK(sweep_stats) # computes a metric to find the optimal pK value (max mean variance normalised by modality coefficient)
# Optimal pK is the max of the bimodality coefficient (BCmvn) distribution
optimal.pk <- bcmvn_me8 %>% 
  dplyr::filter(BCmetric == max(BCmetric)) %>%
  dplyr::select(pK)
optimal.pk <- as.numeric(as.character(optimal.pk[[1]]))


# Homotypic doublet proportion estimate
annotations <- me8.obj@meta.data$seurat_clusters # use the clusters as the user-defined cell types
homotypic.prop <- modelHomotypic(annotations) # get proportions of homotypic doublets

if(is.null(multiplet_rate)){
    print('multiplet_rate not provided....... estimating multiplet rate from cells in dataset')}

nExp.poi <- round(optimal.pk * nrow(me8.obj@meta.data)) ## Assuming 7.5% doublet formation rate - tailor for your dataset
nExp.poi.adj <- round(nExp.poi * (1 - homotypic.prop))  


me8.obj <- doubletFinder(seu = me8.obj, 
                                   PCs = 1:19, 
                                   pK = optimal.pk,
                                   nExp = nExp.poi.adj)  

metadata <- me8.obj@meta.data
# colnames(metadata)[7] <- "RNA_snn_res.0.5"
# me8.obj@meta.data <- metadata 

table((me8.obj@meta.data[,11]))

DimPlot(me8.obj, reduction = "umap", group.by = "pANN_0.25_0.09_453")
me8.singlets.obj <- subset(me8.obj, DF.classifications_0.25_0.09_453 == "Singlet")


DimPlot(me8.obj, reduction = "umap", group.by = colnames(me8.obj@meta.data[11]))
DimPlot(me8.singlets.obj, reduction = "umap")
  
```

#Rescaling and renormalization


```{r}


me8.singlets.obj <- NormalizeData(me8.singlets.obj, normalization.method = "LogNormalize", scale.factor = 10000) #log2 fold normalization. 

#Identifying highly variable genes 
me8.singlets.obj <- FindVariableFeatures(me8.singlets.obj, selection.method = "vst", nfeatures = 2000)

# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(me8.singlets.obj), 10)
top10

# plot variable features with and without labels
# Variable.plot <- VariableFeaturePlot(me8.obj)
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

me8.singlets.obj <- CellCycleScoring(me8.singlets.obj, s.features = s.genes_mouse, g2m.features = g2m.genes_mouse, set.ident = TRUE)
head(me8.singlets.obj[[]])


# me8.obj <- CellCycleScoring(me8.obj, s.features = s.genes_mouse, g2m.features = g2m.genes_mouse, set.ident = TRUE)
# head(me8.singlets[[]])


# Visualize the distribution of cell cycle markers across
RidgePlot(me8.singlets.obj, features = c("Pcna", "Tyms", "Mcm2", "Rrm1"), ncol = 2, group.by = "Phase")

View(me8.singlets.obj@meta.data)


all.genes <- rownames(me8.singlets.obj)
all.genes
# me8.singlets.obj <- ScaleData(me8.singlets.obj, features = all.genes, vars.to.regress = c())


me8.singlets.obj$CC.Difference <- me8.singlets.obj$S.Score - me8.singlets.obj$G2M.Score


me8.singlets.obj <- ScaleData(me8.singlets.obj, vars.to.regress = "CC.Difference", features = rownames(me8.singlets.obj))

#Linear dimensionally reduction
me8.singlets.obj <- RunPCA(me8.singlets.obj, features = VariableFeatures(object = me8.singlets.obj))

# Examine and visualize PCA results
print(me8.singlets.obj[["pca"]], dims = 1:5, nfeatures = 5)

#Visualise first two components 
VizDimLoadings(me8.singlets, dims = 1:2, reduction = "pca")

#Visualize the 
PCA <- DimPlot(me8.singlets.obj, reduction = "pca", ) 
PCA + DarkTheme()
# #Determine the dimensionality of the plot 
# ElbowPlot(me8.singlets, ndims = 30)
# me8.obj[["pca"]] 

# me8.obj <- JackStraw(me8.obj, num.replicate = 100, dims = 30)
# me8.obj <- ScoreJackStraw(me8.obj, dims = 1:30)
# JackStrawPlot(me8.obj, dims = 1:30)

#Find min PCs

stdv <- me8.singlets[["pca"]]@stdev
percent_stdv <- (stdv/sum(stdv)) * 100
cumulative <- cumsum(percent_stdv)
co1 <- which(cumulative > 90 & percent_stdv < 5)[1] 
co2 <- sort(which((percent_stdv[1:length(percent_stdv) - 1] - 
                     percent_stdv[2:length(percent_stdv)]) > 0.1), 
            decreasing = T)[1] + 1
min_pc <- min(co1, co2)



#Reclustering and annotation 

me8.singlets.obj <- FindNeighbors(me8.singlets.obj, dims = 1:19) #We have taken cut off dimensions of 19
me8.singlets.obj <- FindClusters(me8.singlets.obj, resolution = 1.3) #resolution at 0.09 creates 7 clusters 


# Look at cluster IDs of the first 5 cells
head(Idents(me8.singlets.obj), 5)

#Non-linear dimensionality reduction
me8.singlets.obj <- RunUMAP(me8.singlets.obj, dims = 1:19)

# note that you can set `label = TRUE` or use the LabelClusters function to help label
# individual clusters
DimPlot(me8.singlets.obj, reduction = "umap", label = T, group.by = "RNA_snn_res.1.3")
DimPlot(me8.singlets.obj, reduction = "umap", label = T, group.by = "Phase")
View(me8.singlets@meta.data)
# DimHeatmap(me8.singlets, reduction = "pca", dims = c(1,2,8,10))

```
