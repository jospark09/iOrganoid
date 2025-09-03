# 01. Setting ----
devtools::install_github("paulponcet/tribe")
library(Seurat)
library(ggplot2)
library(tibble)
library(dplyr)
library(xlsx)
library(stringr)
library(tribe)

library(stringr)
library(tcR)

library(purrr)


library(disk.frame)
library(patchwork)
library(Matrix)
# 02. Seurat object ----

# call good data list
good.data.list <- readRDS(file = "../../objects/All datasets/good.data.list.rds")

# call seurat creation function 
seurat.obj <- function(x, n){CreateSeuratObject(counts = x, 
                                                project = "ACAT", 
                                                min.cells = 10, min.features = n)}

# Matthias' data cell counts too low in control, so lower the minimum feature number to 100 from 200 and make another list only for this
matthias_seurat.list <- lapply(good.data.list[10:13], seurat.obj, n=100)

unlist(lapply(matthias_seurat.list, ncol))
# ctrl    ctrl_45 ctrl_45_47    ctrl_47 
# 658       7927       1808      16817 


# Add metadata

# sample name
for(i in 1:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$sample <- names(matthias_seurat.list)[i]
}

# meta: stim
for(i in 1:3){
  matthias_seurat.list[[i]]$stim <- "CTRL"
}

for(i in 2:4){
  matthias_seurat.list[[i]]$stim <- "AD"
}


# metadata: treatment
for(i in 1:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$tx <- ""
}


# meta: id
for(i in 1:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$id <- "CTRL1"
}
# meta: id
for(i in 2:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$id <- "45"
}
# meta: id
for(i in 3:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$id <- "CTRL2"
}
# meta: id
for(i in 4:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$id <- "47"
}

# mitocondrial content metadata
for(i in 1:length(matthias_seurat.list)){
  matthias_seurat.list[[i]]$percent.mt <- PercentageFeatureSet(matthias_seurat.list[[i]], pattern = "^MT-")
}

# check for metadata
for(i in 1:length(matthias_seurat.list)){
  print(head(matthias_seurat.list[[i]]@meta.data))
}

# save Matthias seurat list permanent
saveRDS(object = matthias_seurat.list, file = "objects/matthias_seurat.list.rds")
# matthias_seurat.list <- readRDS(file = "objects/matthias_seurat.list.rds")



# VlnPlot Function setting
violin <- function(seurat){
  VlnPlot(seurat,
          features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
          ncol = 3, 
          pt.size = 0)
}


for(i in 1:length(matthias_seurat.list)){
  # jpeg
  jpeg(filename = paste0("figures/QC/violin_", names(matthias_seurat.list[i]), ".jpeg"),
       quality = 100, res = 150,
       width = 1000, height = 700)
  
  # print each violin plot
  print(violin(matthias_seurat.list[[i]]))
  
  # close
  dev.off()
}


# 3. QC 1st phase ----
# merge all datasets for QC
merged_seurat <- merge(x = matthias_seurat.list[[1]],
                       y = list(matthias_seurat.list[[2]],
                                matthias_seurat.list[[3]],
                                matthias_seurat.list[[4]]),
                       add.cell.ids = names(matthias_seurat.list))


# check
dim(merged_seurat)   #  19289 27210
ncol(merged_seurat) == sum(unlist(lapply(matthias_seurat.list, ncol)))    # TRUE
# merged metadata row numbers == sum of each sample cell counts
nrow(merged_seurat@meta.data) == sum(unlist(lapply(matthias_seurat.list, ncol)))       # TRUE

head(merged_seurat@meta.data)
tail(merged_seurat@meta.data)
str(merged_seurat@meta.data)


# _ QC metrics set up ----
# Add number of genes per UMI
merged_seurat$log10GenesPerUMI <- log10(merged_seurat$nFeature_RNA) / log10(merged_seurat$nCount_RNA)


# tabulation of sample by metadata and re-leveling
table(merged_seurat$stim)
View(table(merged_seurat$sample))


# _ QC visualization ----

# extract metadata
metadata <- merged_seurat@meta.data


# add new columns to the metadata
# Add cell IDs to metadata
metadata$cells <- rownames(metadata)
head(metadata)

dim(metadata)
str(metadata)


# Cell Counts by Sample
library(ggplot2)
library(tibble)
qc_plots_list <- list()

qc_plots_list[["cell.counts"]] <- metadata %>% 
  ggplot(aes(x=sample, fill=sample)) + 
  geom_bar() +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("NCells")



# Number of UMIs/transcripts per cell
qc_plots_list[["umi_per_cell"]] <- metadata %>% 
  ggplot(aes(color=sample, x=nCount_RNA, fill= sample)) + 
  geom_density(alpha = 0.2) + 
  scale_x_log10() + 
  theme_classic() +
  ylab("Cell density") +
  ggtitle("UMI per cell") +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  geom_vline(xintercept = 300)


# Detected genes per cell: distribution
qc_plots_list[["genes_per_cell_dist"]]  <- metadata %>% 
  ggplot(aes(color=sample, x=nFeature_RNA, fill= sample)) + 
  geom_density(alpha = 0.2) + 
  theme_classic() +
  scale_x_log10() + 
  geom_vline(xintercept = c(30, 50, 100)) +
  ggtitle("Unique Genes per Cell") +
  theme(plot.title = element_text(hjust=0.5, face="bold"))


# Detected genes per cell: distribution via boxplot
qc_plots_list[["genes_per_cell_log"]] <- metadata %>% 
  ggplot(aes(x=sample, y=log10(nFeature_RNA), fill=sample)) + 
  geom_boxplot() + 
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("nFeature_RNAs per Cell")



qc_plots_list[["genes_per_cell_box"]] <- metadata %>% 
  ggplot(aes(x=sample, y=nFeature_RNA, fill=sample)) + 
  geom_boxplot() + 
  theme_classic() +
  theme(axis.text.x = element_text(angle = 0, vjust = 1, hjust=1)) +
  theme(plot.title = element_text(hjust=0.5, face="bold")) +
  ggtitle("nFeature_RNAs per Cell")


summary(matthias_seurat.list[["ctrl"]]$nFeature_RNA)   # median = 93, mean = 108, max = 971
summary(matthias_seurat.list[[2]]$nFeature_RNA)   # median = 128, mean = 159, max = 4379
summary(matthias_seurat.list[[3]]$nFeature_RNA)   # median = 189, mean = 306, max = 5061
summary(matthias_seurat.list[[4]]$nFeature_RNA)   # median = 489, mean = 563, max = 13008


# Number of genes per UMI
# Visualize the correlation between genes detected and number of UMIs and determine whether strong presence of cells with low numbers of genes/UMIs
qc_plots_list[["genes_per_umi"]] <- metadata %>% 
  ggplot(aes(x=nCount_RNA, y=nFeature_RNA, color=percent.mt)) + 
  geom_point() + 
  scale_colour_gradient(low = "gray90", high = "black") +
  stat_smooth(method=lm) +
  scale_x_log10() + 
  scale_y_log10() + 
  theme_classic() +
  geom_vline(xintercept = 300) +
  geom_hline(yintercept = 200) +
  facet_wrap(~sample)



# Complexity of the gene expression: Detected genes per UMI
qc_plots_list[["complexity"]] <- metadata %>%
  ggplot(aes(x=log10GenesPerUMI, color = sample, fill= sample)) +
  geom_density(alpha = 0.2) +
  theme_classic() +
  geom_vline(xintercept = 0.8)


# export
for(i in 1:length(qc_plots_list)){
  
  # make a file
  jpeg(filename = paste0("figures/QC/", names(qc_plots_list[i]), ".jpeg"), res = 150, quality = 100, 
       width = 1000, height = 1000) 
  
  # print plot
  print(qc_plots_list[[i]])
  
  # device off
  dev.off()
}




# export
pdf(file = "figures/QC/qc_metrics.pdf")
qc.plot.list
dev.off()

# _ Cell-level filtration ----
# Filter out low quality reads using selected thresholds - these will change with experiment
filtered_seurat <- subset(x = merged_seurat,
                          subset= (nFeature_RNA >= 80) &
                            # (nFeature_RNA <= 4000) &
                            (percent.mt <= 80))


saveRDS(filtered_seurat, file = "objects/filtered_seurat.rds")
# filtered_seurat <- readRDS(file = "objects/filtered_seurat.rds")

# 5. QC 2nd phase ----
# _ Crude process for unwanted variations ----
## simple linear regression against a cell cycle score
# Rough normalization of the counts because raw counts are not comparable
seurat_phase <- NormalizeData(filtered_seurat)


# Cell cycle effect
# Load cell cycle markers (Gained at Harvard Core Training)
load("objects/cycle.rda")

# Score cells for cell cycle (rename it because it's only to evaluate cell cycle effects)
seurat_phase <- CellCycleScoring(seurat_phase, 
                                 g2m.features = g2m_genes, 
                                 s.features = s_genes)

# View cell cycle scores and phases assigned to cells                             
View(seurat_phase@meta.data)  
dim(seurat_phase@meta.data)  # 26896     12


# After scoring the cells for cell cycle, we would like to determine whether cell cycle is a major source of variation in our dataset using PCA. 
# 1. choose the most variable features
# 2. scale the data

# Identify the most variable genes
seurat_phase <- FindVariableFeatures(seurat_phase, 
                                     selection.method = "vst",
                                     nfeatures = 5000, 
                                     verbose = FALSE)

# Scale the counts
seurat_phase <- ScaleData(seurat_phase)

# Perform PCA (by default, npcs = 50)
seurat_phase <- RunPCA(seurat_phase)

# Plot the PCA colored by cell cycle phase
jpeg(filename = "figures/QC/cell_cycle.jpeg",
     res = 150, quality = 100, width = 1000, height = 1000)

DimPlot(seurat_phase,
        reduction = "pca",
        group.by= "Phase",
        split.by = "Phase")                         


dev.off()

table(seurat_phase$Phase)

# save and remove for memeory
saveRDS(seurat_phase, file = "objects/seurat_phase.rds")
# rm(seurat_phase)

# 6. Pre-process ----
# Split filtered seurat by condition to perform iterative works
split_seurat <- SplitObject(filtered_seurat, split.by = "sample")
View(split_seurat)

# Adjust the memory limit
options(future.globals.maxSize = 9000 * 1024^2)

# Automated Normalize, CellCycleScoring, and SCTransfor (with regressing out mt content)
for (i in 1:length(split_seurat)) {
  split_seurat[[i]] <- NormalizeData(split_seurat[[i]], verbose = TRUE)
  split_seurat[[i]] <- CellCycleScoring(split_seurat[[i]], g2m.features=g2m_genes, s.features=s_genes)
  split_seurat[[i]] <- SCTransform(split_seurat[[i]], vars.to.regress = c("percent.mt"))
}


# Check which assays are stored in objects (All need to show both RNA and SCT)
for(i in 1:length(split_seurat)){
  print(names(split_seurat[[i]]@assays))
}

# save permanent (pre-processed seurat)
saveRDS(split_seurat, file = "objects/split_seurat.rds")
# split_seurat <- readRDS(file = "objects/split_seurat.rds")


# 7. Integration ----
# Using SCTransform object as input
# Select the most variable features to use for integration (default: nfeatures = 2000)
integ_features <- SelectIntegrationFeatures(object.list = split_seurat, nfeatures = 5000)
# 
# Prepare the SCT list object for integration
split_seurat <- PrepSCTIntegration(object.list = split_seurat,
                                   anchor.features = integ_features)

# Find best buddies - can take a while to run
integ_anchors <- FindIntegrationAnchors(object.list = split_seurat,
                                        normalization.method = "SCT",
                                        anchor.features = integ_features)

# Integrate across conditions
seurat_integrated <- IntegrateData(anchorset = integ_anchors,
                                   normalization.method = "SCT")

# save
saveRDS(seurat_integrated, file = "objects/seurat_integrated.rds")
seurat_integrated <- readRDS(file = "objects/seurat_integrated.rds")

# 6. Reduction ----
# Run PCA
seurat_integrated <- RunPCA(object = seurat_integrated)


# Plot PCA
PCAPlot(seurat_integrated, split.by = "sample")  + 
  ggtitle("PCA Plot by Sample") + 
  theme(axis.text.x = element_blank()) +
  # theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5)) +
  theme(plot.title = element_text(hjust=0.5, face="bold"))


# Run UMAP
seurat_integrated <- RunUMAP(seurat_integrated, 
                             dims = 1:30,
                             reduction = "pca")

seurat_integrated <- RunTSNE(seurat_integrated, 
                             dims = 1:30,
                             reduction = "pca")

# Plot UMAP  
DefaultAssay(seurat_integrated) <- "integrated"
Idents(seurat_integrated) <- "orig.ident"

jpeg(filename = "figures/clustering/reduction_umap.jpeg", res = 150, quality = 100,
     width = 1000, height = 1000)
DimPlot(seurat_integrated)
dev.off()

TSNEPlot(seurat_integrated)
Idents(seurat_integrated) <- "id"
DimPlot(seurat_integrated, split.by = "id")


# 7. Clustering ----
# Determine the K-nearest neighbor graph
DefaultAssay(seurat_integrated) <- "integrated"
seurat_integrated <- FindNeighbors(object = seurat_integrated, dims = 1:30)


# Determine the clusters for various resolutions                                
seurat_integrated <- FindClusters(object = seurat_integrated, resolution = c(0.4, 0.6, 0.8))
                               
# :: Clusters by resolution ----
res.list <- list(names(seurat_integrated@meta.data[14]),
                 names(seurat_integrated@meta.data[15]),
                 names(seurat_integrated@meta.data[16])
                 )


View(res.list)   
names(res.list) <- str_sub(names(seurat_integrated@meta.data[14:16]), start = 16L, end = -1L)



# save 
saveRDS(seurat_integrated, file = "objects/seurat_integrated_clustered.rds")
seurat_integrated <- readRDS(file = "objects/seurat_integrated_clustered.rds")


# clustering results by resolution
view_clusters <- function(res){
  Idents(seurat_integrated) <- res
  DimPlot(seurat_integrated,
          reduction = "umap",
          label = TRUE,
          label.size = 5,
          pt.size = 0.7) +
    ggtitle(paste0("Clustering at ", res)) + 
    theme(plot.title = element_text(hjust=0.5, face="bold"))
}


# leveing of cluster
seurat_integrated$integrated_snn_res.0.4 <- factor(seurat_integrated$integrated_snn_res.0.4,
                                                   levels = 0:25)
seurat_integrated$integrated_snn_res.0.6 <- factor(seurat_integrated$integrated_snn_res.0.6,
                                                   levels = 0:26)
seurat_integrated$integrated_snn_res.0.8 <- factor(seurat_integrated$integrated_snn_res.0.8,
                                                   levels = 0:29)

DefaultAssay(seurat_integrated) <- "integrated"
Idents(seurat_integrated) <- "integrated_snn_res.0.4"

# :: Clustering QC ----
Idents(seurat_integrated) <- "sample"


# Explore whether clusters segregate by cell cycle phase
Idents(seurat_integrated) <- "orig.ident"
DimPlot(seurat_integrated,
        label = TRUE, 
        split.by = "Phase",
        pt.size = 0.3)  + NoLegend()

Idents(seurat_integrated) <- res.list[[1]]

# Color setting
my_color <- c('yellow', 'red')

# dotplot scale by size
dot <- function(obj, gene, title){
  DotPlot(obj, features = gene, dot.scale = 12, cols = my_color, scale.by = "size") +
    RotatedAxis() +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5))
}

# dotplot scale by radius
dot01 <- function(obj, gene, title){
  DotPlot(obj, features = gene, dot.scale = 12, cols = my_color, scale.by = "radius") +
    RotatedAxis() +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5))
}
DefaultAssay(seurat_integrated) <- "RNA"
Trimarkers <- c(c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11"))
dot01(seurat_integrated, gene = Trimarkers, "DotPlot (0.5)_by radius")
# :: FeaturePlot----
DimPlot(seurat_integrated,  label = TRUE, pt.size = 2.0, label.size = 7) + NoLegend()
DimPlot(seurat_integrated,  label = TRUE, pt.size = 2.0, label.size = 7, split.by = "stim") + NoLegend()
DimPlot(seurat_integrated, label = TRUE, pt.size = 2.0, label.size = 7, group.by = "stim") + NoLegend()

# :: Joseph 2021.11.02 based on CellReports ----
seurat_integrated.Allmarkers <- FindAllMarkers(seurat_integrated, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
seurat_integrated.top5 <- seurat_integrated.Allmarkers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)

View(names(seurat_integrated.Allmarkers))
View(seurat_integrated.Allmarkers)
View(seurat_integrated.top5) 
table(seurat_integrated@active.ident, seurat_integrated@meta.data$id)

FeaturePlot(seurat_integrated, features = c("STMN2", "GAP43", "DCX", "VIM"),  reduction = "umap", cols = c("lightgrey", "darkred"), ncol = 3) & theme(plot.title = element_text(size = 10))

DimPlot(seurat_integrated, label = TRUE, pt.size = 0.5) + NoLegend()
DimPlot(seurat_integrated, label = TRUE, pt.size = 0.5, split.by = "sample") + NoLegend()
DefaultAssay(seurat_integrated) <- "RNA"
Trimarkers <- c(c( "SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11", "GFAP", "CTIP2","SATB2","DLX2" ))
dot01(seurat_integrated, gene = Trimarkers, "DotPlot (0.5)_by radius")

Neu.Ast.markers <- subset(seurat_integrated, idents = c("3","4","6","8", "18"))
Neu.Ast.markers.name <- RenameIdents(object = Neu.Ast.markers, 
                                         # "0" = "Astrocyte",
                                         # "1" = "Astrocyte",
                                         # "2" = "Astrocyte",
                                         # "3" = "Astrocyte",
                                         "4" = "Inhibitory Neurons",
                                         "5" = "Excitatory Neurons",
                                         # # "6" = "Neuron",
                                         # "7" = "Oligodendrocyte",
                                         # "8" = "Microglia",
                                         # # "9" = "Astrocyte",
                                         "10" = "Excitatory Neurons",
                                         "11" = "Astrocyte",
                                         # "12" = "Neuron",
                                         # # "13" = "Astrocyte",
                                         # # "14" = "Astrocyte",
                                         # "15" = "Microglia",
                                         "16" = "Excitatory Neurons"
                                         # "17" = "Astrocyte",
                                         # "18" = "Astrocyte",
                                         # "19" = "Astrocyte",
                                         # "20" = "Microglia",
                                         # "21" = "Astrocyte",
                                         # "22" = "Neuron",
                                         # "23" = "Astrocyte",
                                         # "24" = "Microglia",
                                         # "25" = "Microglia",
                                         # "26" = "Microglia",
                                         # "27" = "Microglia",
                                         # # "28" = "Astrocyte",
                                         # # "29" = "Astrocyte",
                                         # "30" = "Neuron"
)

Trimarkers <- c(c( "SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11" ))
dot01(Neu.Ast.markers.name, gene = Trimarkers, "DotPlot (0.5)_by radius")
DimPlot(Neu.Ast.markers.name, label = TRUE, pt.size = 2.0, label.size = 10, repel = TRUE) + NoLegend()


#  2022.06.15 recluster Grant ----

Neu.Ast.markers.list <- SplitObject(Neu.Ast.markers, split.by = "id")
Neu.Ast.markers.list <- lapply(X = Neu.Ast.markers.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 5000)
})

# select features that are repeatedly variable across datasets for integration
features <- SelectIntegrationFeatures(object.list = Neu.Ast.markers.list)
Neu.Ast.markers.anchors <- FindIntegrationAnchors(object.list = Neu.Ast.markers.list, anchor.features = features)
Neu.Ast.markers.combined <- IntegrateData(anchorset = Neu.Ast.markers.anchors)
DefaultAssay(Neu.Ast.markers.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
Neu.Ast.markers.combined <- ScaleData(Neu.Ast.markers.combined, verbose = FALSE)
Neu.Ast.markers.combined <- RunPCA(Neu.Ast.markers.combined, npcs = 30, verbose = FALSE)
Neu.Ast.markers.combined <- RunUMAP(Neu.Ast.markers.combined, reduction = "pca", dims = 1:30)
Neu.Ast.markers.combined <- FindNeighbors(Neu.Ast.markers.combined, reduction = "pca", dims = 1:30)
Neu.Ast.markers.combined <- FindClusters(Neu.Ast.markers.combined, resolution = c(0.4, 0.6, 0.8))
View(names(Neu.Ast.markers.combined@meta.data))

# :: Clusters by resolution ----
res.list <- list(names(Neu.Ast.markers.combined@meta.data[14]),
                 names(Neu.Ast.markers.combined@meta.data[15]),
                 names(Neu.Ast.markers.combined@meta.data[16])
)


View(res.list)   
names(res.list) <- str_sub(names(Neu.Ast.markers.combined@meta.data[14:16]), start = 16L, end = -1L)



# save 
saveRDS(Neu.Ast.markers.combined, file = "objects/Neu.Ast.markers.combined_clustered.rds")
Neu.Ast.markers.combined <- readRDS(file = "objects/Neu.Ast.markers.combined_clustered.rds")


# leveing of cluster
Neu.Ast.markers.combined$integrated_snn_res.0.4 <- factor(Neu.Ast.markers.combined$integrated_snn_res.0.4,
                                                   levels = 0:3)
Neu.Ast.markers.combined$integrated_snn_res.0.6 <- factor(Neu.Ast.markers.combined$integrated_snn_res.0.6,
                                                   levels = 0:5)
Neu.Ast.markers.combined$integrated_snn_res.0.8 <- factor(Neu.Ast.markers.combined$integrated_snn_res.0.8,
                                                   levels = 0:6)

DefaultAssay(Neu.Ast.markers.combined) <- "integrated"
Idents(Neu.Ast.markers.combined) <- "integrated_snn_res.0.8"

# :: Clustering QC ----
Idents(Neu.Ast.markers.combined) <- "sample"


DefaultAssay(Neu.Ast.markers.combined) <- "RNA"
Trimarkers <- c(c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11", "RORB", "GAD1", "LAMP5", "LHX6", "MKI67","TOP2A", "TBR1", "VGLUT1"))
dot01(Neu.Ast.markers.combined, gene = Trimarkers, "DotPlot (0.5)_by radius")
# :: FeaturePlot----
DimPlot(Neu.Ast.markers.combined,  label = TRUE, pt.size = 2.0, label.size = 7) + NoLegend()
DimPlot(Neu.Ast.markers.combined,  label = TRUE, pt.size = 2.0, label.size = 7, split.by = "stim") + NoLegend()
DimPlot(Neu.Ast.markers.combined, label = TRUE, pt.size = 2.0, label.size = 7, group.by = "stim") + NoLegend()

# :: Joseph 2021.11.02 based on CellReports ----
Neu.Ast.markers.combined.Allmarkers <- FindAllMarkers(Neu.Ast.markers.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5)
Neu.Ast.markers.combined.top5 <- Neu.Ast.markers.combined.Allmarkers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)


View(Neu.Ast.markers.combined.Allmarkers)
View(Neu.Ast.markers.combined.top5) 
table(Neu.Ast.markers.combined@active.ident, Neu.Ast.markers.combined@meta.data$id)
View(names(Neu.Ast.markers.combined.Allmarkers))

############################################################### 2022.06.15 subset ----
Idents(Neu.Ast.markers.combined) <- "id"
Neu.Ast.markers.combined.01 <- subset(Neu.Ast.markers.combined, idents = c( "45", "47", "CTRL2"))

Neu.Ast.markers.combined.01.list <- SplitObject(Neu.Ast.markers.combined.01, split.by = "id")
Neu.Ast.markers.combined.01.list <- lapply(X = Neu.Ast.markers.combined.01.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 5000)
})

# select features that are repeatedly variable across datasets for integration
features <- SelectIntegrationFeatures(object.list = Neu.Ast.markers.combined.01.list)
Neu.Ast.markers.combined.01.anchors <- FindIntegrationAnchors(object.list = Neu.Ast.markers.combined.01.list, anchor.features = features)
Neu.Ast.markers.combined.01.combined <- IntegrateData(anchorset = Neu.Ast.markers.combined.01.anchors)
DefaultAssay(Neu.Ast.markers.combined.01.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
Neu.Ast.markers.combined.01.combined <- ScaleData(Neu.Ast.markers.combined.01.combined, verbose = FALSE)
Neu.Ast.markers.combined.01.combined <- RunPCA(Neu.Ast.markers.combined.01.combined, npcs = 30, verbose = FALSE)
Neu.Ast.markers.combined.01.combined <- RunUMAP(Neu.Ast.markers.combined.01.combined, reduction = "pca", dims = 1:30)
Neu.Ast.markers.combined.01.combined <- FindNeighbors(Neu.Ast.markers.combined.01.combined, reduction = "pca", dims = 1:30)
Neu.Ast.markers.combined.01.combined <- FindClusters(Neu.Ast.markers.combined.01.combined, resolution = c(0.4, 0.6, 0.8))
View(names(Neu.Ast.markers.combined.01.combined@meta.data))

# :: Clusters by resolution ----
res.list <- list(names(Neu.Ast.markers.combined.01.combined@meta.data[14]),
                 names(Neu.Ast.markers.combined.01.combined@meta.data[15]),
                 names(Neu.Ast.markers.combined.01.combined@meta.data[16])
)


View(res.list)   
names(res.list) <- str_sub(names(Neu.Ast.markers.combined.01.combined@meta.data[14:16]), start = 16L, end = -1L)



# save 
saveRDS(Neu.Ast.markers.combined.01.combined, file = "objects/Neu.Ast.markers.combined.01.combined_clustered.rds")
Neu.Ast.markers.combined.01.combined <- readRDS(file = "objects/Neu.Ast.markers.combined.01.combined_clustered.rds")


# leveing of cluster
Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.4 <- factor(Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.4,
                                                          levels = 0:3)
Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.6 <- factor(Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.6,
                                                          levels = 0:5)
Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.8 <- factor(Neu.Ast.markers.combined.01.combined$integrated_snn_res.0.8,
                                                          levels = 0:6)

DefaultAssay(Neu.Ast.markers.combined.01.combined) <- "integrated"
Idents(Neu.Ast.markers.combined.01.combined) <- "integrated_snn_res.0.8"

# :: Clustering QC ----
Idents(Neu.Ast.markers.combined.01.combined) <- "sample"


DefaultAssay(Neu.Ast.markers.combined.01.combined) <- "RNA"
Trimarkers <- c(c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11", "RORB", "GAD1", "LAMP5", "LHX6", "MKI67","TOP2A", "TBR1", "VGLUT1"))
dot01(Neu.Ast.markers.combined.01.combined, gene = Trimarkers, "DotPlot (0.5)_by radius")
# :: FeaturePlot----
DimPlot(Neu.Ast.markers.combined.01.combined,  label = TRUE, pt.size = 2.0, label.size = 7) + NoLegend()
DimPlot(Neu.Ast.markers.combined.01.combined,  label = TRUE, pt.size = 2.0, label.size = 7, split.by = "stim") + NoLegend()
DimPlot(Neu.Ast.markers.combined.01.combined, label = TRUE, pt.size = 2.0, label.size = 7, group.by = "stim") + NoLegend()

# :: Joseph 2021.11.02 based on CellReports ----
Neu.Ast.markers.combined.01.combined.Allmarkers <- FindAllMarkers(Neu.Ast.markers.combined.01.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.55)
Neu.Ast.markers.combined.01.combined.top5 <- Neu.Ast.markers.combined.01.combined.Allmarkers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)


View(Neu.Ast.markers.combined.01.combined.Allmarkers)
View(Neu.Ast.markers.combined.01.combined.top5) 
table(Neu.Ast.markers.combined.01.combined@active.ident, Neu.Ast.markers.combined.01.combined@meta.data$id)
View(names(Neu.Ast.markers.combined.01.combined.Allmarkers))


neuron_45 <- subset(Neu.Ast.markers.combined.01.combined, idents = "ctrl_45")
write.table(neuron_45@assays[["RNA"]]@data, file='neuron_45.tsv', quote=FALSE, sep='\t', col.names = TRUE)

DefaultAssay(seurat_integrated_h)

test.IL3RA <- WhichCells(seurat_integrated_h, expression = IL3RA > 0)
length(test.IL3RA)   # 62

fplot(seurat_integrated_h, "IL3RA", 1)


###############################################################
# 2. Recluser of neuron.astrocyte.microglia 2021.12.03 ----
# Re-clustering needed. 
# So, the steps are... 1) pre-process, 2) Reduction, and 3) re-Clustering

# 1) Pre-process (Active assay = RNA)
Neu.Ast.markers.name <- NormalizeData(Neu.Ast.markers.name, verbose = TRUE)
Neu.Ast.markers.name <- SCTransform(Neu.Ast.markers.name, vars.to.regress = c("percent.mt"))

# 2) Reduction
# Run PCA
Neu.Ast.markers.name <- RunPCA(object = Neu.Ast.markers.name)

# Run UMAP and TSNE
Neu.Ast.markers.name <- RunUMAP(Neu.Ast.markers.name, 
                                    dims = 1:40,
                                    reduction = "pca")


Neu.Ast.markers.name <- RunTSNE(Neu.Ast.markers.name, 
                                    dims = 1:40,
                                    reduction = "pca")

# Plot UMAP                             

DimPlot(Neu.Ast.markers.name)
TSNEPlot(Neu.Ast.markers.name)

Idents(Neu.Ast.markers.name) <- "stim"
Idents(Neu.Ast.markers.name) <- "orig.ident"

DimPlot(Neu.Ast.markers.name, split.by = "stim", pt.size = 1)


# 3) Clustering
# Determine the K-nearest neighbor graph
Neu.Ast.markers.name <- FindNeighbors(object = Neu.Ast.markers.name, dims = 1:40)


# Determine the clusters for various resolutions                                
Neu.Ast.markers.name <- FindClusters(object = Neu.Ast.markers.name, 
                                         resolution = c(0.4, 0.6, 0.8, 1.0, 1.4))

# save 
saveRDS(Neu.Ast.markers.name, file = "objects/Neu.Ast.markers.name_clustered.rds")
# Neu.Ast.markers.name <- readRDS(file = "objects/Neu.Ast.markers.name_clustered.rds")


View(names(Neu.Ast.markers.name@meta.data))


# :: Clusters by resolution ----
res.list <- list(names(Neu.Ast.markers.name@meta.data[13]),
                 names(Neu.Ast.markers.name@meta.data[14]),
                 names(Neu.Ast.markers.name@meta.data[15]),
                 names(Neu.Ast.markers.name@meta.data[16]),
                 names(Neu.Ast.markers.name@meta.data[17]))
res.list


table(Neu.Ast.markers.name$SCT_snn_res.0.4)


view_clusters <- function(res){
  Idents(Neu.Ast.markers.name) <- res
  DimPlot(Neu.Ast.markers.name,
          reduction = "umap",
          label = TRUE,
          label.size = 5,
          pt.size = 0.8) +
    ggtitle(paste0("Clustering at ", res)) + 
    theme(plot.title = element_text(hjust=0.5, face="bold"))
}

umap.mg.list <- list()
for(i in 1:length(res.list)){
  umap.mg.list[[i]] <- view_clusters(res.list[[i]])
}


# export
for(i in 1:length(umap.mg.list)){
  jpeg(filename = paste0("figures/subset analysis/microglia_subset_clusters_umap_", res.list[[i]], ".jpeg"),
       width = 1000, height = 1200,
       res = 120, quality = 100)
  
  print(umap.mg.list[[i]])
  
  dev.off()
}


# Clustering result by line
jpeg(filename = "figures/subset analysis/microglia_subset_clustering_by_line.jpeg",
     width = 2000, height = 800,
     res = 110, quality = 100)
Idents(Neu.Ast.markers.name) <- "SCT_snn_res.0.4"
DimPlot(Neu.Ast.markers.name, split.by = "line", pt.size = 1)
dev.off()

table(Neu.Ast.markers.name@meta.data$seurat_clusters, Neu.Ast.markers.name@meta.data$stim)


# :: Cell type Final Selected Tri----
# based on satija lab's advice, DE will be performed on RNA assay (not SCT assay) when the dataset is from integrating multiple datasets. https://github.com/satijalab/seurat/issues/2906
Idents(Neu.Ast.markers.name) <- "SCT_snn_res.0.4"

find.all.markers_Neu.Ast.markers.name <- FindAllMarkers(Neu.Ast.markers.name, 
                                                            only.pos = TRUE, 
                                                            min.pct = 0.05,
                                                            assay = "RNA",
                                                            slot = "data", 
                                                            logfc.threshold = 0.15)


find.all.markers_Neu.Ast.markers.name.top20 <- find.all.markers_Neu.Ast.markers.name %>% 
  group_by(cluster) %>% 
  slice_max(n = 20, order_by = avg_log2FC)

find.all.markers_Neu.Ast.markers.name.top30 <- find.all.markers_Neu.Ast.markers.name %>% 
  group_by(cluster) %>% 
  slice_max(n = 30, order_by = avg_log2FC)

View(find.all.markers_Neu.Ast.markers.name)
View(find.all.markers_Neu.Ast.markers.name.top20)

# export
write.csv(x=find.all.markers_Neu.Ast.markers.name.top20, file = "results/Neu.ast.mic/View(Neu.Ast.markers.name.top20_all_markers.csv", 
          row.names = TRUE)


# Remove the cluster 1 from the microglia subset (seems to be Astrocytes)
Neu.Ast.markers.name_final <- subset(x = Neu.Ast.markers.name, idents = "1", invert = TRUE)

# ***Final Neu.Ast.Mic Check 2021.12.03 ----
DimPlot(Neu.Ast.markers.name, label = TRUE, label.size = 10) + NoLegend()
DimPlot(Neu.Ast.markers.name, label = TRUE, label.size = 10, split.by = "stim", pt.size = 0.7) + NoLegend()
ncol(Neu.Ast.markers.name)   # 2417

Trimarkers <- c(c( "CSF1R", "HLA-DPA1",  "AQP4",  "AGT", "ID4", "SYTL2", "KCNJ6",  "RAB3B"))
dot01(Neu.Ast.markers.name, gene = Trimarkers, "DotPlot (2.0)_by radius")
dot(Neu.Ast.markers.name, gene = Trimarkers, "DotPlot (2.0)_by size")

Neu.Ast.markers.name <- RenameIdents(object = Neu.Ast.markers.name, 
                                         "0" = "Microglia",
                                         "1" = "Microglia",
                                         "2" = "Astrocyte",
                                         "3" = "Microglia",
                                         "4" = "Microglia",
                                         "5" = "Neuron",
                                         "6" = "Astrocyte",
                                         "7" = "Astrocyte"
)
DimPlot(Neu.Ast.markers.name, label = TRUE, label.size = 10, pt.size = 2.0) + NoLegend() 
DimPlot(Neu.Ast.markers.name, label = TRUE, label.size = 10, split.by = "stim", pt.size = 2.0) + NoLegend()
Trimarkers <- c(c( "CSF1R", "HLA-DPA1",  "AQP4",   "ID4","AGT", "RAB3B", "SYTL2", "KCNJ6"  ))
dot01(Neu.Ast.markers.name, gene = Trimarkers, "DotPlot (2.0)_by radius")
dot(Neu.Ast.markers.name, gene = Trimarkers, "DotPlot (2.0)_by size")
DefaultAssay(Neu.Ast.markers.name) <- "RNA"
DefaultAssay(Neu.Ast.markers.name) <- "SCT"
DefaultAssay(Neu.Ast.markers.name) <- "integrated"
DefaultAssay(Neu.Ast.markers.name) <- "scale.data"
DoHeatmap(Neu.Ast.markers.name, features = find.all.markers_Neu.Ast.markers.name.top20$gene) + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red"))

# slot - Data slot to use, choose from 'counts', 'data', or 'scale.data'
DoHeatmap(Neu.Ast.markers.name, features = c("SPARC", "YAP1"),
          slot = "counts") + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red")) 

DoHeatmap(Neu.Ast.markers.name, features = find.all.markers_Neu.Ast.markers.name.top30$gene,
          slot = "scale.data") + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red"), na.value = "white")

DoHeatmap(Neu.Ast.markers.name, features = find.all.markers_Neu.Ast.markers.name.top30$gene,
          slot = "scale.data",
          assay = "integrated",
          disp.max = 4,
          draw.lines = TRUE,lines.width = 40
          ) + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red")) + theme(axis.text.y = element_text(size = 5))
help("DoHeatmap")
DoHeatmap(Neu.Ast.markers.name, features = find.all.markers_Neu.Ast.markers.name.top30$gene,
          slot = "counts", group.by = "sample") + scale_fill_gradientn(colors = c("blue", "white", "red"))
GeneInt <- c("SYTL2")

# 2021.12.04 45 vs 47 HeatMap ExNeuron only
# extra.features <- c('HBG2', 'HBB', 'RPS6', 'RPLP1', 'TFRC', 'TPT1', 'RPL8', 'GNB2L1', 'AHSP', 'EEF2')
# final.features <- c(var.features, extra.features)
# data <- ScaleData(data, assay = 'RNA', features = final.features)


extra.features <- c("SPARC", "YAP1",  "KPNA5",
                    "KCNQ1OT1",
                    "MIPOL1",
                    "SULT1B1",
                    "FAM241A",
                    "MIAT",
                    "RPAP2",
                    "UGDH-AS1",
                    "TSBP1-AS1",
                    "TMEM45A",
                    "WDPCP",
                    "SOD2",
                    "OR9H1P",
                    "TBC1D8B",
                    "ZBTB18",
                    "OR5AS1",
                    "CFAP54",
                    "STMN2",
                    "GRAMD4P3",
                    "COLCA1",
                    "FABP7",
                    "BCL11A",
                    "SRSF10",
                    "NME2",
                    "EIF3A",
                    "APMAP",
                    "SNHG8",
                    "PRRC2A",
                    "SEC61A1",
                    "CBX6",
                    "DEK",
                    "DST",
                    "SREK1",
                    "CDH11",
                    "IQCK",
                    "ERLEC1",
                    "TAF15",
                    "GTF2H5",
                    "MAP1LC3A",
                    "BRD3OS",
                    "XRN1",
                    "WBP2",
                    "NDUFB1",
                    "A2M",
                    "MED13",
                    "SPOCK1",
                    "ADD1",
                    "CALCOCO1",
                    "TNKS2",
                    "TMEM129",
                    "MRPS27",
                    "SELENOK",
                    "UBE2B",
                    "ARL3",
                    "U2AF2",
                    "SNHG7",
                    "FNDC3A",
                    "SORBS2",
                    "SLITRK4",
                    "FGFR1",
                    "CPSF6",
                    "DDX39B",
                    "BTG1",
                    "MARCHF7",
                    "ZFHX3",
                    "PIK3C2A",
                    "CYP51A1",
                    "DALRD3",
                    "CUL3",
                    "SNRPC",
                    "EIF5A",
                    "GPAA1",
                    "SLC25A39",
                    "RASSF2",
                    "EXTL2",
                    "TXNDC15",
                    "SEC22B",
                    "CHURC1",
                    "RPS12P3",
                    "TMEM50B",
                    "TNPO2",
                    "SMARCA5",
                    "ZBED6",
                    "STT3A",
                    "EWSR1",
                    "SMC3",
                    "MIA2",
                    "PHF3",
                    "TMED5",
                    "ADGRL3",
                    "CCT4",
                    "FZD3",
                    "TOMM6",
                    "CAPN12",
                    "KRT10",
                    "TMEM263",
                    "RPS7P11",
                    "RPL23AP42",
                    "UBE2R2")
final.features <- c(seurat_phase, extra.features)
# data <- ScaleData(data, assay = 'RNA', features = final.features)
seurat_ExNeuron <- ScaleData(seurat_ExNeuron, assay='RNA', features = final.features)
ExNeuron <- ScaleData(ExNeuron, assay = 'SCT', features = final.features)

ExNeuron <- Neu.Ast.markers.name
Idents(ExNeuron) <- "sample"
heat.data <- subset(ExNeuron, idents = c("ctrl_45",
                                         "ctrl_47"))
DoHeatmap(heat.data, features = c("KPNA5",
                                  "KCNQ1OT1",
                                  "MIPOL1",
                                  "SULT1B1",
                                  "FAM241A",
                                  "MIAT",
                                  "RPAP2",
                                  "UGDH-AS1",
                                  "TSBP1-AS1",
                                  "TMEM45A",
                                  "WDPCP",
                                  "SOD2",
                                  "OR9H1P",
                                  "TBC1D8B",
                                  "ZBTB18",
                                  "OR5AS1",
                                  "CFAP54",
                                  "STMN2",
                                  "GRAMD4P3",
                                  "COLCA1",
                                  "FABP7",
                                  "BCL11A",
                                  "SRSF10",
                                  "NME2",
                                  "EIF3A",
                                  "APMAP",
                                  "SNHG8",
                                  "PRRC2A",
                                  "SEC61A1",
                                  "CBX6",
                                  "DEK",
                                  "DST",
                                  "SREK1",
                                  "CDH11",
                                  "IQCK",
                                  "ERLEC1",
                                  "TAF15",
                                  "GTF2H5",
                                  "MAP1LC3A",
                                  "BRD3OS",
                                  "XRN1",
                                  "WBP2",
                                  "NDUFB1",
                                  "A2M",
                                  "MED13",
                                  "SPOCK1",
                                  "ADD1",
                                  "CALCOCO1",
                                  "TNKS2",
                                  "TMEM129",
                                  "MRPS27",
                                  "SELENOK",
                                  "UBE2B",
                                  "ARL3",
                                  "U2AF2",
                                  "SNHG7",
                                  "FNDC3A",
                                  "SORBS2",
                                  "SLITRK4",
                                  "FGFR1",
                                  "CPSF6",
                                  "DDX39B",
                                  "BTG1",
                                  "MARCHF7",
                                  "ZFHX3",
                                  "PIK3C2A",
                                  "CYP51A1",
                                  "DALRD3",
                                  "CUL3",
                                  "SNRPC",
                                  "EIF5A",
                                  "GPAA1",
                                  "SLC25A39",
                                  "RASSF2",
                                  "EXTL2",
                                  "TXNDC15",
                                  "SEC22B",
                                  "CHURC1",
                                  "RPS12P3",
                                  "TMEM50B",
                                  "TNPO2",
                                  "SMARCA5",
                                  "ZBED6",
                                  "STT3A",
                                  "EWSR1",
                                  "SMC3",
                                  "MIA2",
                                  "PHF3",
                                  "TMED5",
                                  "ADGRL3",
                                  "CCT4",
                                  "FZD3",
                                  "TOMM6",
                                  "CAPN12",
                                  "KRT10",
                                  "TMEM263",
                                  "RPS7P11",
                                  "RPL23AP42",
                                  "UBE2R2"),
          slot = "scale.data",
          assay = "SCT",
          disp.max = 3,
          draw.lines = TRUE 
) + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red"), na.value = "white") + theme(axis.text.y = element_text(size = 5))



####### ** With Jung. 2021.12.04 3개만 뽑아서 CTRL, CTRL_45 CTRL_47 ----
Idents(Neu.Ast.markers.name) <- "sample"
heat.data <- subset(Neu.Ast.markers.name, idents = c("ctrl",
                                                     "ctrl_45",
                                                     "ctrl_47"))
View(heat.data)
DoHeatmap(heat.data, features = find.all.markers_Neu.Ast.markers.name.top30$gene,
          slot = "counts", group.by = "sample") + scale_fill_gradientn(colors = c("blue", "white", "red"), na.value = "white")
####### **

# install.packages("pheatmap")
# library(pheatmap)
# mt <- matrix(1:9,3,3)
# colnames(mt) <- c("a","b","c")
# rownames(mt) <- c("a","b","c")
# pheatmap(mt)
# 
# # Your list of genes
# genelist <- c("a","c") 
# # Labels to plot
# labels <- rownames(mt) 
# # Set the rest of genes to ""
# labels[!labels %in% genelist] <- "" 
# pheatmap(mt, labels_row = labels)

#Ref.1
# counts <- GetAssyData(Neu.Ast.markers.name, assay="integrated", slot="data")
# genes <- c( "CYTL2", "COL5A1")
# counts <- as.matrix(counts[rownames(counts) %in% genes, ])
#Ref.2
# https://jokergoo.github.io/ComplexHeatmap-reference/book/more-examples.html
#Ref.3
# DoHeatmap(object, data.use = NULL, use.scaled = TRUE, cells.use = NULL,
#           genes.use = NULL, disp.min = -2.5, disp.max = 2.5, group.by = "ident",
#           group.order = NULL, draw.line = TRUE, col.low = "#FF00FF",
#           col.mid = "#000000", col.high = "#FFFF00", slim.col.label = FALSE,
#           remove.key = FALSE, rotate.key = FALSE, title = NULL, cex.col = 10,
#           cex.row = 10, group.label.loc = "bottom", group.label.rot = FALSE,
#           group.cex = 15, group.spacing = 0.15, assay.type = "RNA",
#           do.plot = TRUE)
#################################################################################


DefaultAssay(seurat_integrated.markers.01) <- "RNA"
Neu.Ast.markers.name.Allmarkers <- FindAllMarkers(Neu.Ast.markers.name, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
seurat_integrated.markers.01 <- Neu.Ast.markers.name.Allmarkers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC) ->top10

DoHeatmap(Neu.Ast.markers.name, features = top10$gene) + NoLegend() + scale_fill_gradientn(colors = c("blue", "white", "red"))

# Ex.In.Neuron.Astrocyte DE Analysis ----
seurat_ExNeuron <- subset(Neu.Ast.markers.name, idents = "Excitatory Neurons")
DimPlot(seurat_ExNeuron, split.by = "sample")
help("DimPlot")

violin_cell_type <- function(seurat_ExNeuron, genes, assay, slot, pt){
  VlnPlot(seurat_ExNeuron, features = c("SPARC", "YAP1"),
          assay = SCT,           # "SCT", "RNA"
          slot = data,             # "scale.data", "data"
          pt.size = pt,
          ncol = 1)
}
DefaultAssay(seurat_ExNeuron) <- "RNA"
VlnPlot(seurat_ExNeuron, features = c("SPARC", "YAP1"), split.by = "stim", assay = "RNA",
        slot = "data")

VlnPlot(seurat_ExNeuron, features = c("SPARC", "YAP1"),
        assay = RNA,           # "SCT", "RNA"
        slot = data,             # "scale.data", "data"
        pt.size = pt,
        ncol = 1)


VlnPlot(Neu.Ast.markers.name, features = c("SPARC", "YAP1"),
        assay = RNA,           # "SCT", "RNA"
        slot = data,             # "scale.data", "data"
        pt.size = pt,
        ncol = 1)


de <- function(x, id1, id2, assay){
  x <- FindMarkers(x,
                   ident.1 = id1,
                   ident.2 = id2,
                   test.use = "wilcox",
                   assay = assay,
                   slot = "data",
                   min.pct = 0.05,
                   logfc.threshold = 0.05)
  return(x)
}

# check
table(seurat_ExNeuron$integrated_snn_res.0.4)
table(seurat_ExNeuron$sample)

# DE by line
Idents(seurat_ExNeuron) <- "sample"

de.line.list_sct <- list()
de.line.list_sct[["ctrl_45 vs. ctrl_47"]] <- de(seurat_ExNeuron, id1 = "ctrl_45", 
                                          id2 = "ctrl_47", 
                                          assay = "SCT")
de.line.list_sct[["ctrl_45 vs. ctrl"]] <- de(seurat_ExNeuron, 
                                            id1 = "ctrl_45", 
                                            id2 = "ctrl", 
                                            assay = "SCT")
de.line.list_sct[["ctrl_47 vs. ctrl"]] <- de(seurat_ExNeuron, 
                                       id1 = "ctrl_47", 
                                       id2 = "ctrl",
                                       assay = "SCT")

# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_sct)){
  write.xlsx(de.line.list_sct[[i]], 
             file = "results/ExNeuron/de_line_sct_results.xlsx", 
             sheetName = names(de.line.list_sct[i]),
             append = T)
}

# DE RNA assay
# refernce: https://github.com/satijalab/seurat/issues/2906

de.line.list_rna <- list()
de.line.list_rna[["ctrl_45 vs. ctrl_47"]] <- de(seurat_ExNeuron, id1 = "ctrl_45", 
                                                id2 = "ctrl_47",  
                                          assay = "RNA")
de.line.list_rna[["ctrl_45 vs. ctrl"]] <- de(seurat_ExNeuron, 
                                             id1 = "ctrl_45", 
                                             id2 = "ctrl",  
                                            assay = "RNA")
de.line.list_rna[["ctrl_47 vs. ctrl"]] <- de(seurat_ExNeuron, 
                                             id1 = "ctrl_47", 
                                             id2 = "ctrl",
                                       assay = "RNA")
# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_rna)){
  write.xlsx(de.line.list_rna[[i]], 
             file = "results/ExNeuron/de_line_rna_results.xlsx", 
             sheetName = names(de.line.list_rna[i]),
             append = T)
}
DefaultAssay(seurat_ExNeuron) <- "RNA"
DefaultAssay(seurat_ExNeuron) <- "SCT"
seurat_ExNeuron$sample <- factor(seurat_ExNeuron$sample, levels = c("ctrl", "ctrl_47", "ctrl_45"))
plots <- VlnPlot(seurat_ExNeuron, features = c("YAP1",  "COL3A1", "APOE", "LRP10", "CXCL10", "TEAD3",
                                               "WWTR1",
                                               "RUNX3",
                                               "TEAD2",	
                                               "CCN2",	"YAP1",
                                               "TEAD1",	"TEAD4"),
                 split.by = "sample", log = TRUE, 
                 adjust = 1,
                 # y.max = NULL,
                 # same.y.lims = FALSE,
                 slot = "counts",
                 idents = c("ctrl","ctrl_45", "ctrl_47"), pt.size = 0, combine = FALSE)
wrap_plots(plots = plots, ncol = 3) 

plots <- VlnPlot(seurat_ExNeuron, features = c("SYTL2"),
                 split.by = "sample", log = TRUE, 
                 adjust = 1,
                 y.max = 1,
                 # same.y.lims = FALSE,
                 slot = "count",
                 idents = c("ctrl_45", "ctrl_47"), pt.size = 0, combine = FALSE)
wrap_plots(plots = plots, ncol = 2) + scale_y_continuous(limits = c(0.9,1.1))

help("VlnPlot")
res <- read.table("edgeR.result_CNTRLF_vs_ADF_new.txt", header=TRUE)
head(res)

# Make a basic volcano plot
with(res, plot(logFC, -log10(PValue), pch=20, main="Volcano plot Control Male vs AD Male", xlim=c(-4.5,5.2), ylim=c(-0.5,20)))

# Add colored points: red if padj<0.05, orange of log2FC>1, green if both)
with(subset(res, FDR<.05 ), points(logFC, -log10(PValue), pch=20, col="green"))
with(subset(res, abs(logFC)>2), points(logFC, -log10(PValue), pch=20, col="orange"))
with(subset(res, FDR<.05 & abs(logFC)>4), points(logFC, -log10(PValue), pch=20, col="red"))

# Label points with the textxy function from the calibrate plot
library(calibrate)
with(subset(res, FDR<.05 & abs(logFC)>4), textxy(logFC, -log10(PValue), labs=gene_id, cex=.8))



# Inhibitory Neurons
seurat_InNeuron <- subset(Neu.Ast.markers.name, idents = "Inhibitory Neurons")
seurat_InNeuron$sample <- factor(seurat_InNeuron$sample, levels = c("ctrl", "ctrl_47", "ctrl_45"))
plots2 <- VlnPlot(seurat_InNeuron, features = c("YAP1",  "COL3A1", "APOE", "LRP10", "CXCL10", "TEAD3",
                                                "WWTR1",
                                                "RUNX3",
                                                "TEAD2",	
                                                "CCN2",	"YAP1",
                                                "TEAD1",	"TEAD4"),
                  split.by = "sample", log = TRUE, 
                  adjust = 1,
                  y.max = NULL,
                  # same.y.lims = FALSE,
                  slot = "data",
                  idents = c("ctrl",  "ctrl_45", "ctrl_47"), pt.size = 0, combine = FALSE)
wrap_plots(plots = plots2, ncol = 3) 

DimPlot(seurat_InNeuron, split.by = "sample")

de <- function(x, id1, id2, assay){
  x <- FindMarkers(x,
                   ident.1 = id1,
                   ident.2 = id2,
                   test.use = "wilcox",
                   assay = assay,
                   slot = "data",
                   min.pct = 0.05,
                   logfc.threshold = 0.05)
  return(x)
}

# check
table(seurat_InNeuron$integrated_snn_res.0.4)
table(seurat_InNeuron$sample)

# DE by line
Idents(seurat_InNeuron) <- "sample"

de.line.list_sct <- list()
de.line.list_sct[["ctrl_45 vs. ctrl_47"]] <- de(seurat_InNeuron, id1 = "ctrl_45", 
                                                id2 = "ctrl_47", 
                                                assay = "SCT")
de.line.list_sct[["ctrl_45 vs. ctrl"]] <- de(seurat_InNeuron, 
                                             id1 = "ctrl_45", 
                                             id2 = "ctrl", 
                                             assay = "SCT")
de.line.list_sct[["ctrl_47 vs. ctrl"]] <- de(seurat_InNeuron, 
                                             id1 = "ctrl_47", 
                                             id2 = "ctrl",
                                             assay = "SCT")
# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_sct)){
  write.xlsx(de.line.list_sct[[i]], 
             file = "results/InNeuron/de_line_sct_results.xlsx", 
             sheetName = names(de.line.list_sct[i]),
             append = T)
}

# DE RNA assay
# refernce: https://github.com/satijalab/seurat/issues/2906

de.line.list_rna <- list()
de.line.list_rna[["ctrl_45 vs. ctrl_47"]] <- de(seurat_InNeuron, id1 = "ctrl_45", 
                                                id2 = "ctrl_47",  
                                                assay = "RNA")
de.line.list_rna[["ctrl_45 vs. ctrl"]] <- de(seurat_InNeuron, 
                                             id1 = "ctrl_45", 
                                             id2 = "ctrl",  
                                             assay = "RNA")
de.line.list_rna[["ctrl_47 vs. ctrl"]] <- de(seurat_InNeuron, 
                                             id1 = "ctrl_47", 
                                             id2 = "ctrl",
                                             assay = "RNA")
# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_rna)){
  write.xlsx(de.line.list_rna[[i]], 
             file = "results/InNeuron/de_line_rna_results.xlsx", 
             sheetName = names(de.line.list_rna[i]),
             append = T)
}

#Astrocyte
DefaultAssay(seurat_Astrocyte) = "RNA"
seurat_Astrocyte <- subset(Neu.Ast.markers.name, idents = "Astrocyte")
DoHeatmap(Neu.Ast.markers.name)
help("DoHeatmap")
# DoHeatmap now shows a grouping bar, splitting the heatmap into groups or clusters. This can
# be changed with the `group.by` parameter
DoHeatmap(Neu.Ast.markers.name, features = VariableFeatures(Neu.Ast.markers.name)[1:500], cells = 1:1000, size = 4,
           group.by = "sample", angle = 90, slot = "scale.data") + NoLegend()

seurat_Astrocyte$sample <- factor(seurat_Astrocyte$sample, levels = c("ctrl", "ctrl_47", "ctrl_45"))
DimPlot(seurat_Astrocyte)
plots1 <- VlnPlot(seurat_Astrocyte, features = c("FN1",  "COL3A1", "COL1A1", "LRP10", "CXCL10", "TEAD3",
                                                 "WWTR1",
                                                 "RUNX3",
                                                 "TEAD2",	
                                                 "CCN2",	"YAP1",
                                                 "TEAD1",	"TEAD4"),
                 split.by = "sample", log = NULL, 
                 adjust = 1,
                 y.max = NULL,
                 # same.y.lims = FALSE,
                 slot = "counts",
                 idents = c("ctrl",  "ctrl_45", "ctrl_47"), pt.size = 0, combine = FALSE)
wrap_plots(plots = plots1, ncol = 2) 


DimPlot(seurat_Astrocyte, split.by = "sample")
de <- function(x, id1, id2, assay){
  x <- FindMarkers(x,
                   ident.1 = id1,
                   ident.2 = id2,
                   test.use = "wilcox",
                   assay = assay,
                   slot = "data",
                   min.pct = 0.05,
                   logfc.threshold = 0.05)
  return(x)
}

# check
table(seurat_Astrocyte$integrated_snn_res.0.4)
table(seurat_Astrocyte$sample)

# DE by line
Idents(seurat_Astrocyte) <- "sample"

de.line.list_sct <- list()
de.line.list_sct[["ctrl_45 vs. ctrl_47"]] <- de(seurat_Astrocyte, id1 = "ctrl_45", 
                                                id2 = "ctrl_47", 
                                                assay = "SCT")
de.line.list_sct[["ctrl_45 vs. ctrl"]] <- de(seurat_Astrocyte, 
                                             id1 = "ctrl_45", 
                                             id2 = "ctrl", 
                                             assay = "SCT")
de.line.list_sct[["ctrl_47 vs. ctrl"]] <- de(seurat_Astrocyte, 
                                             id1 = "ctrl_47", 
                                             id2 = "ctrl",
                                             assay = "SCT")
# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_sct)){
  write.xlsx(de.line.list_sct[[i]], 
             file = "results/Astrocyte/de_line_sct_results.xlsx", 
             sheetName = names(de.line.list_sct[i]),
             append = T)
}

# DE RNA assay
# refernce: https://github.com/satijalab/seurat/issues/2906

de.line.list_rna <- list()
de.line.list_rna[["ctrl_45 vs. ctrl_47"]] <- de(seurat_Astrocyte, id1 = "ctrl_45", 
                                                id2 = "ctrl_47",  
                                                assay = "RNA")
de.line.list_rna[["ctrl_45 vs. ctrl"]] <- de(seurat_Astrocyte, 
                                             id1 = "ctrl_45", 
                                             id2 = "ctrl",  
                                             assay = "RNA")
de.line.list_rna[["ctrl_47 vs. ctrl"]] <- de(seurat_Astrocyte, 
                                             id1 = "ctrl_47", 
                                             id2 = "ctrl",
                                             assay = "RNA")
# export as xlsx
library(xlsx)
for(i in 1:length(de.line.list_rna)){
  write.xlsx(de.line.list_rna[[i]], 
             file = "results/Astrocyte/de_line_rna_results.xlsx", 
             sheetName = names(de.line.list_rna[i]),
             append = T)
}







DefaultAssay(Neu.Ast.markers.name) <- "integrated"
Neu.Ast.markers.name_h <- FindNeighbors(object = Neu.Ast.markers.name, dims = 1:30)


# Determine the clusters for various resolutions                                
Neu.Ast.markers.name_h <- FindClusters(object = Neu.Ast.markers.name_h, resolution = c(0.4, 0.6, 0.8))

integ_anchors_h <- FindIntegrationAnchors(object.list = Neu.Ast.markers.name_h,
                                          normalization.method = "SCT",
                                          anchor.features = integ_features_h)
seurat_integrated_h <- IntegrateData(anchorset = integ_anchors_h, normalization.method = "SCT")
seurat_integrated_h <- RunPCA(object = Neu.Ast.markers)

FeaturePlot(seurat_integrated, features = c("STMN2", "GAP43", "DCX", "VIM"),  reduction = "umap", cols = c("lightgrey", "darkred"), ncol = 3) & theme(plot.title = element_text(size = 10))
markers.to.plot <- c("STMN2", "GAP43", "DCX", "TBR1", "VIM" ,"SLC1A3", "CTIP2")
dot01(seurat_integrated, gene = markers.to.plot, "DotPlot (0.5)_by radius")
DotPlot(seurat_integrated, features = rev(markers.to.plot), cols = c("blue", "red"), dot.scale = 8, split.by = "stim") + RotatedAxis()
markers.to.plot <- c("GFAP", "AQP4", "GJA1","GLAST",   "OLIG1", "PDGFRA",    "SATB2", "STMN2", "GAP43", "DCX", "TBR1", "SYT4", "CNTNAP2", "ERBB4", "L1CAM", "NRN1", "NRP1")
markers.to.plot <- c("EOMES", "AQP4",     "SATB2", "STMN2", "GAP43", "DCX", "TBR1", "L1CAM", "NRN1", "NRP1")
Trimarkers <- c(c("AQP4",  "VIM" ,"SLC1A3", "SYTL2", "KCNJ6", "TPH1", "SATB2",  "WSB1", "FTH1P3", "KCNQ1OT1", "BASP1"))
m.neurons <- c("SYTL2",  "KCNJ6", "TPH1", "GAD1", "GAD2", "TBR1", "CUX2", "SATB2", "SNCB", "BRN2", "GAP43", "STMN2", "DCN" )
DotPlot(seurat_integrated, features = rev(m.neurons),  dot.scale = 10) + RotatedAxis()
DotPlot(seurat_integrated, features = rev(Trimarkers),  dot.scale = 10) + RotatedAxis()
FeaturePlot(seurat_integrated, features = c("AQP4", "VIM"),  reduction = "umap", cols = c("lightgrey", "darkred"), ncol = 3) & theme(plot.title = element_text(size = 10))

CO.seurat_integrated <- subset(seurat_integrated, idents = c("2", "3", "4", "11", "18", "19", "22", "24", "27", "29", "30"))
markers.to.plot <- c("AQP4", "SLC17A7", "TBR1",  "SLC32A1 ", "GAD2", "GAD1", "NRN1", "NRP1", "GAP43")
DotPlot(CO.seurat_integrated, features = rev(markers.to.plot),  dot.scale = 12) + RotatedAxis()
FeaturePlot(CO.seurat_integrated, features = c("NRN1",  "AQP4"),   max.cutoff = 'q10' 
            , reduction = "umap", cols = c("lightgrey", "darkred"), ncol = 3) & theme(plot.title = element_text(size = 10))
DimPlot(CO.seurat_integrated, label = TRUE, pt.size = 0.5, split.by = "sample") + NoLegend()

astrocyte.cells <- subset(CO.seurat_integrated, idents = "11")
Idents(astrocyte.cells) <- "stim"
avg.astrocyte.cells <- as.data.frame(log10(AverageExpression(astrocyte.cells, verbose = FALSE)$RNA))
avg.astrocyte.cells$gene <- rownames(avg.astrocyte.cells)
ggplot(avg.astrocyte.cells, aes(CTRL, AD)) + geom_point() + ggtitle("Astrocyte")

CO.seurat_integrated$celltype.stim <- paste(Idents(CO.seurat_integrated), CO.seurat_integrated$stim, sep = "_")
CO.seurat_integrated$celltype <- Idents(CO.seurat_integrated)
view(CO.seurat_integrated)
Idents(CO.seurat_integrated) <- "celltype.stim"
b.interferon.response <- FindMarkers(CO.seurat_integrated, ident.1 = "11_AD_AD", ident.2 = "11_CTRL_CTRL", verbose = FALSE)
view(b.interferon.response, n = 15)


CO.ast.seurat_integrated <- subset(seurat_integrated, idents = c( "11"))
est.YAP1 <- WhichCells(CO.seurat_integrated, expression = YAP1 > 0)
length(est.YAP1)   # 392

fplot(CO.ast.seurat_integrated, "YAP1", 1)


library(xlsx)
write.xlsx(avg.exp[["RNA"]], 
           file = "results/cluster11.Astrocyte.xlsx",
           col.names = TRUE,
           row.names = TRUE)
avg.exp <- AverageExpression(object = CO.seurat_integrated,
                             assays = "RNA",
                             features = c("HLA-DRB1", "HLA-DPB1","HLA-DQA1", "CD74", "IFI6", "IRF7",
                                          "ISG15", "STAT1", "IFIT3", "CD9", "TREM2", "LPL", "ITGAX",
                                          "CCL2", "CXCL10", "CCL8", "CXCL11","P2RY12", "P2RY13", "CX3CR1", "TMEM119"),
                             slot = "data")
view(avg.exp)

library(xlsx)
write.xlsx(avg.exp[["RNA"]], 
           file = "results/microglia_sub/vs. AD Chimeric/average expression of marker.xlsx",
           col.names = TRUE,
           row.names = TRUE)

# :: FeaturePlot----
DefaultAssay(seurat_integrated) <- "RNA"
Idents(seurat_integrated) <- "integrated_snn_res.0.4"
fplot <- function(obj, markers, ncol, min = NA, max = NA){FeaturePlot(obj,
                                                                      reduction = "umap",
                                                                      features = markers,
                                                                      label = TRUE,
                                                                      col = c("grey", "blue"),
                                                                      ncol = ncol,
                                                                      min.cutoff = min,
                                                                      max.cutoff = max,
                                                                      pt.size = 0.3)
}

fplot.list <- list(fplot(seurat_integrated, markers.list[["astro.genes"]], 3),
                   fplot(seurat_integrated, markers.list[["neuron.genes"]], 3)

                   )


names(fplot.list) <- names(markers.list)

for(i in 1:length(fplot.list)){
  
  # jpeg
  jpeg(filename = paste0("figures/cell_type/", names(fplot.list[i]),  ".jpeg"),
       quality = 100, res = 100,
       width = 2000, height = 1500)
  # print
  print(fplot.list[[i]])
  
  # device off
  dev.off()
}

Idents(seurat_integrated) <- res.list[[8]]
View(res.list)


# :: DotPlots ----
# Color setting
my_color <- c('yellow', 'red')

FeaturePlot(seurat_integrated, features = c("STMN2", "GAP43", "DCX", "VIM"),  reduction = "umap", cols = c("lightgrey", "darkred"), ncol = 3) & theme(plot.title = element_text(size = 10))

# dotplot
markers.to.plot <- c("STMN2", "GAP43", "DCX", "TBR1", "VIM")
markers.to.plot <- c("STMN2", "GAP43", "DCX", "TBR1")
DotPlot(seurat_integrated, features = rev(markers.to.plot), dot.scale = 8) + RotatedAxis()

dot <- function(obj, gene, title, scale){
  DotPlot(obj, 
          features = gene, 
          dot.scale = 6, 
          cols = my_color, 
          scale.by = scale) +           # scale.by = "size" or "radius"
    RotatedAxis() +
    labs(title = title) +
    theme(plot.title = element_text(hjust = 0.5))  +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5))
}


# Genes to draw dotplots with
View(names(markers.list))
markers.dot <- markers.list[c(1, 2, 6:9)]

# Re-name the list (make it simpler)
library(stringr)
names(markers.dot) <- str_sub(names(markers.dot), 1L, -7L)

# Draw dotplots by size
DefaultAssay(seurat_integrated) <- "RNA"
Idents(seurat_integrated) <- "integrated_snn_res.0.4"

svg(filename = "figures/cell_type/dot/dotplot_by_size.svg", width = 24, height = 8)
dot(seurat_integrated, gene = unlist(markers.dot), "DotPlot (0.4)_by size", "size")
dev.off()

# Draw dotplots by radius
svg(filename = "figures/cell_type/dot/dotplot_by_radius.svg", width = 24, height = 8)
dot(seurat_integrated, gene = unlist(markers.dot), "DotPlot (0.4)_by size", "radius")
dev.off()



# :: ViolinPlots ----
violin_cell_type <- function(x, genes, assay, slot, pt){
  VlnPlot(x, features = genes, 
          assay = assay,                # "SCT", "RNA"
          slot = slot,                  # "scale.data", "data"
          pt.size = pt, 
          ncol = 1)
}

cell_vln_rna <- list()
for(i in 1:length(markers.list)){
  cell_vln_rna[[i]] <- violin_cell_type(seurat_integrated, 
                                        markers.list[[i]], 
                                        "RNA",
                                        "data",
                                        1)
}


names(cell_vln_rna) <- names(markers.list)


# export
for(i in 1:length(cell_vln_rna)){
  # svg
  svg(filename = paste0("figures/cell_type/vln/rna_vlnplot_", names(markers.list[i]), ".svg"), 
      width = 6, height = 15)
  
  # plot
  print(cell_vln_rna[[i]])
  
  # device off
  dev.off()
}

## 2021.12.02. Recluster Ex.In.Neurons.Astrocyte ----
all.genes <- rownames(Neu.Ast.markers)
Neu.Ast.markers <- ScaleData(Neu.Ast.markers, features = all.genes)
Neu.Ast.markers <- RunPCA(Neu.Ast.markers, features = VariableFeatures(object = Neu.Ast.markers))

Neu.Ast.markers <- FindNeighbors(Neu.Ast.markers, dims = 1:10)
Neu.Ast.markers <- FindClusters(Neu.Ast.markers, resolution = 0.5)


# :: Reduction ----
# Run PCA
seurat_integrated_01 <- RunPCA(object = seurat_integrated_01)

# Plot PCA
Idents(seurat_integrated_01) <- "type"

svglite(filename = "figures/micro_chimeric_comparison/pca.svg", res = 100, quality = 100,
        width = 1000, height = 800)

PCAPlot(seurat_integrated_01, split.by = "type")  + 
  ggtitle("PCA_TriCulture vs. Chimeric MG") + 
  theme(axis.text.x = element_blank()) +
  # theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=0.5)) +
  theme(plot.title = element_text(hjust=0.5, face="bold"))

dev.off()


# Run UMAP and TSNE
seurat_integrated_01 <- RunUMAP(seurat_integrated_01, 
                                dims = 1:40,
                                reduction = "pca")


seurat_integrated_01 <- RunTSNE(seurat_integrated_01, 
                                dims = 1:40,
                                reduction = "pca")


# Plot UMAP                             
Idents(seurat_integrated_01) <- "type"
svglite(filename = "figures/micro_chimeric_comparison/umap_by_type_not_clustered_grouped.svg",
        res = 120, quality = 100,
        width = 1000, height = 1100)

DimPlot(seurat_integrated_01, group.by = "type", cols = c("gray", "red"))
dev.off()

# 2022.06.01 Re-clusering R01 grant ----

# seurat_integrated.selected.01 <- subset(seurat_integrated.selected.combined, idents = c("0", "1", "2",  "4",  "6", "7", "8", "9"))
table(Neu.Ast.markers.name@meta.data[["sample"]])
Neu.Ast.markers.name.list <- SplitObject(Neu.Ast.markers.name, split.by = "sample")

# normalize and identify variable features for each dataset independently
Neu.Ast.markers.name.list <- lapply(X = Neu.Ast.markers.name.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
})

# select features that are repeatedly variable across datasets for integration
features <- SelectIntegrationFeatures(object.list = Neu.Ast.markers.name.list)

Neu.Ast.markers.name.anchors <- FindIntegrationAnchors(object.list = Neu.Ast.markers.name.list, anchor.features = features)

# rm(Neu.Ast.markers.name.combined)
# this command creates an 'integrated' data assay
Neu.Ast.markers.name.combined <- IntegrateData(anchorset = Neu.Ast.markers.name.anchors)

DefaultAssay(Neu.Ast.markers.name.combined) <- "integrated"

# Run the standard workflow for visualization and clustering
Neu.Ast.markers.name.combined <- ScaleData(Neu.Ast.markers.name.combined, verbose = FALSE)
Neu.Ast.markers.name.combined <- RunPCA(Neu.Ast.markers.name.combined, npcs = 40, verbose = FALSE)
Neu.Ast.markers.name.combined <- RunUMAP(Neu.Ast.markers.name.combined, reduction = "pca", dims = 1:40)
Neu.Ast.markers.name.combined <- FindNeighbors(Neu.Ast.markers.name.combined, reduction = "pca", dims = 1:40)
Neu.Ast.markers.name.combined <- FindClusters(Neu.Ast.markers.name.combined, resolution = c(0.4, 0.8, 1.2))

View(names(Neu.Ast.markers.name.combined@meta.data))

Tri.res.list <- list(names(Neu.Ast.markers.name.combined@meta.data[15]),
                     
                     names(Neu.Ast.markers.name.combined@meta.data[17]),
                     
                     names(Neu.Ast.markers.name.combined@meta.data[23]))


Neu.Ast.markers.name.combined$integrated_snn_res.0.4 <- factor(Neu.Ast.markers.name.combined$integrated_snn_res.0.4,
                                                                        levels = 0:(length(unique(Neu.Ast.markers.name.combined$integrated_snn_res.0.4))-1))
Neu.Ast.markers.name.combined$integrated_snn_res.0.8 <- factor(Neu.Ast.markers.name.combined$integrated_snn_res.0.8,
                                                                        levels = 0:(length(unique(Neu.Ast.markers.name.combined$integrated_snn_res.0.8))-1))
Neu.Ast.markers.name.combined$integrated_snn_res.1.2 <- factor(Neu.Ast.markers.name.combined$integrated_snn_res.1.2,
                                                                        levels = 0:(length(unique(Neu.Ast.markers.name.combined$integrated_snn_res.1.2))-1))



DefaultAssay(Neu.Ast.markers.name.combined) <- "integrated"
Idents(Neu.Ast.markers.name.combined) <- "integrated_snn_res.0.4"

DimPlot(Neu.Ast.markers.name.combined,  label = TRUE, pt.size = 2, label.size = 7) + NoLegend()
Neu.Ast.markers.name.combined$stim <- factor(Neu.Ast.markers.name.combined$sample, levels = c("h10_01_b",  "h10_02_b", "h10_03_b"))
DimPlot(Neu.Ast.markers.name.combined,  label = TRUE, pt.size = 2, label.size = 7, split.by = "sample") + NoLegend()
DimPlot(Neu.Ast.markers.name.combined,  label = TRUE, pt.size = 0.8, label.size = 7, split.by = "day") + NoLegend()
DimPlot(Neu.Ast.markers.name.combined, label = TRUE, pt.size = 0.8, label.size = 7, group.by = "stim") + NoLegend()

DefaultAssay(Neu.Ast.markers.name.combined) <- "RNA"
Trimarkers <- c(c( "GFAP", "SLC1A3", "S100B", "VIM", "SOX2",  "AQP4", "ID4", "AGT", "MAP1B", "WSB1", "KCNQ1OT1", "KCNJ6", "PLP1", "MBP", "MOBP", "TOP2A", "MKI67"  ))
Trimarkers <- c(c( "AQP4", "ID4", "SLC1A3","GFAP","VIM", "WSB1", "KCNQ1OT1", "KCNJ6",  "TOP2A", "MKI67"  ))
dot01(Neu.Ast.markers.name.combined, gene = Trimarkers, "Percent expression                 Average gene expression")
dot(Neu.Ast.markers.name.combined , gene = Trimarkers, "DotPlot (2.0)_by size")

Neu.Ast.markers.name.combined.Allmarkers <- FindAllMarkers(Neu.Ast.markers.name.combined, only.pos = TRUE, min.pct = 0.10, logfc.threshold = 0.10)
Neu.Ast.markers.name.combined.Allmarkers.top5 <- Neu.Ast.markers.name.combined.Allmarkers %>%
  group_by(cluster) %>%
  slice_max(n = 10, order_by = avg_log2FC)

View(Neu.Ast.markers.name.combined.Allmarkers.top5)
View(Neu.Ast.markers.name.combined.Allmarkers)

table(Neu.Ast.markers.name.combined@meta.data$integrated_snn_res.0.4, Neu.Ast.markers.name.combined@meta.data$sample)

#__ ====
#__ ====
#__ ====


# [Monocle] ----
library(monocle3)

# 1. CDS creation ----

# function to extract raw data from seurat object
fetch_count <- function(x){
  as.sparse(GetAssayData(x, slot = "counts"))
}

# memory
# options(future.globals.maxSize = 4000 * 1024^8)
library(disk.frame)

# need a count data (extract from seurat object) from split_seurat
# make a list
count.list_M <- list()

# fetch count data from each sample
# split_seurat <- readRDS(file = "objects/Shen/split_seurat.rds")
count.list_M <- lapply(split_seurat, fetch_count)
names(count.list_M) <- paste0("count_", names(split_seurat))
View(count.list_M)


# check cell counts of each
sapply(count.list_M, ncol)
# count_ctrl    count_ctrl_45 count_ctrl_45_47    count_ctrl_47 
# 354             7924             1802            16816 



# Cell metadata
# make a list
meta.list <- list()
for(i in 1:length(split_seurat)){
  meta.list[[i]] <- split_seurat[[i]]@meta.data
}
names(meta.list) <- paste0("meta_", names(split_seurat))

View(meta.list)


# Gene annotation
gene.anno.list <- list()
for(i in 1:length(split_seurat)){
  gene.anno.list[[i]] <- data.frame("gene_short_name" = rownames(split_seurat[[i]]))
  rownames(gene.anno.list[[i]]) <- gene.anno.list[[i]][, 1]
}

names(gene.anno.list) <- paste0("gene_", names(split_seurat))

View(gene.anno.list)


# Assembly 
cds_list <- list()

for(i in 1:length(count.list_M)){
  cds_list[[i]] <- new_cell_data_set(expression_data = count.list_M[[i]],
                                     cell_metadata = meta.list[[i]],
                                     gene_metadata = gene.anno.list[[i]])
}

names(cds_list) <- names(split_seurat)
View(cds_list)


# _ Combine CDS objects ----
cds <- combine_cds(cds_list)

# 2. Pre-process ----
cds <- preprocess_cds(cds, num_dim = 100)

# Plot pc explained
plot_pc_variance_explained(cds) + 
  ggtitle("PCA_explained") +
  theme(plot.title = element_text(hjust = 0.5))


# 3. Dimension reduction ----
cds <- reduce_dimension(cds)
head(colData(cds))


# 4. Clustering
cds <- cluster_cells(cds)   # resolution set automatically
# cds <- cluster_cells(cds, resolution=1e-7)
# cds <- cluster_cells(cds, resolution=1e-10)
# cds <- cluster_cells(cds, resolution=1e-12)
plot_cells(cds)


# check for batch effect
library(svglite)
svglite(filename = "figures/Monocle3/QC/batch_effect.svg", width = 10, height = 10)
plot_cells(cds, color_cells_by="sample", label_cell_groups=FALSE)
dev.off()


# some groups are only from one sample --> need alignment
cds <- align_cds(cds, num_dim = 100, alignment_group = "sample")


# Dimension reduction
cds <- reduce_dimension(cds)

svglite(filename = "figures/Monocle3/QC/batch_effect_sample_aligned.svg", width = 10, height = 10)
plot_cells(cds, color_cells_by="sample", label_cell_groups=FALSE)
dev.off()

# Clustering
cds <- cluster_cells(cds, resolution=NULL)

svglite(filename = "figures/Monocle3/clustering/clustering_result_auto.svg", 
        width = 10, height = 10)

plot_cells(cds, group_label_size = 4) +
  ggtitle("Clustering Result: by Cluster") +
  theme(plot.title = element_text(hjust = 0.5, size = 10, face = "bold")) +
  theme(legend.text=element_text(size=7)) + #set the size of the text
  theme(legend.position="right") #put the color legend on the right


dev.off()


# Plot by partition
svglite(filename = "figures/Monocle3/clustering/clustering_result_partition_auto.svg", 
        width = 15, height = 10)

plot_cells(cds, 
           group_label_size = 4,
           color_cells_by = "partition") +
  ggtitle("Clustering Result: by Partition") +
  theme(plot.title = element_text(hjust = 0.5, size = 10, face = "bold")) +
  theme(legend.text=element_text(size=7)) + #set the size of the text
  theme(legend.position="right") #put the color legend on the right


dev.off()


# number of clusters: 25
cell_count_cluster <- data.frame(table(cds@clusters$UMAP$clusters))
colnames(cell_count_cluster) <- c("cluster", "cell count")
View(cell_count_cluster)

# number of partitions: 13
table(cds@clusters$UMAP$partitions)
cell_count_partition <- data.frame(table(cds@clusters$UMAP$partitions))
colnames(cell_count_partition) <- c("partition", "cell count")
View(cell_count_partition)

# saveRDS(cds, file = "objects/cds_aligned_by_sample.rds")
# cds <- readRDS(file = "objects/cds_aligned_by_sample.rds")


# 5. Cell type idenetification ----
# Find marker genes expressed by each partition
# marker_test_res <- top_markers(cds, group_cells_by="partition", 
#                                reference_cells=1000, cores=8)

marker_test_res <- top_markers(cds, group_cells_by="cluster", 
                               reference_cells=1000, cores=8)

marker_test_res$cell_group_ordered <- factor(marker_test_res$cell_group, levels = 1:25)

library(tibble)
library(dplyr)

top_specific_markers <- marker_test_res %>%
  filter(fraction_expressing >= 0.10) %>%
  group_by(cell_group_ordered) %>%
  top_n(5, pseudo_R2)

View(top_specific_markers)

# need to update the ReadMe
top_specific_markers <- top_specific_markers %>% arrange(cell_group_ordered)
View(top_specific_markers)


write.csv(top_specific_markers, file = "results/monocle3/top3_biomarkers_cluster_monocle.csv",
          row.names = F, col.names = T)

top_specific_marker_ids <- c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11", "AQP4")
top_specific_marker_ids <- unique(top_specific_markers %>% pull(gene_id))
plot_genes_by_group(cds,
                    top_specific_marker_ids,
                    group_cells_by="cluster",
                    ordering_type="maximal_on_diag",
                    max.size=5)

length(top_specific_marker_ids)
View(top_specific_marker_ids)


# Now, we can plot the expression and fraction of cells that express each marker in each group with the plot_genes_by_group function:

# jpeg(filename = "figures/Monocle3/cell type/top3_spe_markers_dotplot.jpeg",
#      width = 2000, height = 3000)

svglite(filename = "figures/Monocle3/cell type/top3_spe_markers_dotplot.svg",
        width = 8, height = 12)

plot_genes_by_group(cds,
                    top_specific_marker_ids,
                    group_cells_by="cluster",
                    ordering_type="maximal_on_diag",
                    max.size=5)

dev.off()


# mito genes among the unique biomarkers
length(top_specific_marker_ids)     # 79

library(stringr)
str_view(top_specific_marker_ids, "^MT-")

sum(substr(top_specific_marker_ids, 1, 3) == "MT-")       # first 3 letters of the vector = MT- --> found 4 mito genes
mt_genes_id <- which(substr(top_specific_marker_ids, 1, 3) == "MT-")       # indices

# extract genes that start with MT-
top_specific_marker_ids_no_mt <- top_specific_marker_ids[-mt_genes_id]

# Dotplot without MT- genes

svglite(filename = "figures/Monocle3/cell type/top3_spe_markers_dotplot_no_MT_genes.svg",
        width = 8, height = 12)


plot_genes_by_group(cds,
                    top_specific_marker_ids_no_mt,
                    group_cells_by="cluster",
                    ordering_type="maximal_on_diag",
                    max.size=3)

dev.off()



# DotPlots ----
# DotPlot using pre-defined markers
# dot plot function (The lowest gene expressed to be adjusted)

plot_cells(cds, genes=c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11"))

dot.mono_01 <- function(gene, min){
  plot_genes_by_group(cds,
                      gene,
                      group_cells_by="cluster",
                      ordering_type="none",
                      lower_threshold = min,
                      max.size=3) +
    theme(axis.text=element_text(size=5))
}

mono_dot.plot_list <- list()
library(ggplot2)

for(i in 1:5){
  mono_dot.plot_list[[i]] <- dot.mono_01(unlist(markers.dot), i) + 
    ggtitle(paste0("Monocle_DotPlot_All Pre-defined Markers_lower threshold ", i)) +
    theme(plot.title = element_text(hjust = 0.5))
}

names(mono_dot.plot_list) <- paste0("mono.dotplot_lower threshold_", 1:5)

# :: export ----
for(i in 1:length(mono_dot.plot_list)){
  svglite(filename = paste0("figures/Monocle3/cell type/dot_", names(mono_dot.plot_list[i]), ".svg"),
          width = 10, height = 10)
  print(mono_dot.plot_list[[i]])
  dev.off()
}

# FeaturePlots ----
svglite(filename = "figures/Monocle3/cell type/featureplot_all_markers.svg",
        width = 10, height = 10)

jpeg(filename = "figures/Monocle3/cell type/featureplot_all_markers.jpeg",
     width = 1500, height = 1500,
     res = 120, quality = 100)

# :: Monocle Joseph 2021.11.02 based on CellReports ----
plot_cells(cds, genes=unlist(markers.dot))
dev.off()
plot_cells(cds, genes=c("SYTL2", "ZNF385D", "KCNQ1OT1", "MAB21L3", "SLC1A3", "SLC7A11"))

plot_cells(cds, genes=unlist(markers.dot))

# :: FeaturePlots by cell type ----
mono_fplots_list <- list()
for(i in 1:length(markers.list)){
  mono_fplots_list[[i]] <- plot_cells(cds, genes = markers.list[[i]])
}

names(mono_fplots_list) <- names(markers.list)

# :: export ----
for(i in 1:length(markers.list)){
  # make a svg file
  svglite(filename = paste0("figures/Monocle3/cell type/featureplot_", names(markers.list[i]), ".svg"), 
          width = 10, height = 10)
  
  # draw a plot
  print(plot_cells(cds, genes = markers.list[[i]]))
  
  # off device
  dev.off()
}

# comeback to run 8/31 ====

