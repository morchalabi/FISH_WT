# A script to read in and process WT FISH data from CosMx and Atera.
# The input data: https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/ffpe-dataset/cosmx-human-whole-transcriptome-colon-dataset/

library(data.table)
library(Seurat)
library(BPCells)
library(Matrix)
library(ggplot2)
library(patchwork)
library(viridis)

# STEP 1: Loading ST data ####

if(!file.exists('CRC_Seurat_object.RData'))
{
  ## step 1.1: reading in meta data ####
  
  metadata = fread("S0_metadata_file.csv.gz", data.table = FALSE)     # cell == cell_id are study-wide unique identifiers, while cell_ID is unique within each FOV
                                                                      # Transcripts that were not assigned to a cell have cell_ID = 0.
  
  ## step 1.2: reading in the expression matrix (chunk by chunk) ####
  
  con = gzfile(description = "S0_exprMat_file.csv.gz", open = "rt")     # rows: cells, columns: gene
  
  ### step 1.2.1 reading gene names ####
  
  header_ = strsplit(readLines(con, n = 1), ",", fixed = TRUE)[[1]]
  genes_ = header_[-c(1,2)]      # the first two columns are fov and cell_ID; rest are gene names
  
  ### step 1.2.2: reading expression matrix in chunks ####
  
  chunk_size = 10000
  chunks = list()           # expression matrix sub-matrix
  fov_cell_ID = list()      # list of cells within each FOV in the expression matrix. metadata has the same columns
                            # these two are used to check if the expression matrix and metadata match.
  i_ = 1
  while(TRUE)
  {
    lines_ = readLines(con, n = chunk_size)
    if (length(lines_) == 0) break()
    
    chunk_ = as.matrix(fread(text = lines_, data.table = FALSE), drop = FALSE)
    
    # conversion to sparse matrix to save memory
    
    fov_cell_ID[[i_]] = chunk_[,c(1,2)]     # first two columns are fov and cell_ID
    chunk_ = Matrix(chunk_[,-c(1,2)], sparse = TRUE)
    chunks[[i_]] = t(chunk_)
    rm(chunk_, lines_); gc()
    
    cat("Processed", i_ * chunk_size, "cells\n")
    
    i_ = i_ + 1
  }
  close(con)
  chunks = do.call(what = cbind, args = chunks)
  fov_cell_ID = do.call(what = rbind, args = fov_cell_ID)
  
  ## step 1.3: creating Seurat object ####
  
  if(identical(fov_cell_ID[,1], metadata$fov) && identical(fov_cell_ID[,2], metadata$cell_ID))
  {
    cat("fov and cell_ID in the expression matrix match the metadata\n")
    rownames(metadata) = colnames(chunks) = metadata$cell
  }else
  {
    cat("fov and cell_ID in the expression matrix do not match the metadata\n")
    metadata = metadata[match(paste(fov_cell_ID[,1], fov_cell_ID[,2], sep = "_"), paste(metadata$fov, metadata$cell_ID, sep = "_")), ]
    rownames(metadata) = colnames(chunks) = metadata$cell
  }

  rownames(chunks) = genes_
  st_ = CreateSeuratObject(counts = chunks, assay = "CRC", meta.data = metadata, project = "WTX_CosMx_CRC")
  save(st_, file = "CRC_Seurat_object.RData")
  
}else
{
  load("CRC_Seurat_object.RData")
}

# STEP 2: QC ####

## step 2.1: negative controls and system controls ####

# negative features: are negative-control probes. They are designed to measure nonspecific/background signal.
# system features: are system-control probes, which monitor technical aspects of the assay rather than measuring biological transcripts.
summary(st_$nCount_negprobes)
summary(st_$nFeature_negprobes)
quantile(st_$nCount_negprobes, c(.5, .90, .95, .99, .995, .999))
cntr_features = grep("^Negative|negative|System|system",rownames(st_), value = F)     # these are not genes, but negative control probes and system controls
head(rownames(st_)[cntr_features],50)
length(cntr_features)

st_bio = subset(st_, features = -cntr_features, droplevels.meta.data = T)             # remove negative and system controls from the Seurat object
rm(st_); gc()

## step 2.2: scRNAseq steps ####

# original metadata already has nFeature_RNA & nCount_RNA that discards negative and system controls,
# but to keep the pipeline consistent, we will recalculate them here. nCount_CRC and nCount_CRC created
# by CreateSeuratObject() does not discard the controls and thus should not used in downstream analysis.
st_bio$nFeature_CRC = colSums(st_bio[["CRC"]]$counts > 0)
st_bio$nCount_CRC = colSums(st_bio[["CRC"]]$counts)

st_bio[["percent.mt"]] = PercentageFeatureSet(st_bio, pattern = "^MT-", assay = "CRC")      # percentage of MT genes for each cell

summary(st_bio$nCount_CRC)
summary(st_bio$nFeature_CRC)
summary(st_bio$percent.mt)
quantile(st_bio$nCount_CRC, c(.01, .05, .25, .50, .75, .95, .99, .995, .999))
quantile(st_bio$nFeature_CRC,c(.01, .05, .25, .50, .75, .95, .99, .995, .999))
quantile(st_bio$percent.mt,c(.50, .75, .90, .95, .99, .995, .999))
VlnPlot(st_bio, features = c("nCount_CRC", "nFeature_CRC", "percent.mt"), log = T, ncol = 3, pt.size = 0)
FeatureScatter(st_bio, feature1 = "nCount_CRC", feature2 = "nFeature_CRC")

## step 2.3: segmentation ####

# cell area
summary(st_bio$Area.um2)
quantile(st_bio$Area.um2,c(.01, .05, .25, .50, .75, .95, .99, .995, .999))
FeatureScatter(st_bio, feature1 = "Area.um2", feature2 = "nCount_CRC", log = F)
FeatureScatter(st_bio, feature1 = "Area.um2", feature2 = "nFeature_CRC")

# RNA density
st_bio$RNA_density = st_bio$nCount_CRC / st_bio$Area.um2     # mean(st_bio$RNA_density) == mean transcripts per um² (see README)
plot(st_bio$RNA_density, st_bio$nCount_CRC, log = "xy", pch = 20, cex = 0.07, col = rgb(0,0,0,0.1), xlab = "RNA density (transcripts per um²)", ylab = "Total RNA counts", main = "RNA density vs total RNA counts")
plot(density(st_bio$RNA_density), main = "Distribution of RNA density", xlab = "RNA density", ylab = "Distribution")
m = mean(st_bio$RNA_density)
abline(v = m, col = "red", lty = 2)
text(x = m, y = par("usr")[4], labels = paste("mean =", round(m, 2)), pos = 1, col = "red")

# STEP 3: Spatial map ####

st_map = st_bio@meta.data[,c("CenterX_global_px", "CenterY_global_px", "CenterX_local_px", "CenterY_local_px", "fov", "nFeature_CRC", "nCount_CRC", "Area.um2", "RNA_density", "percent.mt")]
st_map$nFeature_CRC = log1p(st_map$nFeature_CRC)
st_map$nCount_CRC = log1p(st_map$nCount_CRC)
st_map = st_map[order(st_map$Area.um2, decreasing = F),]      # sorting rows based on cell size!

## step 3.1: spatial map of cell area (um²) ####

breaks_ = seq(min(st_map$Area.um2),max(st_map$Area.um2), length.out = 11)
st_map$bins_ = cut(st_map$Area.um2, breaks = breaks_, include.lowest = T)
scale_ = max(st_map$Area.um2)/min(st_map$Area.um2)/200
intervals_ = length(unique(st_map$bins_))     # cut() returns a fixed number of levels whether or not any value falls into that level.
                                              # This is why the number of legend keys could be different. So we need to get the number
                                              # of unique levels to determine the actual number of intervals.
p1_ = ggplot(data = st_map, aes(x = CenterX_global_px, y = CenterY_global_px, color = bins_, size = Area.um2))+
  theme_void()+
  theme(plot.title = element_text(hjust = 0.5), title = element_text(face = 'bold'),
        legend.position = "right", legend.key.size = unit(5, "mm"))+
  labs(color = "Area (um²)", title = "Cell area (um²)")+
  geom_point(pch = 16)+
  scale_radius(range = c(0,1))+
  scale_color_manual(values = colorRampPalette(colors = c('grey95','yellow3','red4','blue4'), space = 'Lab')(10))+
  guides(size = 'none', color = guide_legend(override.aes = list(size = (1:intervals_)*scale_)))

### step 3.1.1: density plot of cell area (um²) ####

rng_ = range(st_map$Area.um2)
quartiles_ = quantile(st_map$Area.um2, probs = c(0.25, 0.5, 0.75))
IQR_ = IQR(st_map$Area.um2)
lw_ = max(rng_[1], quartiles_[1] - 1.5 * IQR_,0)
uw_ = min(quartiles_[3] + 1.5 * IQR_, rng_[2])
breaks_ = union(round(seq(rng_[1],rng_[2],length.out = 4),2), c(lw_, quartiles_["50%"], uw_))
p2_ = ggplot(st_map, aes(x = Area.um2))+
  theme_classic()+
  theme(plot.title = element_text(hjust = 0.5), title = element_text(face = 'bold'))+
  labs(title = "Distribution of cell area (um²)", x = "Area (um²)")+
  geom_density(fill = 'lightblue', color = 'black')+
  geom_vline(xintercept = c(lw_, quartiles_["50%"], uw_), linetype = "dashed", color = "black")+
  coord_transform(x = "log1p")+
  scale_x_continuous(breaks = breaks_, labels = breaks_)+
  scale_y_continuous(expand = c(0,0), limits = c(0,NA))

## step 3.2: spatial map of RNA density ####

breaks_ = seq(min(st_map$RNA_density),max(st_map$RNA_density), length.out = 11)
st_map$bins_ = cut(st_map$RNA_density, breaks = breaks_, include.lowest = T)
p3_ = ggplot(data = st_map, aes(x = CenterX_global_px, y = CenterY_global_px, color = bins_, size = Area.um2))+
  theme_void()+
  theme(plot.title = element_text(hjust = 0.5), title = element_text(face = 'bold'),
        legend.position = "right", legend.key.size = unit(0, "mm"))+
  labs(color = "RNA density", title = "RNA density")+
  geom_point(pch = 16)+
  scale_radius(range = c(0,1))+
  scale_color_manual(values = colorRampPalette(colors = c('grey95','yellow3','red4','blue4'), space = 'Lab')(10))+
  guides(size = 'none', color = guide_legend(override.aes = list(size = 5, shape = 15)))

## step 3.3: spatial map of total transcripts (nCount_CRC) ####

breaks_ = seq(min(st_map$nCount_CRC),max(st_map$nCount_CRC), length.out = 6)
st_map$bins_ = cut(st_map$nCount_CRC, breaks = breaks_, include.lowest = T)
p4_ = ggplot(data = st_map, aes(x = CenterX_global_px, y = CenterY_global_px, color = bins_, size = Area.um2))+
      theme_void()+
      theme(plot.title = element_text(hjust = 0.5), title = element_text(face = 'bold'),
            legend.position = "right", legend.key.size = unit(0, "mm"))+
      labs(color = "log1p(nCount)", title = "Total number of transcripts")+
      geom_point(pch = 16)+
      scale_radius(range = c(0,1))+
      scale_color_manual(values = colorRampPalette(colors = c('grey95','yellow','green','blue'), space = 'Lab')(5))+
      guides(size = 'none', color = guide_legend(override.aes = list(size = 5, shape = 15)))

## step 3.4: spatial map of nFeature_CRC ####

breaks_ = seq(min(st_map$nFeature_CRC),max(st_map$nFeature_CRC), length.out = 6)
st_map$bins_ = cut(st_map$nFeature_CRC, breaks = breaks_, include.lowest = T)
p5_ = ggplot(data = st_map, aes(x = CenterX_global_px, y = CenterY_global_px, color = bins_, size = Area.um2))+
      theme_void()+
      theme(plot.title = element_text(hjust = 0.5), title = element_text(face = 'bold'),
            legend.position = "right", legend.key.size = unit(0, "mm"))+
      labs(color = "log1p(nFeature)", title = "Number of unique genes")+
      geom_point(pch = 16)+
      scale_radius(range = c(0,1))+
      scale_color_manual(values = colorRampPalette(colors = c('grey95','yellow','green','blue'), space = 'Lab')(5))+
      guides(size = 'none', color = guide_legend(override.aes = list(size = 5, shape = 15)))

combined_ = (p1_ + p2_ + p3_ + p4_ + p5_) + plot_layout(ncol = 2, nrow = 3)
ggsave(plot = combined_, filename = "Spatial_maps_combined.pdf", device = 'pdf', width = 18, height = 27, bg = 'white')
rm(st_map,combined_, p1_, p2_, p3_, p4_, p5_); graphics.off(); gc()

# STEP 4: Filtering low-quality cells ####
# nFeature_CRC, nCount_CRC, percent.mt, Area.um2, and RNA_density are all metrics that can be used to filter out low-quality cells
# in spatial transcriptomics data. The thresholds for filtering can vary depending on the specific dataset and the goals of the analysis.

genes_to_keep = names(rowSums(0 < st_bio[["CRC"]]$counts))                                              # calculates the number of cells expressing each gene (min.features)
cells_to_keep = st_bio@meta.data$cell[20 <= st_bio$nFeature_CRC & st_bio$Area.um2 < 605]                # keeps cells with at least one gene expressed (min.cells)
st_bio = subset(st_bio, features = genes_to_keep, cells = cells_to_keep, droplevels.meta.data = T)      # remove genes that are not expressed in any cell)
rm(genes_to_keep, cells_to_keep); gc()

# STEP 5: Conversion to ST object ####

# ImageDimPlot expects x to be the vertical axis and y to be the horizontal axis, so we swap the coordinates here.
coords_df = data.frame(x = st_bio$CenterY_global_px,
                       y = st_bio$CenterX_global_px,
                       cell = colnames(st_bio))

cents_ = CreateCentroids(coords_df)
fov_ = CreateFOV(coords = list(centroids = cents_), type = "centroids", assay = "CRC")
st_bio[["global"]] = fov_
rm(coords_df, cents_, fov_); gc()

# STEP 6: Downstream analysis of spatial transcriptomics data ####

## step 6.1: single-cell pre-processing ####

st_bio = NormalizeData(st_bio)
write_matrix_dir(mat = st_bio[["CRC"]]@layers$counts, dir = 'bpcells_counts', overwrite = T)
st_bio[["CRC"]]@layers$counts = open_matrix_dir(dir = 'bpcells_counts')
write_matrix_dir(mat = st_bio[["CRC"]]@layers$data, dir = 'bpcells_data', overwrite = T)
st_bio[["CRC"]]@layers$data = open_matrix_dir(dir = 'bpcells_data')
gc()

st_bio = FindVariableFeatures(st_bio, selection.method = "vst", nfeatures = 3000, assay = "CRC")
st_bio = ScaleData(st_bio); gc()

## step 6.2: dimensionality reduction ####
st_bio = RunPCA(st_bio, npcs = 50); gc()
st_bio = RunUMAP(st_bio,
                 dims = 1:30,
                 n.neighbors = 30L,
                 n.epochs = 200,
                 min.dist = 0.3); gc()

## step 6.3: clustering ####

st_bio = FindNeighbors(st_bio, dims = 1:30)
st_bio = FindClusters(st_bio, resolution = 0.3)

saveRDS(object = st_bio, file = "CRC_Seurat_BCPCells.Rds"); gc()

DimPlot(st_bio, reduction = "umap", label = T, label.box = T)

## step 6.4: DGEA ####

# TO DO: add DGEA code here

## step 6.5: spatial maps of clusters ####

# see https://www.mdpi.com/2306-5354/7/4/130#fig_body_display_bioengineering-07-00130-f001
p1_ = ImageDimPlot(st_bio, fov = "global", group.by = "seurat_clusters", cols = "polychrome", axes = F)
p2_ = ImageDimPlot(st_bio, fov = "global",
             cells = WhichCells(st_bio, idents = c(0,1,4)),
             cols = c("red",          # invasive adenocarcinoma
                      "orange2",      # muscularis layer: stroma
                      "green4"))      # mucosa layer: normal crypt-rich epithelial compartment

p3_ = ImageFeaturePlot(st_bio, features = "OLFM4", fov = "global",
                 min.cutoff = NA, max.cutoff = 'q90',
                 cols = c("grey80", "red4"))

combined_ = (p1_ + p2_ + p3_) + plot_layout(ncol = 2, nrow = 3)
ggsave(plot = combined_, filename = "Spatial_maps_clusters.png", device = 'png', width = 18, height = 27, bg = 'white', dpi = 400)

# p_ = FeaturePlot(s_, features = genes_,
#                  split.by = "condition",
#                  max.cutoff = 'q99', min.cutoff = 'q30',
#                  pt.size = .7, label = T, label.size = 5, label.color = 'blue3',
#                  order = T, cols = c("grey90", "red3"), coord.fixed = T)

Rerun from step 5