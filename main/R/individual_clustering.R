############### base spatial domain detection
###SpatialPCA
library(SpatialPCA)
load("??/data1.rds") 
data1 = CreateSpatialPCAObject(counts=sp_count,location=location,project= "SpatialPCA",gene.type="spatial",sparkversion="spark",numCores_spark=5, customGenelist=NULL,min.loctions = 20, min.features=20)
data1 = SpatialPCA_buildKernel(data1,kerneltype="gaussian", bandwidthtype="Silverman",bandwidth.set.by.user=NULL,sparseKernel=TRUE,sparseKernel_tol=1e-20,sparseKernel_ncore=1)
data1 = SpatialPCA_EstimateLoading(data1,fast=TRUE,SpatialPCnum=20)
data1 = SpatialPCA_SpatialPCs(data1, fast=TRUE)
clusterlabel= louvain_clustering(clusternum= clusternum,latent_dat=data1@SpatialPCs,knearest=round(sqrt(dim(data1@SpatialPCs)[2])) )
clusterlabel= louvain_clustering(clusternum=8,latent_dat=data1@SpatialPCs,knearest=round(sqrt(dim(data1@SpatialPCs)[2])) )
data1= clusterlabel


####BASS
library(BASS)
library(Seurat)
library(tidyverse)
library(gghighlight)
position1=read.csv(".../spatial/tissue_positions_list1.csv",header = T,row.names = 1)
data1=Read10X(".../filtered_feature_bc_matrix")
cnts <- list(data1)
xys=list(position1)
smps=c('1')
C <- C # number of cell types
R <- R # number of spatial domains
set.seed(1)
BASS <- createBASSObject(cnts, xys, C = C, R = R, beta_method = "SW")
BASS <- BASS.preprocess(BASS, doLogNormalize = TRUE,
                        doPCA = TRUE, scaleFeature = TRUE, nPC = 10)
BASS <- BASS.run(BASS)
BASS <- BASS.postprocess(BASS)
zlabels <- BASS@results$z # spatial domain labels
data2= zlabels[[1]]



###BayesSpace
library(BayesSpace)
library(ggplot2)
library(Matrix)
library(Seurat)
library(SingleCellExperiment)
seurat_obj <- Read10X(data.dir = data.dir)
spatial_positions <- spatial_positions
sce <- SingleCellExperiment(
  assays = list(counts = counts),
  colData = DataFrame(
    tissue = spatial_positions$tissue,
    row = spatial_positions$row,
    col = spatial_positions$col,
    imagerow = spatial_positions$imagerow,
    imagecol = spatial_positions$imagecol
  )
)

counts_dgCMatrix <- Matrix(counts, sparse = TRUE)
sce@assays@data@listData[["counts"]] <-counts_dgCMatrix
logcounts <- log1p(counts)
logcounts_dgCMatrix <- Matrix(logcounts, sparse = TRUE)
sce@assays@data@listData[["logcounts"]] <-logcounts_dgCMatrix
set.seed(101)
dec <- scran::modelGeneVar(sce)
top <- scran::getTopHVGs(dec, n = 2000)
set.seed(102)
sce <- scater::runPCA(sce, subset_row=top)
sce <- spatialPreprocess(sce, platform="Visium", skip.PCA=TRUE)
q <- q # Number of clusters
d <- d # Number of PCs
set.seed(104)
sce <- spatialCluster(sce, q=q, d=d, platform='Visium',
                      nrep=50000, gamma=3, save.chain=TRUE)
data3= sce@colData@listData[["spatial.cluster"]]





