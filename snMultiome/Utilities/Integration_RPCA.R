library(ggplot2)
library(Seurat)
library(uwot)
library(RColorBrewer)
library(data.table)


# Integration function ---------------------------------------------
Integration_RPCA <- function(Immune_proj_sub, split = "patientID", remove_rate = 0.01, k.score = 30, k.filter=200, k.weight=100, k.anchor = 20, 
                             hvgs = 2000, nfeatures = 2000, npcs = 30, Gini_nfeatures = 1000, Gini_res = 0.4,
                             method = "rpca", Gini_mode = F, features = 'NULL'){
  DefaultAssay(Immune_proj_sub) <- "RNA"
  skm.list <- SplitObject(Immune_proj_sub, split.by = split)

  if(features == 'NULL'){
    if(Gini_mode){
      # normalize and identify variable features for each dataset independently
      skm.list <- lapply(X = skm.list, FUN = function(x) {
        x <- NormalizeData(x)
        x <- Gini_HVGs(x, Gini_nfeatures = Gini_nfeatures, Gini_res = Gini_res)
      })
      
      # select features that are repeatedly variable across datasets for integration 
      # run PCA on each dataset using these features
      features <- SelectIntegrationFeatures(object.list = skm.list, nfeatures = nfeatures, fvf.nfeatures = NULL)
    }else{
      # normalize and identify variable features for each dataset independently
      skm.list <- lapply(X = skm.list, FUN = function(x) {
        x <- NormalizeData(x)
        x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = hvgs)
      })
      # select features that are repeatedly variable across datasets for integration 
      # run PCA on each dataset using these features
      features <- SelectIntegrationFeatures(object.list = skm.list, nfeatures = nfeatures)
    }
  }

  mtx.1 = Immune_proj_sub@assays$RNA@counts
  rs = rowSums(mtx.1 > 0)
  cell_num = dim(Immune_proj_sub)[2]
  features = setdiff(features, names(which(rs < remove_rate*cell_num)))

  skm.list <- lapply(X = skm.list, FUN = function(x) {
    x <- ScaleData(x, features = features, verbose = FALSE)
    x <- RunPCA(x, features = features, verbose = FALSE, npcs = npcs)
  })
  
  if(method == "cca"){
    skm.anchors <- FindIntegrationAnchors(object.list = skm.list, anchor.features = features, reduction = "cca", k.filter = k.filter)
  }else{
    skm.anchors <- FindIntegrationAnchors(object.list = skm.list, anchor.features = features, reduction = "rpca", k.filter = k.filter, k.score = k.score, k.anchor = k.anchor)
  }

  # this command creates an 'integrated' data assay
  Immune_proj_sub <- IntegrateData(anchorset = skm.anchors, k.weight = k.weight)

  return(list(Integrated_obj = Immune_proj_sub, anchor = skm.anchors))
}

