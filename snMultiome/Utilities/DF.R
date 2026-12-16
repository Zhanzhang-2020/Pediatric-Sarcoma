FindDoublets <- function(counts, PCs = 1:50, 
                         sct = FALSE, multiome = TRUE){
  # It's better to process samples separately, because the actual doublets from different samples may be different,
  # so it is not reasonable to identify them using the same metric
  
  # https://nbisweden.github.io/workshop-scRNAseq/labs/compiled/seurat/seurat_01_qc.html
  if(multiome){
    mtx <- counts$`Gene Expression`
  }
  else{
    mtx <- counts
  }
  seurat.rna <- CreateSeuratObject(counts = mtx, project = "Sarcoma", min.cells = 0, min.features = 0)
  seurat.rna[["percent.mt"]] <- PercentageFeatureSet(seurat.rna, pattern = "^MT-")
  # seurat.rna <- subset(seurat.rna, subset = nCount_RNA > 400 & nCount_RNA < 40000 & percent.mt < 10)
  seurat.rna <- NormalizeData(seurat.rna, normalization.method = "LogNormalize", scale.factor = 10000)
  # 
  seurat.rna <- FindVariableFeatures(seurat.rna, selection.method = "vst", nfeatures = 2000)
  seurat.rna <- ScaleData(seurat.rna)
  seurat.rna <- RunPCA(seurat.rna, features = VariableFeatures(object = seurat.rna))
  seurat.rna <- RunUMAP(seurat.rna, dims = 1:20)
  
  #pk Identification 
  sweep.res.list_ER <- paramSweep_v3(seurat.rna, PCs = PCs, sct = sct)
  sweep.stats_ER <- summarizeSweep(sweep.res.list_ER, GT = FALSE)
  bcmvn_ER <- find.pK(sweep.stats_ER)
  # postscript(paste0("Figures_DF/",sample_name,"_pKselection.eps"), width = 15, height = 12)
  # barplot(bcmvn_ER$BCmetric, names.arg = bcmvn_ER$pK, las=2)
  # dev.off()
  pK_infer <- bcmvn_ER[bcmvn_ER$BCmetric == max(bcmvn_ER$BCmetric), ]$pK
  pK_infer <- as.numeric(levels(pK_infer))[pK_infer]
  
  #Homotypic Doublet Proportion Estimate
  #In a typical 10x experiment the proportion of doublets is linearly dependent on the amount of loaded cells
  exp_rate <- (dim(seurat.rna)[2] / 2000) * 0.016
  nExp_poi <- round(exp_rate*nrow(seurat.rna@meta.data)) 
  #nExp_poi.adj <- round(nExp_poi*(1-homotypic.prop))
  
  # Run doubletFinder
  seurat.rna <- doubletFinder_v3(seurat.rna, PCs = PCs, pN = 0.25, pK = pK_infer, nExp = nExp_poi, reuse.pANN = FALSE, sct = FALSE)
  # DF.ER = colnames(seurat.rna@meta.data)[grepl("DF.classification", colnames(seurat.rna@meta.data))]
  # 
  # #check the proportion of doublets in the sample
  # prop.table(table(seurat.rna@meta.data[,DF.ER]))[1]
  
  DF.ER = colnames(seurat.rna@meta.data)[grepl("DF.classification", colnames(seurat.rna@meta.data))]
  seurat.rna = seurat.rna[, seurat.rna@meta.data[, DF.ER] == "Singlet"]
  bc = colnames(seurat.rna@assays$RNA@counts)
  return(bc)
}
