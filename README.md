# Pediatric_Sarcoma

Description of the codes used in generating the manuscript. The study combines both snMultiome and
CODEX (spatial proteomics) assays, and the codes are organized into one directory per assay, each
divided into numbered steps:

- [`snMultiome/`](snMultiome/) -- single-nucleus multiome (paired snRNA-seq + snATAC-seq). Steps `01`-`08`.
- [`CODEX/`](CODEX/) -- CODEX / PhenoCycler-Fusion spatial proteomics. Steps `1`-`6`.

## Before you run

Every script opens with a configuration block; set it for your environment before running:

```r
BASE_DIR   <- "/path/to/your/"          # your project data root
SCRIPT_DIR <- "/path/to/your/Scripts"   # the directory holding this repository (Utilities/, reference_data/)
```

Directories run in numeric order, and scripts within a directory run in the order listed. Output
folders named in a script's configuration block need to exist before the script runs.

# snMultiome

## 01 Preprocess snRNA-seq and snATAC-seq data

- 01a_rna_per_sample_preprocess.R -- process each sample from Cell Ranger ARC output

  Reads each sample's `filtered_feature_bc_matrix`, removes doublets with DoubletFinder, applies the
  QC filters and saves one Seurat object per sample. Install and load DoubletFinder before running.
  The sample list is defined at the top of the script and all samples are processed in one run.

- 01b_rna_combine_preprocess.R -- merge the per-sample RNA objects and process the combined object

  Reads all per-sample objects from `01a`, scores cell cycle and heat shock genes (lists in
  `reference_data/`), regresses these out during scaling, and saves `RNA_combine_sarcoma.rds`. The
  `Matrix.utils` package is required.

- configure_user.txt -- scATAC-pro configuration file used for all snATAC-seq processing

  Run scATAC-pro on each sample's ATAC FASTQs with this file before `01c`. Replace the
  `<SCRIPT_DIR>` placeholders with the path to this repository, and set the minimum fraction of
  reads in peaks and the expected doublet rate.

- 01c_atac_peak_filter.R -- filter each sample's MACS2 peaks by score and fold enrichment

  Reads the blacklist-removed peak file in each sample's scATAC-pro output and writes a filtered
  peak file next to it. Set `SCATACPRO_DIR` to the folder holding the per-sample scATAC-pro outputs.

- 01d_atac_merge_peaks.sh -- merge peaks across samples and rebuild the peak-by-cell matrices

  It runs the scATAC-pro modules `mergePeaks`, `reConstMtx` and `integrate_mtx` inside the
  scATAC-pro 1.5.0 Singularity image. Set `SCATACPRO_DIR`, `SCATACPRO_SIF` and the `--bind` mount
  for your system. The output is a merged peak set and one combined ATAC object.

- 01e_atac_preprocess_combine.R -- process the combined ATAC object

  Set `ATAC_VFACS_FILE` to the combined object from `01d`. Outputs are `All_ATAC_combine.rds` and
  the reciprocal-LSI integrated `ATAC_integrated_lsi.rds`.

- 01f_rna_atac_intersect.R -- keep the multiome samples and the barcodes shared by RNA and ATAC

  Reads the combined RNA and ATAC objects as `RNA_integrated.rds` and `ATAC_combine.rds`; point
  `RNA_OBJ_FILE` and `ATAC_OBJ_FILE` at your combined objects from `01b` and `01e`. It saves the two
  intersected objects used by `01g`.

- 01g_rna_atac_joint_object.R -- build the joint RNA + ATAC object

  Combines the two intersected objects from `01f` into one Seurat object with RNA and ATAC assays,
  processes both modalities and saves `(RNA+ATAC)_combine_sarcoma.rds`.

## 02 Primary cell type annotation and QC

- 01_Annotation_by_SarcomaSubtype.R -- process each sarcoma subtype separately and score signatures

  Splits `RNA_combine_sarcoma.rds` by subtype, clusters each subtype and scores cell type and tumor
  signatures with AUCell, using the signature files in `reference_data/`. It saves
  `RNA_combine_<subtype>.rds`.

- 02_inferCNV_prep_SplitBySample.R -- split the combined object by sample for inferCNV

  Writes one object per sample to `SeuratObj/ForInferCNV_Bysample_AllCells/`.

- 03_inferCNV_run.R -- run inferCNV on each individual sample

  All non-malignant cell types in the sample serve as the reference. Set `RESULTS_DIR` for the
  output.

- 04_Integration_RNA_All_rna_integration.R -- integrate the RNA data by RPCA

  Merges the per-subtype objects, integrates across samples with `Integration_RPCA()`, clusters, and
  saves `RNA_integrated_sarcoma.rds`.

- 05_Integration_ATAC_All_atac_integration.R -- integrate the ATAC data by rLSI

  Reads the combined ATAC object and the joint object from step `01` as `ATAC_combine.rds` and
  `(RNA+ATAC)_combine.rds`. Transfer cell type annotation from RNA object onto the ATAC object by
  barcode. It saves unintegrated and reciprocal-LSI integrated ATAC objects.

- 06_Primary_CT_annotation_RNA_annotation_check.R -- check the annotation with cell type signatures

  Scores the signatures in `reference_data/Primary_cell_type_signatures.csv` with AUCell on
  `RNA_integrated_sarcoma.rds` and generates a signature DotPlot by cell type annotation. The scored
  object is saved back to the same file.

- 07_Primary_CT_annotation_Shannon_Entropy.R -- Shannon entropy of sample mixing per cluster

  Set `CLUSTER_COL`, `CELLTYPE_COL` and `SAMPLE_COL` at the top. It computes, for each unsupervised
  cluster, the entropy of its sample composition and plots it by cluster and by cell type.

- 08_QC_metrics.R -- cell type composition overall and by subtype

  Reads `RNA_integrated_sarcoma.rds` and uses the cell type annotation and subtype columns. It draws
  the cell type pie chart and the stacked bar plot of cell type proportions per subtype.

## 03 Malignant cell state annotation

- 01_Malignant_RPCA_Integration_BySubtype.R -- integrate and cluster malignant cells of one subtype

  Set `SUBTYPE` and `OUTPUT_DIR`, and run once per subtype. The input subtype objects need the
  malignant/non-malignant label in an annotation column to keep only the malignant cells. Clustering results are saved together with
  UMAPs.

- 02_Malignant_Subtype_Annotation.R -- assign malignant cell state names to clusters

  Set `SUBTYPE` and run once per subtype. States were assigned based on each cluster's DEGs and enriched pathways.

- 03_Malignant_DEGs_and_EnrichR.R -- malignant state DEGs, pathway enrichment and pathway heatmaps

  Set `SUBTYPE` and run Parts 1-3 once per subtype; Part 2 queries Enrichr. Parts 3-4 read each
  subtype's DEGs and Enrichr tables from `Final_results/<subtype>/DEGs/` and
  `Final_results/<subtype>/EnrichR/`, so place the Part 1-2 outputs there. Run Part 4 (combined
  heatmap) last, when all four subtypes are done.

## 04 Immune and TAM annotation

- 01_Immune_Integration_Annotation.R -- integrate and annotate the immune compartment

  Subsets myeloid and T/NK cells from `RNA_integrated_sarcoma.rds`, integrates them by RPCA and
  clusters. Assign immune cell types based on the marker DotPlot; the object is saved as
  `RNA_integrated_OnlyImmune.rds`.

- 02_TAMs_Integration_Annotation.R -- integrate TAMs and annotate the TAM subsets

  Subsets TAMs from `RNA_integrated_OnlyImmune.rds` and integrates by RPCA. Assign TAM subsets based
  on the top DEGs and signature Dotplot; the object is saved as `RNA_integrated_TAMs.rds`.

- 03_TAMs_Multiome_RNA_ATAC_Integration.R -- joint RNA + ATAC integration of TAMs

  The script integrates RNA and ATAC, builds the weighted nearest neighbor UMAP
  and saves the object back under the same name; steps `05` and `08` use it.

## 05 Differential expression and differential TF activity

- TAMs_DEG_calling.R -- differentially expressed genes of each TAM subset

  Runs `FindAllMarkers` on `Ctype.TAMs` in the TAM multiome object, in both directions. Results are
  written under `Results/DEG/`.

- motif_peak_match_pvalues.R -- match TF motifs to accessible TAM peaks

  Scans the accessible peaks of the TAM multiome object with the `human_pwms_v2` motif collection
  (hg38). It saves a binary motif-by-peak matrix and a p-value matrix under `BASE_DIR/motif/`.

- DTF_calling.R -- differential TF activity per TAM subset

  Tests chromVAR deviation z-scores of each TAM subset against the rest and keeps TFs that are also
  expressed in that subset. The z-scores are read from `ChromVAR` assay on the TAM multiome object.
  Set `OUTPUT_DIR`.

## 06 Survival Analysis

Both scripts run after steps `03` and `07`. They read bulk/microarray cohorts with clinical annotation.

- Survival_Malignant_AllSubtypes.R -- malignant cell state signatures survival analysis

  Set `SUBTYPE`, the `BULK_PATHS` and `DEG_PATHS` entries (the malignant state DEGs from step `03`)
  and `OUTPUT_DIR`, and run once per subtype. Each state signature is scored in the bulk cohort and
  tested with a Cox model and Kaplan-Meier curve using helpers in `Utilities/Supplement_function.R`.

- TAMs_Tumor_ClinicalAssociation.R -- tumor-TAM signaling signatures survival analysis

  Reads the CytoTalk tumor-to-TAM results from step `07` and writes the survival table and the L-R
  summary with clinical association.

## 07 Cell-cell interaction analysis

CellChat, CytoTalk and LIANA, three methods can run in parallel; the two summary scripts need all
three.

- 01_CellChat_Tumor_TAMs.R -- CellChat, tumor-to-TAM interactions

  Runs CellChat and saves one CellChat object per subtype. Tumor-to-TAM interactions of all subtypes
  are combined.

- 01_CellChat_TAMs_TNK.R -- CellChat on the full object, TAM-to-T/NK interactions

  Runs CellChat on all cells and extracts significant TAM-to-T/NK interactions.

- 02_CytoTalk_prepare_input_Tumor_TAMs.R -- write CytoTalk inputs for tumor-to-TAM

  Writes one expression matrix per cell type and subtype to `cytotalk/<subtype>/Subset/Input/`.

- 02_CytoTalk_prepare_input_TAMs_TNK.R -- write CytoTalk inputs for TAM-to-T/NK

  Writes one expression matrix per cell type to `cytotalk/TAMs_TNK/Subset/Input/`.

- 02_CytoTalk_run_parametric.R -- run CytoTalk for one sender-receiver pair

  Usage: `Rscript 02_CytoTalk_run_parametric.R <working_dir> <type_a> <type_b> <cutoff_a> <cutoff_b> <depth>`.
  It writes to `<working_dir>/Output/<type_a>_vs_<type_b>/`.

- 02c_CytoTalk_submit_Tumor_TAMs.sh -- launch CytoTalk for tumor types x TAM subsets

  Writes and submits one job per pair. Set `BASE_DIR`, `SCRIPT_DIR` and `RSCRIPT` (the path to
  `02_CytoTalk_run_parametric.R`).

- 02d_CytoTalk_submit_TAMs_TNK.sh -- launch CytoTalk for TAM subsets x T/NK types

  Same usage and settings as `02c`.

- 03_LIANA_Tumor_TAMs.R -- LIANA, tumor-to-TAM interactions

  Runs LIANA methods and aggregates them by rank. The filtered tumor-to-TAM interactions of all
  subtypes are saved as `Liana_AllSubtypes_processed.rds`.

- 03_LIANA_TAMs_TNK.R -- LIANA on the full object

  Runs the same LIANA methods on all cells and saves the raw result as `Sarcoma_output_Liana.rds`.
  Aggregation and filtering to TAM-to-T/NK are done in `07`.

- 04_CytoTalk_PostProcess_TAMs_TNK.R -- collect CytoTalk results for TAM-to-T/NK

  Reads the CytoTalk output of every pair, computes crosstalk scores, and generates circle and dot
  plots.

- 05_CytoTalk_PostProcess_Tumor_TAMs.R -- collect CytoTalk results for tumor-to-TAM

  Same as `04`, looping over the five subtypes.

- 06_Tumor_TAMs_Summary.R -- three-method consensus for tumor-to-TAM

  Reads the processed CellChat, LIANA and CytoTalk tables and keeps interactions reported by at
  least two of the three methods. It writes the consensus tables, a Venn diagram and dot plots.

- 07_TAMs_TNK_Summary.R -- three-method consensus for TAM-to-T/NK

  Same consensus rule as `06`.

## 08 Transcriptional regulatory network (TRN) analysis

Run in the order listed. The scripts' configuration blocks name several results folders
(`Results/TRN`, `Results/DEGs`, `Results/DTFs`, `Results/Motif_peak_match`,
`Results/Peak_open_fraction`, `Results/Key_TF_input`); set them under one results root.

- 01_generate_metacells.R -- build RNA and ATAC metacells per compartment (hdWGCNA)

  Reads the TAM multiome object and the corresponding multiome objects, and saves matched RNA and
  ATAC metacell matrices.

- 02_compute_EP_links.R -- enhancer-promoter links by regression on metacells

  Regresses each gene's metacell expression on the accessibility of nearby peaks and saves positive
  and negative links as two files.

- 03_motif_peak_scan.R -- scan accessible TAM peaks for TF motifs

  Saves the binary motif-by-peak matrix as `.rds` for `04`.

- 04_prepare_TRN.R -- assemble TF regulons for each TAM subset

  Combines the E-P links, the motif matrix, and the TAM DEG and differential TF tables from step
  `05`, which it reads under the file names set at the top of the script (`DEG_FILE`, `DTF_FILE`).
  It also needs a peaks x TAM subsets matrix of the fraction of cells with the peak open. It writes
  `TF_regulons_<subset>.tsv` and the combined TRN table.

- 04b_TRN_coverage_plots.R -- ATAC coverage plots for TF-enhancer-gene links

  Genes, enhancer peaks and plotting windows are set in the `DEFINE PLOTS` block.

- 05_key_TFs_combined_and_visualization.R -- rank key TFs and generate the networks

  Reads the combined TRN table from `04` and the DEG and differential TF tables, then writes TF
  rankings, Cytoscape tables, network plots and the summary dot plot.

# CODEX / PhenoCycler-Fusion spatial proteomics analysis

## 1 Cell segmentation

- Mesmer_Segmentation.py -- whole-cell segmentation with Mesmer

  Run once per sample inside the deepcell-tf 0.12.5 container. The input is a two-channel image
  (nuclear, then pan-membrane), and the output is the whole-cell mask. Per-cell marker signal, size
  and centroid are then exported for each sample.

## 2 Create individual CODEX object

- 1_Create_Seurat_Object.R -- build a QC-filtered Seurat object for each sample

  Set `TARGET_SAMPLE` to a sample and run once per sample. It reads the sample's marker list.
  Channel positions follow our acquisition panel.

- 2_Normalization_Visualization_BySample.R -- normalize, cluster and QC-plot each sample

  Set `SAMPLE_LIST`; one run loops over the samples. Where a patient has more than one sample, merge
  the sample objects into one per-patient object before running.

## 3 Integrate samples

- 3_RPCA_Integration_RMS.R -- integrate the RMS samples by reciprocal PCA

  Reads the processed objects from step 2 and saves the integrated object.

## 4 Annotate cells

- 4a_Annotation_Subclustering.R -- annotate cell types by iterative sub-clustering

  Work through the script section by section: each section clusters one population, labels are
  assigned from the marker DotPlots, and the object is saved before the next section.

- 4b_TAMs_Integration_Annotation.R -- re-integrate TAMs and annotate TAM subsets

  Saves the re-integrated TAM object; the TAM subset labels are then written back onto the full
  integrated object as a merged annotation column.

## 5 Distance, proximity and ligand density analysis

- 5a_Proximity_Analysis.R -- distance and proximity of target cell type pairs

  Run once per target cell type. It fits a point-process model per sample with a permutation test
  and writes per-cell distances and per-target summary files.

- 5b_Summarize_Distance_Proximity.R -- summarize proximity and distance across samples

  Run section by section after all `5a` jobs. The cell types, ligand and receptor are set in the parameter lines at the head of each section. Section 6 reads the density table
  written by `5c`.

- 5c_LR_Density_Analysis.R -- ligand signal density around receiving cells against receptor expression

  Sections 1-2 export the annotated object to `.h5ad` for `5d`; sections 3-4 collect the
  density files from `5d` and test density against receptor expression.

- 5d_Density_Calculation.py -- mean ligand signal in the tissue window around each target cell

  Run once per sample. It reads the `.h5ad`, the sample's OME-TIFF and its segmentation mask.

## 6 Cellular neighborhood analysis

- 6a_Neighborhood_Generation_Analysis.R -- cellular neighborhoods (CNs), enrichment and target gene expression by CN

  Takes the k of the nearest-neighbor graph and the number of neighborhoods as arguments, and writes
  the CN-labeled object, enrichment tables and downstream analysis plots.

## Utilities
Helper functions sourced by the scripts above.

- snMultiome/Utilities/Integration_RPCA.R -- RPCA integration wrapper
- snMultiome/Utilities/DF.R -- DoubletFinder wrapper returning singlet barcodes
- snMultiome/Utilities/scDataAnalysis_Utilities.R -- general single-cell helpers, including differential TF activity testing
- snMultiome/Utilities/Supplement_function.R -- including survival analysis helpers
- snMultiome/Utilities/SubsetCellchat_modified.R -- subset a CellChat object to chosen cell groups
- snMultiome/Utilities/liana_dotplot_2.R -- dot plot for the inferred L-R interactions
- snMultiome/Utilities/kappa_pathway_clustering.R -- kappa clustering of enriched pathway terms
- snMultiome/Utilities/EP_TRN_function.R -- TRN analysis helper
- CODEX/Utilities/CODEX_Functions.R -- CODEX analysis helper

## Software/package versions

| Name | Version | Name | Version | Name | Version |
|---|---|---|---|---|---|
| R | 4.2.3 | GenomicRanges | 1.50.2 | scales | 1.4.0 |
| Python | 3.8 | ggfortify | 0.4.17 | scCustomize | 3.3.0 |
| Cell Ranger ARC | 2.0.2 | ggplot2 | 3.5.2 | Seurat | 5.3.0 |
| scATAC-pro | 1.5.0 | ggplotify | 0.1.3 | SeuratObject | 5.1.0 |
| deepcell-tf (Mesmer) | 0.12.5 | ggpubr | 0.6.0 | sf | 1.0-12 |
| QuPath | 0.4 | ggrastr | 1.0.2 | Signac | 1.14.0 |
| Napari | 0.4.18 | ggrepel | 0.9.6 | SingleCellExperiment | 1.20.1 |
| GEOS | 3.10.3 | gridExtra | 2.3 | SpatialExperiment | 1.8.1 |
| GDAL | 3.5.0 | hdWGCNA | 0.2.19 | spatstat | 3.3-2 |
| PROJ | 9.0.0 | igraph | 2.1.4 | stringi | 1.7.12 |
| AUCell | 1.20.2 | imcRtools | 1.4.2 | stringr | 1.5.1 |
| Biobase | 2.58.0 | infercnv | 1.23.0 | SummarizedExperiment | 1.28.0 |
| BiocParallel | 1.32.6 | iTALK | 0.1.0 | survival | 3.8-3 |
| biovizBase | 1.60.0 | jsonlite | 2.0.0 | TFBSTools | 1.36.0 |
| BSgenome.Hsapiens.UCSC.hg38 | 1.4.5 | liana | 0.1.12 | tidyr | 1.3.1 |
| CellChat | 1.6.1 | limma | 3.54.2 | tidyverse | 2.0.0 |
| chromVAR | 1.20.2 | magrittr | 2.0.3 | uwot | 0.2.3 |
| chromVARmotifs | 0.2.0 | Matrix | 1.6-5 | VennDiagram | 1.7.3 |
| circlize | 0.4.16 | Matrix.utils | 0.9.8 | viridis | 0.6.5 |
| ComplexHeatmap | 2.15.4 | matrixStats | 1.5.0 | WGCNA | 1.73 |
| cowplot | 1.1.3 | motifmatchr | 1.20.0 | deepcell | 0.12.5 |
| CytoTalk | 0.99.9 | NGCHM | 0.13.0 | numpy | 2.5.3 |
| data.table | 1.17.0 | openxlsx | 4.2.9 | pandas | 3.0.6 |
| doParallel | 1.0.17 | patchwork | 1.3.0 | scanpy | 1.12.4 |
| DoubletFinder | 2.0.6 | pheatmap | 1.0.12 | scikit-image | 0.26.0 |
| dplyr | 1.1.4 | plyr | 1.8.9 | tifffile | 2025.5.21 |
| effsize | 0.8.1 | png | 0.1-8 | tqdm | 4.70.1 |
| enrichR | 3.4 | R.utils | 2.13.0 | matplotlib | 3.11.2 |
| EnsDb.Hsapiens.v86 | 2.99.0 | RColorBrewer | 1.1-3 | Pillow | 12.3.0 |
| foreach | 1.5.2 | readr | 2.1.5 |  |  |
| FSA | 0.10.1 | reshape2 | 1.4.4 |  |  |

