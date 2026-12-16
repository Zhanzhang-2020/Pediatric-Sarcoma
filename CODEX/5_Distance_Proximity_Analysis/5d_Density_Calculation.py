import scanpy as sc
import pandas as pd
import numpy as np
import os
import sys
from tqdm import tqdm
from skimage import io

BASE_DIR = "/path/to/your/"

H5AD_FILE = os.path.join(BASE_DIR, "SeuratObj", "RMS_RPCA_Integrated_SUB.h5ad")

# CODEX image and segmentation directories
CODEX_IMG_PATTERN = os.path.join(BASE_DIR, "RawData", "CODEX",
                                 "{sample}.ome.tif")
SEG_MASK_PATTERN  = os.path.join(BASE_DIR, "RawData", "CODEX_Segmentation",
                                 "{sample}_Segmentation",
                                 "segmentation_cell.tif")

OUTPUT_DIR = os.path.join(BASE_DIR, "Results", "Density_calculation")

# Ligand channel index in the CODEX image (0-indexed)
CHANNEL      = 16
LIGAND_NAME  = "SPP1"

# Target cell type
CELL_TYPE    = "CD8+T"

# Annotation column in h5ad obs
ANNOTATION_COL = "New_Annotation_merged"

# Sample column in h5ad obs
SAMPLE_COL = "Sample_2"

# Distance thresholds in pixels (1 pixel = 0.5 microns)
DISTANCES = [60]

def circular_window_mean(signal, cell_mask, cell_id, cx, cy, radius):
    x0 = max(int(np.floor(cx - radius)), 0)
    x1 = min(int(np.ceil(cx + radius)) + 1, signal.shape[0])
    y0 = max(int(np.floor(cy - radius)), 0)
    y1 = min(int(np.ceil(cy + radius)) + 1, signal.shape[1])

    dx = np.arange(x0, x1)[:, None] - cx
    dy = np.arange(y0, y1)[None, :] - cy
    in_circle = dx * dx + dy * dy <= radius * radius

    window_signal = signal[x0:x1, y0:y1]
    window_mask   = cell_mask[x0:x1, y0:y1]
    return np.mean(window_signal[in_circle & (window_mask != cell_id)])

# ==============================================================================
# Main
# ==============================================================================

def main():
    sample = sys.argv[1]

    # Load h5ad
    adata = sc.read_h5ad(H5AD_FILE)
    adata_sample = adata[adata.obs[SAMPLE_COL] == sample]

    # Load CODEX image and segmentation mask
    codex_img = io.imread(CODEX_IMG_PATTERN.format(sample=sample))
    cell_mask = io.imread(SEG_MASK_PATTERN.format(sample=sample))

    # Filter to target cell type
    adata_ct = adata_sample[adata_sample.obs[ANNOTATION_COL] == CELL_TYPE]
    if len(adata_ct) == 0:
        return


    # Collect results
    results = []

    for dist in DISTANCES:
        cell_ids = [int(i) for i in adata_ct.obs["CellID"].values]

        for cell_id in tqdm(cell_ids, desc="  dist={}".format(dist)):
            mask_coords = np.where(cell_mask == cell_id)
            if len(mask_coords[0]) == 0:
                continue

            cx = mask_coords[0].mean()
            cy = mask_coords[1].mean()

            if (cx < dist or cy < dist or
                    cx > codex_img.shape[1] - dist or
                    cy > codex_img.shape[2] - dist):
                continue

            # Mean signal in neighborhood (excluding the cell itself)
            mean_density = circular_window_mean(codex_img[CHANNEL], cell_mask,
                                                cell_id, cx, cy, dist)

            results.append({
                "Cell_ID":  cell_id,
                "sample_2": sample,
                "roi":      0,
                "density":  mean_density,
                "celltype": CELL_TYPE,
                "dist":     dist / 2  # Convert pixels to microns
            })

    # Save results
    df = pd.DataFrame(results)
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    out_file = os.path.join(OUTPUT_DIR,
                            "{}_density_{}_{}.csv".format(sample, LIGAND_NAME, CELL_TYPE))
    df.to_csv(out_file, index=False)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python 5d_Density_Calculation.py <sample_name>")
        sys.exit(1)
    main()
