#!/usr/bin/env python
# coding: utf-8
import os
import math
import argparse
import numpy as np
import tifffile
from skimage import io
from matplotlib import pyplot as plt
from PIL import Image
from deepcell.applications import Mesmer
from deepcell.utils.plot_utils import make_outline_overlay, create_rgb_image

# ==============================================================================
# Configuration
# ==============================================================================

# Parse command-line arguments
parser = argparse.ArgumentParser(description="Mesmer cell segmentation for CODEX images")
parser.add_argument("--target", type=str, default="AR2M1_Region2",
                    help="Sample identifier / base name of the input OME-TIFF")
parser.add_argument("--input-dir", type=str, default=".",
                    help="Directory containing the input OME-TIFF")
parser.add_argument("--ndivides", type=int, default=1,
                    help="Number of divisions per axis for tiling (1 = no tiling)")
parser.add_argument("--maxima-threshold", type=float, default=0.3,
                    help="Mesmer postprocessing maxima threshold")
parser.add_argument("--interior-threshold", type=float, default=0.3,
                    help="Mesmer postprocessing interior threshold")
args = parser.parse_args()

INPUT_DIR           = args.input_dir
TARGET_FILE         = args.target
NDIVIDES            = args.ndivides
MAXIMA_THRESHOLD    = args.maxima_threshold
INTERIOR_THRESHOLD  = args.interior_threshold

# Derived paths
IN_OME_TIFF = os.path.join(INPUT_DIR, TARGET_FILE + "_nuclear_panmembrane_DAPI_CD45_VIM_NaK.tif")
TARGET_FILE_NAME = f"{TARGET_FILE}_M{MAXIMA_THRESHOLD}_I{INTERIOR_THRESHOLD}"
OUT_DIR = os.path.join(INPUT_DIR, TARGET_FILE_NAME)

os.makedirs(OUT_DIR, exist_ok=True)

# ==============================================================================
# 1. Read and Tile Input Image
# ==============================================================================

im = tifffile.imread(IN_OME_TIFF)

M = im.shape[1] // NDIVIDES
N = im.shape[2] // NDIVIDES
tiles = [
    im[:, x:x + M, y:y + N]
    for x in range(0, im.shape[1], M)
    for y in range(0, im.shape[2], N)
]

# Save each tile as a separate TIFF
for num, tile in enumerate(tiles, start=1):
    suffix = f"{num}_nuclear_panmembrane.qptiff"
    tifffile.imwrite(os.path.join(OUT_DIR, suffix), tile)

# ==============================================================================
# 2. Mesmer Segmentation Function
# ==============================================================================

def run_mesmer(input_dir, filein, tilenum):
    """Run Mesmer whole-cell segmentation on a single tiled image.

    Args:
        input_dir: Base directory for input/output.
        filein:    Path to the tiled image file.
        tilenum:   Tile index number for naming output files.
    """
    out_file = os.path.join(OUT_DIR, f"{tilenum}_segmentation_nuclear_dil.tif")

    # Initialize Mesmer model
    app = Mesmer()

    # Load and reshape tile for Mesmer input (batch, height, width, channels)
    tile_im = io.imread(filein)
    X_train = np.transpose(tile_im, (1, 2, 0))
    X_train = X_train.reshape(1, X_train.shape[0], X_train.shape[1], X_train.shape[2])

    # Create RGB overlay for visualization
    rgb_images = create_rgb_image(X_train, channel_colors=['green', 'blue'])

    # Run whole-cell segmentation
    segmentation_predictions = app.predict(
        X_train,
        image_mpp=0.5,
        compartment='both',
        postprocess_kwargs_whole_cell={
            'interior_threshold': INTERIOR_THRESHOLD,
            'maxima_threshold': MAXIMA_THRESHOLD,
        }
    )

    # Save segmentation mask as TIFF
    Image.fromarray(segmentation_predictions[0, :, :, 0]).save(out_file)

    # Generate and save overlay visualization
    overlay_data = make_outline_overlay(rgb_data=rgb_images, predictions=segmentation_predictions)
    fig, ax = plt.subplots(1, 2, figsize=(15, 15))
    ax[0].imshow(rgb_images[0, ...])
    ax[1].imshow(overlay_data[0, ...])
    ax[0].set_title('Raw data')
    ax[1].set_title('Segmentation Overlay')
    fig.savefig(
        os.path.join(OUT_DIR, f"{tilenum}_segmentation_nuclear_dilated_overlay.tif"),
        dpi=600
    )
    plt.close(fig)

    # Save segmentation predictions as numpy array
    with open(os.path.join(OUT_DIR, f"{tilenum}_segmentation_predictions_dilated_nuclear.npy"), "wb") as outnp:
        np.save(outnp, segmentation_predictions)

# ==============================================================================
# 3. Run Segmentation on All Tiles
# ==============================================================================

numimages = int(math.pow(NDIVIDES, 2))
for j in range(1, numimages + 1):
    suffix = f"{j}_nuclear_panmembrane.qptiff"
    imagetilepath = os.path.join(OUT_DIR, suffix)
    run_mesmer(INPUT_DIR, imagetilepath, j)

# ==============================================================================
# 4. Merge Tiled Segmentation Masks (Numpy Arrays)
# ==============================================================================

extension = '_segmentation_predictions_dilated_nuclear.npy'
imagetilearray = []
rowimagearray = []
curind = 0
for k in range(1, numimages + 1):
    mask = np.load(os.path.join(OUT_DIR, str(k) + extension))
    maximum = mask.max()
    # Re-index cell labels to avoid collisions across tiles
    with np.nditer(mask, op_flags=['readwrite']) as it:
        for x in it:
            if x > 0:
                x[...] = x + curind
    imagetilearray.append(mask)
    curind = curind + maximum

ind = 0
for l in range(NDIVIDES):
    x = ind
    y = ind + NDIVIDES
    newrow = np.concatenate(imagetilearray[x:y], axis=2)
    ind = ind + NDIVIDES
    rowimagearray.append(newrow)

merged_mask = np.concatenate(rowimagearray, axis=1)
with open(os.path.join(OUT_DIR, "segmentation_predictions.npy"), "wb") as outnp:
    np.save(outnp, merged_mask)

# ==============================================================================
# 5. Merge Tiled Segmentation Masks (TIFF)
# ==============================================================================

extension = '_segmentation_nuclear_dil.tif'
imagetilearray = []
rowimagearray = []
curind = 0
for k in range(1, numimages + 1):
    tile_im = tifffile.imread(os.path.join(OUT_DIR, str(k) + extension))
    maximum = tile_im.max()
    # Re-index cell labels to avoid collisions across tiles
    with np.nditer(tile_im, op_flags=['readwrite']) as it:
        for x in it:
            if x > 0:
                x[...] = x + curind
    imagetilearray.append(tile_im)
    curind = curind + maximum

ind = 0
for l in range(NDIVIDES):
    x = ind
    y = ind + NDIVIDES
    newrow = np.concatenate(imagetilearray[x:y], axis=1)
    ind = ind + NDIVIDES
    rowimagearray.append(newrow)

merged_mask = np.concatenate(rowimagearray, axis=0)
tifffile.imwrite(os.path.join(OUT_DIR, "segmentation_cell.tif"), merged_mask)

