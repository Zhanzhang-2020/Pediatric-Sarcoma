#!/bin/bash
#SBATCH -c 4
#SBATCH --mem-per-cpu=100G
#SBATCH -t 7-0:0:0
#SBATCH -J atac_merge_peaks
#SBATCH -o atac_merge_peaks_%j.out
#SBATCH -e atac_merge_peaks_%j.err

module load singularity

# -- Configuration -----------------------------------------------------------

# ==== USER-DEFINED PATHS (must be set by user) ====
BASE_DIR="/path/to/your/project"                    # Project data root
SCATACPRO_DIR="/path/to/scATACpro/data"             # scATAC-pro per-sample output directory
SCATACPRO_SIF="/path/to/scatac-pro_1.5.0.sif"      # Singularity image for scATAC-pro (too large for repo)
OUTPUT_DIR="${BASE_DIR}/scATACpro/atac_combine_all"  # Output directory for merged results
MERGED_PEAKS="${OUTPUT_DIR}/peaks/merged_peaks.bed"  # Will be created by Step 1

# ==== REPOSITORY PATHS (relative to this script) ====
CONFIG_FILE="$(dirname "$0")/configure_user.txt"

sampleIDS=(AR10, AR11, AR12, ER11, ER15,
  EW10, EW12, EW13, EW14,
  OS12, OS13, SS1, SS3,
  ER1D, ER2D, ER4D, ER7D,
  AR1D, AR2D, AR2M1, AR3D, AR4D,
  EW6D, EW5D, EW4D, EW3D, EW2D, OS2D, OS3D)
  
clength=${#sampleIDS[@]}

# -- Step 1: Merge peaks across all samples ----------------------------------
# Build comma-separated list of filtered peak BED files
PEAK_FILES=""
for (( i=0; i<${clength}; i++ )); do
    if [ $i -gt 0 ]; then
        PEAK_FILES="${PEAK_FILES},"
    fi
    PEAK_FILES="${PEAK_FILES}${SCATACPRO_DIR}/${sampleIDS[$i]}/output/peaks/MACS2/${sampleIDS[$i]}_features_BlacklistRemoved_filtered.bed"
done

echo "Step 1: Merging peaks from ${clength} samples..."
singularity exec --bind /mnt \
    -H ${SCATACPRO_DIR} \
    --cleanenv ${SCATACPRO_SIF} \
    scATAC-pro -s mergePeaks \
    -i ${PEAK_FILES},200,0.01 \
    -c ${CONFIG_FILE} \
    -o ${OUTPUT_DIR}

# -- Step 2: Reconstruct matrices per sample using merged peaks --------------
echo "Step 2: Reconstructing matrices..."
for (( i=0; i<${clength}; i++ )); do
    echo "  Reconstructing matrix for ${sampleIDS[$i]}..."
    singularity exec --bind /mnt \
        -H ${SCATACPRO_DIR}/${sampleIDS[$i]} \
        --cleanenv ${SCATACPRO_SIF} \
        scATAC-pro -s reConstMtx \
        -i ${MERGED_PEAKS},${SCATACPRO_DIR}/${sampleIDS[$i]}/output/summary/${sampleIDS[$i]}.fragments.tsv.gz,${SCATACPRO_DIR}/${sampleIDS[$i]}/output/filtered_matrix/MACS2/FILTER/barcodes_doubletsRemoved.txt \
        -c ${CONFIG_FILE} \
        -o ${SCATACPRO_DIR}/${sampleIDS[$i]}
done

# -- Step 3: Integrate matrices across samples -------------------------------
echo "Step 3: Integrating matrices..."
MTX_FILES=""
for (( i=0; i<${clength}; i++ )); do
    if [ $i -gt 0 ]; then
        MTX_FILES="${MTX_FILES},"
    fi
    MTX_FILES="${MTX_FILES}${SCATACPRO_DIR}/${sampleIDS[$i]}/output/filtered_matrix/MACS2/FILTER/reConstruct_matrix/matrix.mtx"
done

singularity exec --bind /mnt \
    -H ${SCATACPRO_DIR} \
    --cleanenv ${SCATACPRO_SIF} \
    scATAC-pro -s integrate_mtx \
    -i ${MTX_FILES} \
    -c ${CONFIG_FILE} \
    -o ${OUTPUT_DIR}

echo "Peak merging and matrix integration complete."
