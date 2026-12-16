#!/bin/bash
# ==============================================================================
# Configuration
# ==============================================================================

BASE_DIR="/path/to/your/"
SCRIPT_DIR="/path/to/your/Scripts"

CYTOTALK_BASE="${BASE_DIR}/snMultiome/Results/L_R_Interaction/cytotalk"
RSCRIPT="${SCRIPT_DIR}/08_CellCellInteraction/02b_CytoTalk_run_parametric.R"

SUBTYPES=(ARMS ERMS Ewing OS SS)
TAM_TYPES=(C1QC_TAMs SPP1_TAMs CCL4_TAMs FCN1_TAMs MKI67_TAMs IFIT1_TAMs FGFR1_TAMs)

# CytoTalk parameters
CUTOFF_A=0.1
CUTOFF_B=0.1
DEPTH=5

# SLURM resources
SLURM_CORES=8
SLURM_TIME="99:00:00"
SLURM_MEM="100G"

# ==============================================================================
# Submit jobs per subtype
# ==============================================================================

for subtype in "${SUBTYPES[@]}"; do
    echo "=== Subtype: ${subtype} ==="

    CYTOTALK_DIR="${CYTOTALK_BASE}/${subtype}"
    WORKING_DIR="${CYTOTALK_DIR}/Subset"
    JOB_DIR="${CYTOTALK_DIR}/jobs"
    mkdir -p "${JOB_DIR}"

    TUMOR_TYPE="${subtype}_tumor"

    for tam_type in "${TAM_TYPES[@]}"; do
        PAIR="${TUMOR_TYPE}_vs_${tam_type}"
        echo "  Submitting: ${PAIR}"

        JOB_FILE="${JOB_DIR}/rct5.${PAIR}.sh"
        LOG_FILE="${JOB_DIR}/rct5.${PAIR}.log"

        cat > "${JOB_FILE}" <<EOF
#!/bin/bash
echo "Running CytoTalk for ${PAIR}"
module load R/4.3.3
module load python3
Rscript ${RSCRIPT} ${WORKING_DIR} ${TUMOR_TYPE} ${tam_type} ${CUTOFF_A} ${CUTOFF_B} ${DEPTH}
echo "Done"
EOF

        rm -f "${LOG_FILE}"
        sbatch -c ${SLURM_CORES} -t ${SLURM_TIME} --mem=${SLURM_MEM} \
            --output="${LOG_FILE}" "${JOB_FILE}"
    done
done

echo "All Tumor -> TAMs CytoTalk jobs submitted."
