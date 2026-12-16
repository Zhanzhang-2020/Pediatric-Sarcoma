#!/bin/bash
# ==============================================================================
# Configuration
# ==============================================================================

BASE_DIR="/path/to/your/"
SCRIPT_DIR="/path/to/your/Scripts"

CYTOTALK_DIR="${BASE_DIR}/snMultiome/Results/L_R_Interaction/cytotalk/TAMs_TNK/Subset"
RSCRIPT="${SCRIPT_DIR}/08_CellCellInteraction/02b_CytoTalk_run_parametric.R"

JOB_DIR="${BASE_DIR}/snMultiome/Results/L_R_Interaction/cytotalk/TAMs_TNK/jobs"
mkdir -p "${JOB_DIR}"

TAM_TYPES=(C1QC_TAMs CCL4_TAMs FCN1_TAMs FGFR1_TAMs IFIT1_TAMs MKI67_TAMs SPP1_TAMs)
TNK_TYPES=(CD4_T CD8_T NK_cells)

# CytoTalk parameters
CUTOFF_A=0.1
CUTOFF_B=0.1
DEPTH=5

# SLURM resources
SLURM_CORES=8
SLURM_TIME="72:00:00"
SLURM_MEM="100G"

# ==============================================================================
# Submit jobs for all TAM x T/NK pairs
# ==============================================================================

for tam_type in "${TAM_TYPES[@]}"; do
    for tnk_type in "${TNK_TYPES[@]}"; do
        PAIR="${tam_type}_vs_${tnk_type}"
        echo "Submitting: ${PAIR}"

        JOB_FILE="${JOB_DIR}/rct5.${PAIR}.sh"
        LOG_FILE="${JOB_DIR}/rct5.${PAIR}.log"

        cat > "${JOB_FILE}" <<EOF
#!/bin/bash
echo "Running CytoTalk for ${PAIR}"
module load R/4.2.3
module load Python/3.10.4-GCCcore-11.3.0
Rscript ${RSCRIPT} ${CYTOTALK_DIR} ${tam_type} ${tnk_type} ${CUTOFF_A} ${CUTOFF_B} ${DEPTH}
echo "Done"
EOF

        rm -f "${LOG_FILE}"
        sbatch -c ${SLURM_CORES} -t ${SLURM_TIME} --mem=${SLURM_MEM} \
            --output="${LOG_FILE}" "${JOB_FILE}"
    done
done

echo "All TAMs -> T/NK CytoTalk jobs submitted."
