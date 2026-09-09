#!/usr/bin/env bash
# Re-run the Perturb-seq downstream pipeline on dual-guide cells only, inside this worktree.
#   analysis/run_dual_guide_pipeline.sh            full run (~4-6 h)
#   analysis/run_dual_guide_pipeline.sh --smoke    13 gold-standard DKOs + their singles + controls;
#                                                  stages 0-3 (only the 04 comparison notebook in stage 3)
#   analysis/run_dual_guide_pipeline.sh --from N   resume the full run at stage N
#   analysis/run_dual_guide_pipeline.sh --force    re-run every notebook even if already marked done
set -euo pipefail

W="$(git rev-parse --show-toplevel)"
cd "$W"
mkdir -p logs datasets/PS datasets/misc
# plt.savefig does not create directories; these exist in the master checkout but not in a fresh worktree
mkdir -p figures/{DGE_volcano,DGE_combo,DGE_misc,DGE_guide_call_comparison,PS_single_cell_distributions,sc_embedding,viability_prediction,GI_quantification,GI_quantification_combo,GI_quantification_no_viability_interaction,GI_quantification_no_viability_interaction_combo,cosine_heatmap,PHATE_combo,summary_figures}

SC4=/mnt/disks/ops1/sc_env4/bin/python3
EDGER=/mnt/disks/ops1/sc_env_edger/bin/python3
CSM=/home/rwalton/miniconda3/envs/CSM/bin/python
NB="$SC4 -m jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1"

SMOKE=0
FROM=0
FORCE=0
while [ $# -gt 0 ]; do
    case "$1" in
        --smoke) SMOKE=1 ;;
        --from) FROM="$2"; shift ;;
        --force) FORCE=1 ;;
        *) echo "unknown arg $1" >&2; exit 2 ;;
    esac
    shift
done

stage() { [ "$1" -ge "$FROM" ]; }
banner() { echo; echo "==== $(date '+%F %T')  $*"; }

# run_nb skips a notebook if it already finished cleanly on a previous run of this
# script (logs/<tag>.ok present) — re-executing every notebook on every --from resume
# is wasteful once the expensive stages (aggregation, edgeR DGE) are long done.
# --force ignores the sentinel and re-runs everything.
run_nb() {
    local nb="$1"
    local tag ok_marker
    tag="$(basename "${nb%.ipynb}")"
    ok_marker="logs/$tag.ok"
    if [ "$FORCE" -ne 1 ] && [ -f "$ok_marker" ]; then
        banner "notebook $nb (skipped, already OK — rm $ok_marker or pass --force to re-run)"
        return 0
    fi
    banner "notebook $nb"
    rm -f "$ok_marker"
    $NB "$nb" > "logs/$tag.log" 2>&1
    $SC4 - "$nb" <<'EOF'
import json, sys
nb = json.load(open(sys.argv[1]))
errors = [(i, o) for i, c in enumerate(nb['cells']) if c['cell_type'] == 'code'
          for o in c.get('outputs', []) if o.get('output_type') == 'error']
for i, o in errors:
    print(f'cell {i}: {o.get("ename")}: {o.get("evalue")}')
sys.exit(1 if errors else 0)
EOF
    touch "$ok_marker"
}

GOLD=(ARFGEF1_ARFGEF2 ASF1A_ASF1B CNOT8_CNOT7 CSNK1D_CSNK1E CSNK2A1_CSNK2A2 GSK3B_GSK3A HDAC1_HDAC2
      MAPK3_MAPK1 PITPNA_PITPNB PTP4A1_PTP4A2 SAR1A_SAR1B SLC25A28_SLC25A37 TIAL1_TIA1)

DGE_ARGS=(--workers 8)
if [ "$SMOKE" -eq 1 ]; then
    {
        for g in "${GOLD[@]}"; do echo "$g"; echo "${g%_*}"; echo "${g#*_}"; done
    } | sort -u > logs/smoke_perturbations.txt
    {
        cat logs/smoke_perturbations.txt
        ls /mnt/disks/ops1/hela-gi/PerturbSeq/per_perturbation/cells/ | grep INTERGENIC_CONTROL | sed 's/^target\.//; s/\.h5ad$//'
    } > logs/smoke_targets.txt
    export PS_TARGETS_FILE="$W/logs/smoke_targets.txt"
    DGE_ARGS+=(--targets-file logs/smoke_perturbations.txt)
    echo "SMOKE MODE: $(wc -l < logs/smoke_perturbations.txt) perturbations + intergenic controls"
fi

if stage 0; then
    banner "stage 0: guard snapshot"
    analysis/guard_dual_guide.sh snapshot
fi

if stage 1; then
    banner "stage 1: aggregate by construct / gene (median of z-scores, dual-guide cells)"
    run_nb analysis/00_PS_preprocessing/05_perturbseq_aggregate_by_perturbation.ipynb
fi

if stage 2; then
    banner "stage 2: edgeR DGE"
    $EDGER analysis/02_PS/01_Perturbseq_DGE_edger_parallel.py "${DGE_ARGS[@]}" 2>&1 | tee logs/01_Perturbseq_DGE_edger_parallel.log
fi

if stage 3; then
    banner "stage 3: 02_PS notebooks"
    if [ "$SMOKE" -eq 1 ]; then
        run_nb analysis/02_PS/04_DGE_guide_call_comparison.ipynb
        banner "smoke run complete; verifying"
        analysis/guard_dual_guide.sh verify
        exit 0
    fi
    run_nb analysis/02_PS/02_Perturbseq_DGE_comparison.ipynb
    # 03_perturbseq_single_cell_visualization_and_GSEA.ipynb is exploratory/interactive
    # (hardcoded gene-name contrasts picked ad hoc in earlier sessions, e.g. BYSL vs
    # MPHOSPH10, that don't match whatever `targets` list is set at the top of the
    # notebook) and is not meant to run unattended end-to-end; skipped here by design.
    run_nb analysis/02_PS/03B_perturbseq_single_cell_visualization_and_GSEA_GI.ipynb
    run_nb analysis/02_PS/04_DGE_guide_call_comparison.ipynb
fi

if stage 4; then
    banner "stage 4: integration, dimensionality reduction, viability prediction"
    run_nb analysis/03_integrated_OPS_PS/01_OPS_perturbseq_viability_integration.ipynb
    run_nb analysis/03_integrated_OPS_PS/02_dimensionality_reduction.ipynb
    run_nb analysis/03_integrated_OPS_PS/03_predict_viability_from_high_content.ipynb
fi

if stage 5; then
    banner "stage 5: genetic interaction quantification"
    run_nb analysis/03_integrated_OPS_PS/04_genetic_interaction_quantification.ipynb
    cp datasets/genetic_interaction_quantification.csv datasets/genetic_interaction_quantification_intergenic_null_FOR_COMPARISON.csv
    run_nb analysis/03_integrated_OPS_PS/04_genetic_interaction_quantification_no_viability_interaction_null.ipynb
    run_nb analysis/03_integrated_OPS_PS/04B_genetic_interaction_quantification_per_construct.ipynb
    run_nb analysis/03_integrated_OPS_PS/04C_construct_target_reproducibility.ipynb
    run_nb analysis/03_integrated_OPS_PS/04D_inter_construct_cosine_similarity.ipynb
    run_nb analysis/03_integrated_OPS_PS/04E_compare_GI_null_models.ipynb
fi

if stage 6; then
    banner "stage 6: cosine clustermaps and PHATE plots"
    run_nb analysis/03_integrated_OPS_PS/05_genetic_interaction_cosine_similarity_clustermap.ipynb
    run_nb analysis/03_integrated_OPS_PS/06_PHATE_plots.ipynb
fi

if stage 7; then
    banner "stage 7: summary figures"
    $CSM analysis/assemble_summary_figures.py 2>&1 | tee logs/assemble_summary_figures.log
fi

if stage 8; then
    banner "stage 8: verify nothing in the master checkout changed"
    analysis/guard_dual_guide.sh verify
fi

banner "pipeline complete"
