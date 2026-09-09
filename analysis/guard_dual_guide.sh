#!/usr/bin/env bash
# Proves the dual-guide re-run never touched the master checkout's outputs.
#   guard_dual_guide.sh snapshot   -> before the run
#   guard_dual_guide.sh verify     -> after the run (exit 1 on any violation)
set -euo pipefail

M=/mnt/disks/ops1/CSM-hela-gi
W="$(git rev-parse --show-toplevel)"
PROTECTED=("$M/datasets" "$M/figures" /mnt/disks/ops1/hela-gi/PerturbSeq /mnt/disks/ops1/hela-gi/datasets)
REGENERATED=(
    datasets/PS
    datasets/merged_OPS_PerturbSeq_Viability.h5ad
    datasets/merged_OPS_PerturbSeq_Viability_by_construct.h5ad
    datasets/combined_dimensionality_reduction.h5ad
    datasets/combined_dimensionality_reduction_by_construct.h5ad
    datasets/genetic_interaction_quantification.csv
    datasets/genetic_interaction_quantification_per_construct.csv
    datasets/genetic_interaction_quantification_intergenic_null_FOR_COMPARISON.csv
    datasets/genetic_interaction_quantification_no_viability_null_FOR_COMPARISON.csv
    datasets/misc/viability_prediction_simulation.csv
    figures/DGE_volcano figures/DGE_combo figures/DGE_misc figures/DGE_guide_call_comparison
    figures/PS_single_cell_distributions figures/sc_embedding figures/viability_prediction
    figures/GI_quantification figures/GI_quantification_combo
    figures/GI_quantification_no_viability_interaction figures/GI_quantification_no_viability_interaction_combo
    figures/cosine_heatmap figures/PHATE_combo figures/summary_figures
)
mkdir -p "$W/logs"

snap() {
    find "${PROTECTED[@]}" -type f -printf '%p\t%s\t%T@\n' 2>/dev/null | sort > "$1"
    git -C "$M" status --porcelain > "$2"
}

case "${1:-}" in
snapshot)
    snap "$W/logs/snapshot.pre.tsv" "$W/logs/gitstatus.pre.txt"
    echo "snapshot: $(wc -l < "$W/logs/snapshot.pre.tsv") protected files recorded"
    ;;
verify)
    snap "$W/logs/snapshot.post.tsv" "$W/logs/gitstatus.post.txt"
    fail=0
    if ! diff "$W/logs/snapshot.pre.tsv" "$W/logs/snapshot.post.tsv" > "$W/logs/snapshot.diff"; then
        echo "FAIL: protected files changed (see logs/snapshot.diff):"; head -50 "$W/logs/snapshot.diff"; fail=1
    fi
    if ! diff "$W/logs/gitstatus.pre.txt" "$W/logs/gitstatus.post.txt"; then
        echo "FAIL: master checkout git status changed"; fail=1
    fi
    if [ -e "$W/PerturbSeq" ]; then
        echo "FAIL: $W/PerturbSeq exists (stale old-repo relative path would write through)"; fail=1
    fi
    while IFS= read -r link; do
        target="$(readlink -f "$link")"
        case "$target" in
            "$M/datasets"/*|"$M/figures/OPS_dotplot"|"$M/figures/OPS_dotplot"/*) ;;
            *) echo "FAIL: symlink $link -> $target is not an allowed input"; fail=1 ;;
        esac
    done < <(find "$W" -type l -not -path "$W/.git/*")
    for p in "${REGENERATED[@]}"; do
        resolved="$(realpath -m "$W/$p")"
        case "$resolved" in
            "$W"/*) ;;
            *) echo "FAIL: regenerated path $p resolves outside the worktree: $resolved"; fail=1 ;;
        esac
    done
    if [ "$fail" -eq 0 ]; then
        echo "VERIFY OK: no protected file changed; every symlink is an input; every output resolves inside $W"
    fi
    exit "$fail"
    ;;
*)
    echo "usage: $0 snapshot|verify" >&2
    exit 2
    ;;
esac
