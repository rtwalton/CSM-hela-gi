"""
Convenience entry point: edgeR DGE for the 13 gold-standard synthetic-lethal DKO controls only.

Superseded on the PS-dual-guide-only branch by 01_Perturbseq_DGE_edger_parallel.py, which applies the
dual-guide filter to every target AND to the pooled intergenic controls (the original version of this
script filtered the DKO cells only). This wrapper just runs that script with --targets set to the gold
standards; any extra arguments are passed through (e.g. --sequential, --overwrite).

    /mnt/disks/ops1/sc_env_edger/bin/python3 analysis/02_PS/01B_Perturbseq_DGE_edger_both_guide_only.py
"""
import importlib.util
import os
import sys

GOLD_STANDARD_DKOS = sorted([
    'CNOT8_CNOT7',
    'PITPNA_PITPNB',
    'TIAL1_TIA1',
    'SAR1A_SAR1B',
    'PTP4A1_PTP4A2',
    'GSK3B_GSK3A',
    'CSNK2A1_CSNK2A2',
    'CSNK1D_CSNK1E',
    'MAPK3_MAPK1',
    'ARFGEF1_ARFGEF2',
    'HDAC1_HDAC2',
    'ASF1A_ASF1B',
    'SLC25A28_SLC25A37',
])

if __name__ == '__main__':
    runner_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '01_Perturbseq_DGE_edger_parallel.py')
    spec = importlib.util.spec_from_file_location('perturbseq_dge_runner', runner_path)
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    sys.argv = [runner_path, '--targets', *GOLD_STANDARD_DKOS, *sys.argv[1:]]
    runner.main()
