#!/usr/bin/env bash
# Run LongOmicsTraj topology agreement and the network calibration on one or more window sources.
# Same settings as the main windows: the 1,929 genes of dlpfc_out/lot, hybrid threshold k = 0.25,
# 1,000 permutations, centring none / median / relative; network test on whole windows.
# Usage (from this folder): bash windows/run_window_sources.sh NAME=labels.csv [NAME=labels.csv ...]
# labels.csv columns: barcode, section, label (L1 = upper, L5 = deep, WM = white matter).
set -euo pipefail
for pair in "$@"; do
  name=${pair%%=*}; csv=${pair#*=}; out=dlpfc_out/lot_$name
  LOT_OUT=$out WINDOW_SOURCE=$csv GENES_FROM=dlpfc_out/lot/lot_expression.csv MIN_SPOTS=1 python3 dlpfc/lot_prepare.py > /dev/null
  for c in none median relative; do
    LOT_DIR=$PWD/$out CENTER=$c SETTINGS=hybrid NPERM=1000 Rscript dlpfc/lot_threshold_fast.R > $out/fast_$c.log 2>&1
  done
  python3 windows/labels_to_npz.py "$csv" dlpfc_out/results_$name ${name}_
  python3 dlpfc/step34_networks_calibration.py dlpfc_out/results_$name ${name}_ > dlpfc_out/results_$name/step34_log.txt 2>&1
  python3 dlpfc/step5_permutation.py dlpfc_out/results_$name ${name}_ > dlpfc_out/results_$name/step5_log.txt 2>&1
  echo "$name done"
done
