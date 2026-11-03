# Spatial LongOmicsTraj: analysis code

Analysis code for the manuscript *Calibrated cross-sample comparison of spatial gene programmes: depth trajectories and cell-type networks with LongOmicsTraj* (in preparation).

The method itself is in the R package [LongOmicsTraj](https://github.com/nzkermani/LongOmicsTraj). The spatial options used here are `center = "median"` and `center = "relative"` in `lot_compute_deltas()`, plus the vignette *Spatial depth windows as ordered visits*. They were added in [pull request #3](https://github.com/nzkermani/LongOmicsTraj/pull/3), now merged into main.

LongOmicsTraj preprint: Zounemat-Kermani N, *et al.* Topology-based query framework for longitudinal omics trajectories. *bioRxiv* (2026). [doi:10.64898/2026.08.18.745427](https://www.biorxiv.org/content/10.64898/2026.08.18.745427v1)

## What the analyses show

| Part | Data | Main result |
|---|---|---|
| Depth (GASTON restarts) | 12 DLPFC Visium sections, 3 donors | Choosing the restart by agreement across 30 runs, not lowest loss, restores the depth map (median ρ 0.56 → 0.95). It is never worse within any donor. |
| Depth topologies (LongOmicsTraj) | Same | Relative centring raises the share of genes with the same depth topology in all donors from 19% to 46% (κ 0.43, z = 6.0). The result is robust across MAD-based thresholds. |
| Network calibration | Same | Window networks separate sections from different donors (exact p = 0.0002), not adjacent sections. |
| Disease application | Vannan et al. Xenium, 6 healthy and 8 fibrosis donors | Cell-type networks differ from healthy in 5 cell types after BH correction. POSTN–COL3A1 and POSTN–COL1A1 edges pass donor-level FDR. |
| Comparator | Both datasets | Pooled-cell DGCA calls up to 14% of gene pairs differential between two groups of healthy donors. |
| Simulation | Known rewiring and known topologies | Donor-level network tests are calibrated. Pooled-cell tests call false edges in most null replicates. Median centring fails when most genes shift one way; relative centring does not. |

## Repository layout

```
dlpfc/        cortex depth, LongOmicsTraj and network calibration
  legacy/     first-pass scripts superseded by the official-GASTON pipeline (kept for the record)
fibrosis/     Vannan et al. Xenium: counts, label transfer, cell-type networks, sub-states, POSTN edges
dgca/         DGCA comparison on the same genes, spots and cells
simulation/   network (known rewiring) and centring simulations; DGCA equivalence check
results/      small result tables behind every number in the manuscript (CSV/JSON)
figures/      manuscript figures (PNG)
```

Run every command from this folder (`manuscript_2026/`). Inputs are read from `data/` and outputs are written to `dlpfc_out/`, `dgca_out/` and `data/fibrosis/…`. All three are git-ignored.

## Data

| Dataset | Source | Place in |
|---|---|---|
| DLPFC Visium (Maynard et al. 2021) | Zenodo record 22685654 (CC BY 4.0), files `<section>_filtered_feature_bc_matrix.h5ad` | `data/dlpfc/` |
| Pulmonary fibrosis Xenium (Vannan et al. 2025) | GEO GSE250346: per-sample `transcripts.csv.gz` and `GSE250346_HE_annotations.tar.gz` | `data/fibrosis/` (annotations unpacked to `data/fibrosis/he/`) |
| HLCA-derived reference (label transfer only) | Zenodo record 11210015 | `data/hlca/` |

## Software

Python 3.13: numpy 2.5, scipy 1.18, pandas 3.0, scikit-learn 1.9, statsmodels 0.15, matplotlib 3.11, anndata 0.13, torch 2.14 (CPU), glmpca, celltypist 1.7. GASTON: official repository `raphael-group/GASTON` at commit 79577c4, installed so that `import gaston` works.

R 4.6.1: LongOmicsTraj 0.99.0 from the `spatial-visit-centring` branch, DGCA 1.0.3 (GitHub `andymckenzie/DGCA`), matrixStats 1.5.0, S4Vectors 0.50.

## Reproducing the manuscript

### 1. Cortex depth (Results 1; Figures 1–3; Table S1)

```bash
python dlpfc/step12_gaston_official.py 30 151507 151508 151509 151510 151669 151670 151671 151672 151673 151674 151675 151676
python dlpfc/make_figures_v2.py      # Figures 2-3
python dlpfc/fig1_gaston_rules.py    # Figure 1 (official GASTON: default vs consensus)
```

This runs official GASTON with 30 restarts per section and three label-free selection rules (`min_loss`, `min_fold`, `consensus`). Results go to `dlpfc_out/results_gaston/`; the per-rule log is in `results/dlpfc/gaston_rules_log.jsonl`.

### 2. Network calibration (Results 3; Figure 5)

```bash
python dlpfc/step34_networks_calibration.py dlpfc_out/results_gaston consensus_
python dlpfc/step5_permutation.py dlpfc_out/results_gaston consensus_
```

The first command builds split-half disattenuated network similarity per depth window. The second runs exact section-level permutation: 5,775 donor partitions and 27 within-donor pairings.

### 3. LongOmicsTraj on depth (Results 2; Figure 4; Table S2)

```bash
python dlpfc/lot_prepare.py                                   # pseudobulk per section x window -> dlpfc_out/lot/
LOT_OUT=dlpfc_out/lot LOT_CENTER=relative NPERM=1000 Rscript dlpfc/lot_depth_analysis.R
for c in none median relative; do CENTER=$c SETTINGS=hybrid NPERM=1000 Rscript dlpfc/lot_threshold_fast.R; done
CENTER=median   SETTINGS=all NPERM=1000 Rscript dlpfc/lot_threshold_fast.R   # Table S2, median columns
CENTER=relative SETTINGS=all NPERM=1000 Rscript dlpfc/lot_threshold_fast.R   # Table S2, relative columns
python dlpfc/lot_figure4_v3.py
```

`lot_threshold_fast.R` re-implements the package path (empirical means, deltas, centring, threshold rules, OTS states) so that 1,000 permutations per setting are feasible. It reproduces the package's labels and permutation nulls exactly on all 13 settings; to check, compare against `NPERM=50 Rscript dlpfc/lot_threshold_sensitivity.R`, which runs the package itself. `lot_depth_analysis.R` uses the package's `center = "relative"` directly and gives the same 46.0%.

### 4. Pulmonary fibrosis (Results 4; Figure 6; Figure S1)

```bash
python fibrosis/build_counts.py data/fibrosis/samples <GSM transcript files ...>
RESID=1 python fibrosis/celltype_networks.py data/fibrosis/samples \
    data/fibrosis/he/GSE250346_HE_annotations/cells_partitioned_by_annotation.csv data/fibrosis/networks_authorCT_resid
python fibrosis/substate_labels.py 3 data/fibrosis/substate_labels_k3.csv
RESID=1 SUBSTATE_K=3 python fibrosis/celltype_networks.py data/fibrosis/samples <annotation csv> data/fibrosis/networks_substate_k3
RESID=1 MIN_CELLS=100 python fibrosis/celltype_networks.py data/fibrosis/samples data/fibrosis/substate_labels_k3.csv \
    data/fibrosis/networks_within_substate_k3_min100 CT_sub
python fibrosis/postn_edges.py
python fibrosis/make_figure6_v2.py
python fibrosis/map_hlca.py data/fibrosis/samples data/fibrosis/hlca_test        # Supplementary Note 1
python fibrosis/train_hlca_panel.py data/fibrosis/samples data/fibrosis/hlca_panel
```

Tests use donors as units. Healthy versus fibrosis permutes disease labels within TMA slide; the paired test is an exact sign-flip over patients; edges use Welch t on Fisher-z with BH correction. `RESID=1` regresses expression on log library size within each network.

### 5. DGCA comparison (Results 3–4)

```bash
python dgca/export_inputs.py
Rscript dgca/run_dgca.R          # -> dgca_out/dgca_dlpfc_pairs.csv, dgca_out/dgca_fibrosis.csv
```

### 6. Simulation (Results 5; Figure 7; Figure S2)

```bash
python simulation/sim_networks.py simulation_out/sim_networks.csv 100
python simulation/sim_centring.py simulation_out/sim_centring.csv
python simulation/make_dgca_check.py && Rscript simulation/check_dgca.R   # pooled test == DGCA (max |Δp| 6e-15)
python simulation/make_sim_figures.py simulation_out                       # Figure 7 and Figure S2
```

## Figures

| File | Manuscript |
|---|---|
| `fig1_restart_selection_per_section.png` | Figure 1 |
| `fig2_loss_vs_depth_restarts.png` | Figure 2 |
| `fig3_depth_maps.png` | Figure 3 |
| `fig4_depth_topologies_centring.png` | Figure 4 |
| `fig5_network_calibration.png` | Figure 5 |
| `fig6_fibrosis_networks.png` | Figure 6 |
| `fig7_simulation_networks.png` | Figure 7 |
| `figS1_label_transfer.png` | Figure S1 |
| `figS2_simulation_centring.png` | Figure S2 |

## Status

Public alongside the bioRxiv preprint. For the journal's code-availability statement, archive a tagged release of this repository on Zenodo and cite the LongOmicsTraj release that contains `center = "relative"`.

## Benchmark against commonly used methods (Results 6; Figure 8)

Comparator packages: limma/edgeR (voom, TMM), WGCNA, metafor (validation), dcanr, CS-CORE (GitHub
ChangSuBiostats/CS-CORE), BANKSY. Run from this folder:

```bash
Rscript benchmark/depth_bench.R benchmark_out/depth_bench.csv 30          # depth patterns: LOT vs limma-voom
Rscript benchmark/net_bench.R benchmark_out/net_fast.csv 100 edge_donor,edge_meta,edge_pooled
Rscript benchmark/net_bench.R benchmark_out/net_metakh.csv 100 edge_meta_kh,edge_donor
GRID_SUBSET='design == "6v8" & ncell == 600' Rscript benchmark/net_bench.R benchmark_out/net_cscore.csv 20 cscore_diff,edge_cscore,edge_donor
GRID_SUBSET='design == "6v8" & ncell == 600' Rscript benchmark/net_bench.R benchmark_out/net_wgcna.csv 20 wgcna_pres
Rscript benchmark/banksy_domains.R                                         # BANKSY windows (needs data/dlpfc_mtx)
LOT_OUT=dlpfc_out/lot_manual WINDOW_SOURCE=manual GENES_FROM=dlpfc_out/lot/lot_expression.csv python dlpfc/lot_prepare.py
LOT_OUT=dlpfc_out/lot_banksy WINDOW_SOURCE=benchmark_out/banksy_labels.csv GENES_FROM=dlpfc_out/lot/lot_expression.csv MIN_SPOTS=50 python dlpfc/lot_prepare.py
python benchmark/fig8_benchmark.py
```

## Windows drawn without annotation (Results 7; Table 1 of the journal version)

Each script writes a label file (`barcode, section, label`, with L1 = upper, L5 = deep, WM = white matter). Manual layers are read only to report ARI and accuracy. Run from this folder:

```bash
python windows/name_clusters.py gaston marker dlpfc_out/naming/gaston_marker.csv     # GASTON domains named by markers
python windows/name_clusters.py banksy marker dlpfc_out/naming/banksy_marker.csv     # BANKSY clusters named by markers
python windows/name_clusters.py gaston matching dlpfc_out/naming/gaston_matching.csv # cross-slide matching (fails; reported)
SHARED=1 python windows/mrf_windows.py dlpfc_out/mrf/shared_d1_none.csv 1 1          # Markov random field, beta = 1, with depth
python windows/ae_windows.py expr dlpfc_out/ae/expr.csv                              # expression autoencoder
IMG_EPOCHS=15 python windows/ae_windows.py image dlpfc_out/ae/image.csv              # H&E image autoencoder (control)
python windows/graphst_embed.py 151507 151508 ... 151676 && Rscript windows/graphst_cluster.R
python windows/name_clusters.py graphst marker dlpfc_out/naming/graphst_marker.csv
LOT_OUT=dlpfc_out/lot_isodepth WINDOW_SOURCE=isodepth GENES_FROM=dlpfc_out/lot/lot_expression.csv python dlpfc/lot_prepare.py
LOT_OUT=dlpfc_out/lot_anchored WINDOW_SOURCE=anchored GENES_FROM=dlpfc_out/lot/lot_expression.csv python dlpfc/lot_prepare.py
bash windows/run_window_sources.sh gaston_marker=dlpfc_out/naming/gaston_marker.csv mrf=dlpfc_out/mrf/shared_d1_none.csv \
     ae_expr=dlpfc_out/ae/expr.csv ae_image=dlpfc_out/ae/image.csv banksy_marker=dlpfc_out/naming/banksy_marker.csv \
     graphst_marker=dlpfc_out/naming/graphst_marker.csv
```

Extra software: GraphST 1.1.1 (PyPI, with POT and scikit-misc), PyTorch (CPU), R mclust. GraphST was run with package defaults, seven clusters per section and no refinement. On a CPU set `torch.set_num_threads` to the number of cores (more threads slow it down sharply). Results: `results/windows/` (`window_sources_summary.csv` has every number in Table 1).

Sub-states without double dipping: `DISJOINT=1 python fibrosis/substate_labels.py 3 <out.csv>`, then
`RESID=1 PARENT_GENES=1 MIN_CELLS=150 python fibrosis/celltype_networks.py ... CT_sub`.
Results tables: `results/benchmark/`.
