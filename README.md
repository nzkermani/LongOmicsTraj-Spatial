# LongOmicsTraj: Ordered Spatial Omics Extension

This repository contains the analysis code for a proof-of-concept extension of **LongOmicsTraj** from longitudinal omics to anatomically ordered spatial transcriptomics.

LongOmicsTraj represents molecular trajectories by the direction and order of change between successive measurements. Here, the ordered index is anatomical position rather than chronological time. Using the human dorsolateral prefrontal cortex (DLPFC), cortical depth is represented as:

**L1 → L2 → L3 → L4 → L5 → L6 → WM**

This provides a biologically defined spatial axis along which gene-expression trajectories can be represented as Ordinal Trajectory States (OTS).

![LongOmicsTraj spatial extension](figures/LongOmicsTraj_spatial_overview.png)

## Manuscript analysis (2026): calibrated cross-sample comparison

The folder [`manuscript_2026/`](manuscript_2026/) holds the code and result tables for the manuscript *Calibrated cross-sample comparison of spatial depth trajectories and cell-type networks with LongOmicsTraj* (Zounemat-Kermani and Adcock; bioRxiv preprint and *Bioinformatics* submission in preparation): GASTON restart selection, group-relative centring, donor-level network calibration, the pulmonary fibrosis application, simulations, the benchmark against commonly used methods and windows drawn without annotation. It is separate from the TERRA analysis in the rest of this repository; see [`manuscript_2026/README.md`](manuscript_2026/README.md) and run its commands from inside that folder. The centring option it uses (`center = "relative"`) is in [LongOmicsTraj](https://github.com/nzkermani/LongOmicsTraj) main.

## Analysis overview

The analysis addresses three questions:

1. **Can LongOmicsTraj represent molecular change across an ordered spatial axis?**  
   Gene expression across cortical layers is converted into ordered increasing, decreasing and flat transitions, producing spatial OTS signatures.

2. **Do genes with related spatial trajectory topology have related biological functions?**  
   Trajectory signatures are grouped into analysis-specific topology families, including Increasing, Decreasing, Peak, Valley and higher-reversal trajectories, and tested for functional enrichment.

3. **Are these explicit trajectory properties reflected in representations learned independently from spatial transcriptomic data?**  
   Gene representations are generated using the pretrained TERRA-96M spatial transcriptomics foundation model without providing LongOmicsTraj topology labels. The labels are joined only after inference and tested against intrinsic, spatial and neighbourhood TERRA representations.

## Workflow

The analysis proceeds from the original DLPFC spatial transcriptomic data to LongOmicsTraj topology and independent TERRA evaluation:

```text
DLPFC Visium data
        |
        v
L1 -> L2 -> L3 -> L4 -> L5 -> L6 -> WM
        |
        v
Spatial trajectory estimation
        |
        v
Ordinal Trajectory States (OTS)
        |
        +--------------------+
        |                    |
        v                    v
Topology families      Functional enrichment
        |
        v
TERRA-96M representations
        |
        v
Topology-specific representation tests
        |
        v
PERMANOVA + dispersion + balanced distance analysis