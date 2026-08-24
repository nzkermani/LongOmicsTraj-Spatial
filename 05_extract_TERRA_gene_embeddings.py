# ==============================================================================
# 05_extract_TERRA_gene_embeddings.py
# ==============================================================================
#
# Purpose
# -------
# Extract gene-level TERRA-96M representations for LongOmicsTraj topology-
# labelled genes in DLPFC spatial transcriptomic sample 151507.
#
# The script:
#
#   1. loads the previously harmonised AnnData object;
#   2. loads the previously tokenised TERRA dataset;
#   3. maps LongOmicsTraj gene symbols to the exact Ensembl identifiers stored
#      by TERRA during harmonisation;
#   4. extracts intrinsic, spatial-cell and neighbourhood gene embeddings;
#   5. identifies genes with zero contributing observations or undefined
#      embeddings;
#   6. saves both the complete mapped set and a common valid set for downstream
#      representation-comparison analyses.
#
# Scientific separation
# ---------------------
# LongOmicsTraj topology labels are used only after TERRA preprocessing and
# tokenisation. They are not supplied to the pretrained model as predictors,
# conditioning variables or training labels.
#
# Input
# -----
# Google Drive project:
#
#   LongOmicsTraj_TERRA/
#       input/
#           LongOmicsTraj_topology_labels.csv
#       terra_output/
#           sample_151507_harmonized.h5ad
#           sample_151507_tokenized/
#           TERRA_96M_model/
#
# Output
# ------
# Results are written to:
#
#   LongOmicsTraj_TERRA/embeddings/
#
# Tested environment
# ------------------
# TERRA: 0.1.13
# Embedding dimension: 384
# GPU during development: Tesla T4
#
# ==============================================================================


from pathlib import Path
import json

import anndata as ad
import numpy as np
import pandas as pd

from datasets import load_from_disk
from terra.inference import get_average_gene_embed


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

SAMPLE_ID = "151507"

PROJECT_DIR = Path(
    "/content/drive/MyDrive/LongOmicsTraj_TERRA"
)

INPUT_DIR = PROJECT_DIR / "input"

TERRA_OUTPUT_DIR = PROJECT_DIR / "terra_output"

EMBEDDING_DIR = PROJECT_DIR / "embeddings"

MODEL_DIR = (
    TERRA_OUTPUT_DIR /
    "TERRA_96M_model"
)

HARMONISED_FILE = (
    TERRA_OUTPUT_DIR /
    f"sample_{SAMPLE_ID}_harmonized.h5ad"
)

TOKENISED_DIR = (
    TERRA_OUTPUT_DIR /
    f"sample_{SAMPLE_ID}_tokenized"
)

TOPOLOGY_FILE = (
    INPUT_DIR /
    "LongOmicsTraj_topology_labels.csv"
)


EMBEDDING_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ==============================================================================
# 2. ANALYSIS SETTINGS
# ==============================================================================

BATCH_SIZE = 2

NUM_WORKERS = 0

EMBEDDING_DIMENSION = 384


# ==============================================================================
# 3. CHECK REQUIRED INPUTS
# ==============================================================================

required_paths = [
    MODEL_DIR,
    HARMONISED_FILE,
    TOKENISED_DIR,
    TOPOLOGY_FILE,
]

for path in required_paths:

    if not path.exists():

        raise FileNotFoundError(
            f"Required input not found:\n{path}"
        )


# ==============================================================================
# 4. LOAD DATA
# ==============================================================================

print(
    "\n============================================================"
)

print(
    f"TERRA GENE EMBEDDINGS — SAMPLE {SAMPLE_ID}"
)

print(
    "============================================================"
)


adata = ad.read_h5ad(
    HARMONISED_FILE
)


dataset = load_from_disk(
    str(
        TOKENISED_DIR
    )
)


topology = pd.read_csv(
    TOPOLOGY_FILE
)


required_topology_columns = {
    "gene",
    "shape_family",
}


missing_topology_columns = (
    required_topology_columns -
    set(
        topology.columns
    )
)


if missing_topology_columns:

    raise ValueError(
        "Topology file is missing required columns: "
        +
        ", ".join(
            sorted(
                missing_topology_columns
            )
        )
    )


if "ensembl_id" not in adata.var.columns:

    raise ValueError(
        "The harmonised AnnData object does not contain "
        "'ensembl_id' in adata.var."
    )


print(
    "Harmonised genes:",
    adata.n_vars
)

print(
    "Tokenised spots:",
    len(
        dataset
    )
)

print(
    "Topology-labelled genes:",
    topology["gene"].nunique()
)


# ==============================================================================
# 5. PREPARE LONGOMICSTRAJ LABELS
# ==============================================================================

topology = topology[
    [
        "gene",
        "shape_family",
    ]
].copy()


topology["gene"] = (
    topology["gene"]
    .astype(str)
    .str.strip()
)


topology["shape_family"] = (
    topology["shape_family"]
    .astype(str)
    .str.strip()
)


topology = topology[
    (topology["gene"] != "") &
    (topology["shape_family"] != "")
].copy()


# Check whether a gene has been assigned to more than one topology family.
gene_family_counts = (
    topology
    .groupby(
        "gene"
    )[
        "shape_family"
    ]
    .nunique()
)


ambiguous_genes = gene_family_counts[
    gene_family_counts > 1
].index.tolist()


if ambiguous_genes:

    raise ValueError(
        "One or more genes are assigned to multiple topology families: "
        +
        ", ".join(
            ambiguous_genes[:20]
        )
    )


topology = (
    topology
    .drop_duplicates(
        subset=[
            "gene",
            "shape_family",
        ]
    )
    .reset_index(
        drop=True
    )
)


# ==============================================================================
# 6. MAP GENE SYMBOLS TO TERRA ENSEMBL IDS
# ==============================================================================

terra_mapping = pd.DataFrame(
    {
        "gene":
            adata.var_names.astype(str),

        "ensembl_id":
            adata.var[
                "ensembl_id"
            ].astype(str),
    }
)


if terra_mapping["gene"].duplicated().any():

    raise ValueError(
        "Duplicated gene symbols found in harmonised TERRA gene metadata."
    )


mapped = topology.merge(
    terra_mapping,
    on="gene",
    how="inner",
    validate="one_to_one",
)


mapped = mapped.reset_index(
    drop=True
)


n_topology = topology[
    "gene"
].nunique()


n_mapped = mapped[
    "gene"
].nunique()


print(
    "\nTopology genes mapped to TERRA:",
    n_mapped
)


print(
    "Topology-to-TERRA mapping rate:",
    round(
        100 *
        n_mapped /
        n_topology,
        2
    ),
    "%"
)


if n_mapped == 0:

    raise RuntimeError(
        "No LongOmicsTraj genes mapped to the TERRA harmonised vocabulary."
    )


# The validated sample-151507 workflow yielded 403 mapped genes.
# We report the number rather than forcing it except when reproducing this
# specific dataset.

EXPECTED_MAPPED_GENES = 403


if n_mapped != EXPECTED_MAPPED_GENES:

    print(
        "\nWARNING:"
    )

    print(
        f"Expected {EXPECTED_MAPPED_GENES} mapped genes from the validated "
        f"sample-151507 run, but obtained {n_mapped}."
    )

    print(
        "The analysis will continue, but the difference should be investigated."
    )


# ==============================================================================
# 7. EXTRACT TERRA GENE EMBEDDINGS
# ==============================================================================

ensembl_ids = (
    mapped[
        "ensembl_id"
    ]
    .astype(str)
    .tolist()
)


print(
    "\nRunning TERRA gene embedding extraction..."
)

print(
    "Requested genes:",
    len(
        ensembl_ids
    )
)

print(
    "Batch size:",
    BATCH_SIZE
)


result = get_average_gene_embed(

    dataset=dataset,

    model_folder_path=str(
        MODEL_DIR
    ),

    cell_gene_ensembl_id=ensembl_ids,

    neighborhood_gene_ensembl_id=ensembl_ids,

    batch_size=BATCH_SIZE,

    pin_memory=False,

    num_workers=NUM_WORKERS,

    include_spatial_cell_emb=True,
)


# ==============================================================================
# 8. EXTRACT REPRESENTATIONS AND COUNTS
# ==============================================================================

required_result_keys = [

    "cell_gene_emb_average_per_data",

    "cell_gene_emb_counts_per_data",

    "spatial_cell_gene_emb_average_per_data",

    "spatial_cell_gene_emb_counts_per_data",

    "neighborhood_gene_emb_average_per_data",

    "neighborhood_gene_emb_counts_per_data",
]


missing_result_keys = [

    key

    for key in required_result_keys

    if key not in result
]


if missing_result_keys:

    raise KeyError(
        "TERRA output is missing expected keys: "
        +
        ", ".join(
            missing_result_keys
        )
    )


cell_embedding = np.asarray(
    result[
        "cell_gene_emb_average_per_data"
    ]
)


spatial_embedding = np.asarray(
    result[
        "spatial_cell_gene_emb_average_per_data"
    ]
)


neighborhood_embedding = np.asarray(
    result[
        "neighborhood_gene_emb_average_per_data"
    ]
)


cell_count = np.asarray(
    result[
        "cell_gene_emb_counts_per_data"
    ]
).reshape(-1)


spatial_count = np.asarray(
    result[
        "spatial_cell_gene_emb_counts_per_data"
    ]
).reshape(-1)


neighborhood_count = np.asarray(
    result[
        "neighborhood_gene_emb_counts_per_data"
    ]
).reshape(-1)


# ==============================================================================
# 9. STRUCTURAL VALIDATION
# ==============================================================================

n_requested = len(
    mapped
)


expected_shape = (
    n_requested,
    EMBEDDING_DIMENSION,
)


for name, matrix in {

    "cell_embedding":
        cell_embedding,

    "spatial_embedding":
        spatial_embedding,

    "neighborhood_embedding":
        neighborhood_embedding,

}.items():

    if matrix.shape != expected_shape:

        raise ValueError(
            f"{name} has shape {matrix.shape}; "
            f"expected {expected_shape}."
        )


for name, counts in {

    "cell_count":
        cell_count,

    "spatial_count":
        spatial_count,

    "neighborhood_count":
        neighborhood_count,

}.items():

    if len(
        counts
    ) != n_requested:

        raise ValueError(
            f"{name} has length {len(counts)}; "
            f"expected {n_requested}."
        )


# ==============================================================================
# 10. GENE-LEVEL QUALITY CONTROL
# ==============================================================================

qc = mapped.copy()


qc[
    "cell_count"
] = cell_count


qc[
    "spatial_count"
] = spatial_count


qc[
    "neighborhood_count"
] = neighborhood_count


qc[
    "cell_has_nan"
] = np.isnan(
    cell_embedding
).any(
    axis=1
)


qc[
    "spatial_has_nan"
] = np.isnan(
    spatial_embedding
).any(
    axis=1
)


qc[
    "neighborhood_has_nan"
] = np.isnan(
    neighborhood_embedding
).any(
    axis=1
)


qc[
    "valid_cell"
] = (
    (qc["cell_count"] > 0) &
    (~qc["cell_has_nan"])
)


qc[
    "valid_spatial"
] = (
    (qc["spatial_count"] > 0) &
    (~qc["spatial_has_nan"])
)


qc[
    "valid_neighborhood"
] = (
    (qc["neighborhood_count"] > 0) &
    (~qc["neighborhood_has_nan"])
)


# Common valid set used when representations are directly compared.
qc[
    "valid_all"
] = (
    qc["valid_cell"] &
    qc["valid_spatial"] &
    qc["valid_neighborhood"]
)


# ==============================================================================
# 11. REPORT GENE-LEVEL QC
# ==============================================================================

print(
    "\n============================================================"
)

print(
    "GENE-LEVEL QC"
)

print(
    "============================================================"
)


print(
    "Mapped genes:",
    len(
        qc
    )
)


print(
    "Valid intrinsic:",
    int(
        qc["valid_cell"].sum()
    )
)


print(
    "Valid spatial:",
    int(
        qc["valid_spatial"].sum()
    )
)


print(
    "Valid neighbourhood:",
    int(
        qc[
            "valid_neighborhood"
        ].sum()
    )
)


print(
    "Valid in all three representations:",
    int(
        qc["valid_all"].sum()
    )
)


print(
    "\nZero-count genes:"
)


print(
    "Intrinsic:",
    int(
        (
            qc["cell_count"] == 0
        ).sum()
    )
)


print(
    "Spatial:",
    int(
        (
            qc["spatial_count"] == 0
        ).sum()
    )
)


print(
    "Neighbourhood:",
    int(
        (
            qc[
                "neighborhood_count"
            ] == 0
        ).sum()
    )
)


# ==============================================================================
# 12. FAMILY-SPECIFIC REPRESENTATION
# ==============================================================================

family_summary = (
    qc
    .groupby(
        "shape_family",
        dropna=False
    )
    .agg(

        n_mapped=(
            "gene",
            "size"
        ),

        n_valid_cell=(
            "valid_cell",
            "sum"
        ),

        n_valid_spatial=(
            "valid_spatial",
            "sum"
        ),

        n_valid_neighborhood=(
            "valid_neighborhood",
            "sum"
        ),

        n_valid_all=(
            "valid_all",
            "sum"
        ),
    )
    .reset_index()
)


family_summary[
    "valid_all_percent"
] = (
    100 *
    family_summary[
        "n_valid_all"
    ] /
    family_summary[
        "n_mapped"
    ]
)


print(
    "\nRetention by topology family:\n"
)


print(
    family_summary.to_string(
        index=False
    )
)


# ==============================================================================
# 13. SAVE COMPLETE QC TABLE
# ==============================================================================

qc_file = (
    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_embedding_QC.csv"
)


qc.to_csv(
    qc_file,
    index=False
)


family_summary_file = (
    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_embedding_family_summary.csv"
)


family_summary.to_csv(
    family_summary_file,
    index=False
)


# ==============================================================================
# 14. SAVE COMPLETE MAPPED EMBEDDINGS
# ==============================================================================

# These matrices retain every TERRA-mapped topology gene, including rows with
# zero counts / NaN embeddings. They are retained for auditability.

np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_cell_all_mapped.npy",

    cell_embedding,
)


np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_spatial_all_mapped.npy",

    spatial_embedding,
)


np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_neighborhood_all_mapped.npy",

    neighborhood_embedding,
)


# ==============================================================================
# 15. CREATE COMMON VALID ANALYSIS SET
# ==============================================================================

valid_mask = qc[
    "valid_all"
].to_numpy()


valid_metadata = (
    qc
    .loc[
        valid_mask,
        [
            "gene",
            "ensembl_id",
            "shape_family",
            "cell_count",
            "spatial_count",
            "neighborhood_count",
        ],
    ]
    .reset_index(
        drop=True
    )
)


cell_valid = cell_embedding[
    valid_mask,
    :
]


spatial_valid = spatial_embedding[
    valid_mask,
    :
]


neighborhood_valid = neighborhood_embedding[
    valid_mask,
    :
]


# No undefined values are permitted in downstream distance analyses.

if np.isnan(
    cell_valid
).any():

    raise ValueError(
        "NaN values remain in valid intrinsic embeddings."
    )


if np.isnan(
    spatial_valid
).any():

    raise ValueError(
        "NaN values remain in valid spatial embeddings."
    )


if np.isnan(
    neighborhood_valid
).any():

    raise ValueError(
        "NaN values remain in valid neighbourhood embeddings."
    )


# ==============================================================================
# 16. SAVE COMMON VALID ANALYSIS SET
# ==============================================================================

valid_metadata_file = (
    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_metadata_valid.csv"
)


valid_metadata.to_csv(
    valid_metadata_file,
    index=False
)


np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_cell_valid.npy",

    cell_valid,
)


np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_spatial_valid.npy",

    spatial_valid,
)


np.save(

    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_neighborhood_valid.npy",

    neighborhood_valid,
)


# ==============================================================================
# 17. SAVE REPRODUCIBILITY METADATA
# ==============================================================================

run_metadata = {

    "sample_id":
        SAMPLE_ID,

    "terra_model":
        "TERRA-96M",

    "terra_version":
        "0.1.13",

    "n_longomicstraj_genes":
        int(
            n_topology
        ),

    "n_terra_mapped":
        int(
            n_mapped
        ),

    "n_valid_cell":
        int(
            qc[
                "valid_cell"
            ].sum()
        ),

    "n_valid_spatial":
        int(
            qc[
                "valid_spatial"
            ].sum()
        ),

    "n_valid_neighborhood":
        int(
            qc[
                "valid_neighborhood"
            ].sum()
        ),

    "n_valid_all":
        int(
            qc[
                "valid_all"
            ].sum()
        ),

    "embedding_dimension":
        EMBEDDING_DIMENSION,

    "batch_size":
        BATCH_SIZE,

    "num_workers":
        NUM_WORKERS,

    "include_spatial_cell_emb":
        True,

    "topology_labels_used_as_TERRA_model_input":
        False,
}


metadata_file = (
    EMBEDDING_DIR /
    f"sample_{SAMPLE_ID}_TERRA_gene_embedding_metadata.json"
)


with open(
    metadata_file,
    "w"
) as handle:

    json.dump(
        run_metadata,
        handle,
        indent=2
    )


# ==============================================================================
# 18. FINAL SUMMARY
# ==============================================================================

print(
    "\nSaved QC table:"
)

print(
    qc_file
)


print(
    "\nSaved family summary:"
)

print(
    family_summary_file
)


print(
    "\nSaved common valid metadata:"
)

print(
    valid_metadata_file
)


print(
    "\nFinal common analysis matrix:"
)

print(
    len(
        valid_metadata
    ),
    "genes ×",
    EMBEDDING_DIMENSION,
    "dimensions"
)


print(
    "\n============================================================"
)

print(
    "GENE EMBEDDING EXTRACTION COMPLETE"
)

print(
    "============================================================"
)
