# ==============================================================================
# 04_run_TERRA_zero_shot.py
# ==============================================================================
#
# Purpose
# -------
# Run zero-shot TERRA-96M inference on the original spot-level DLPFC Visium
# sections prepared by:
#
#   01_prepare_DLPFC_data.R
#   02_export_TERRA_input.R
#   03_transfer_TERRA_input.R
#
# Scientific design
# -----------------
#
# TERRA receives only:
#   - raw spot-level counts
#   - gene symbols
#   - sample / tissue-section identity
#   - spatial coordinates
#
# TERRA DOES NOT receive:
#   - LongOmicsTraj / OTS labels
#   - shape_family
#   - GO / Reactome results
#   - topology-selected gene subsets
#
# LongOmicsTraj labels will be joined only after TERRA inference.
#
# Primary purpose of this script:
#
#   raw spatial data
#          |
#          v
#      TERRA-96M
#          |
#          v
#   learned spatial representation
#
# The representation-concordance test is performed later in R.
#
# TERRA version used during development:
#   terra-st 0.1.13
#
# Hardware used during development:
#   Google Colab Tesla T4
#
# ==============================================================================


# ==============================================================================
# 1. IMPORTS
# ==============================================================================

import os
import sys
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd

from scipy import sparse
from scipy.io import mmread

import anndata as ad
import torch

from terra import (
    download_pretrained,
    harmonize_adata,
    tokenize_adata,
    embed_dataset,
)


# ==============================================================================
# 2. LOGGING
# ==============================================================================

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(name)s | %(message)s"
)

logger = logging.getLogger("LongOmicsTraj_TERRA")


# ==============================================================================
# 3. PROJECT DIRECTORIES
# ==============================================================================

PROJECT_DIR = Path(
    "/content/drive/MyDrive/LongOmicsTraj_TERRA"
)

INPUT_DIR = PROJECT_DIR / "input"

TERRA_OUTPUT_DIR = PROJECT_DIR / "terra_output"

EMBEDDING_DIR = PROJECT_DIR / "embeddings"

ENVIRONMENT_DIR = PROJECT_DIR / "environment"

CACHE_DIR = TERRA_OUTPUT_DIR / "terra_cache"

MODEL_DIR = TERRA_OUTPUT_DIR / "TERRA_96M_model"


for directory in [
    TERRA_OUTPUT_DIR,
    EMBEDDING_DIR,
    ENVIRONMENT_DIR,
    CACHE_DIR,
    MODEL_DIR,
]:
    directory.mkdir(
        parents=True,
        exist_ok=True
    )


# ==============================================================================
# 4. ANALYSIS SETTINGS
# ==============================================================================

# --------------------------------------------------------------------------
# First run:
#
# Keep TEST_MODE = True.
#
# This runs only sample 151507 so that the complete input and TERRA pipeline
# can be validated before committing GPU time to all 12 sections.
#
# After 151507 succeeds:
#
#     TEST_MODE = False
#
# and rerun.
# --------------------------------------------------------------------------

TEST_MODE = True

TEST_SAMPLE = "151507"


ALL_SAMPLE_IDS = [
    "151507",
    "151508",
    "151509",
    "151510",
    "151669",
    "151670",
    "151671",
    "151672",
    "151673",
    "151674",
    "151675",
    "151676",
]


if TEST_MODE:
    SAMPLE_IDS = [TEST_SAMPLE]
else:
    SAMPLE_IDS = ALL_SAMPLE_IDS


# --------------------------------------------------------------------------
# TERRA model
# --------------------------------------------------------------------------

MODEL_NAME = "Lotfollahi-lab/TERRA-96M"


# --------------------------------------------------------------------------
# Important:
#
# We use the Visium lattice coordinates exported by R:
#
#   array_row
#   array_col
#
# rather than image pixel coordinates.
# --------------------------------------------------------------------------

SPATIAL_COLUMNS = [
    "array_row",
    "array_col"
]


# ==============================================================================
# 5. ENVIRONMENT CHECK
# ==============================================================================

logger.info(
    "Python: %s",
    sys.version
)

logger.info(
    "PyTorch: %s",
    torch.__version__
)

logger.info(
    "CUDA available: %s",
    torch.cuda.is_available()
)


if not torch.cuda.is_available():
    raise RuntimeError(
        "CUDA GPU is not available. "
        "Run this notebook with a Colab GPU runtime."
    )


logger.info(
    "GPU: %s",
    torch.cuda.get_device_name(0)
)

gpu_memory_gb = (
    torch.cuda.get_device_properties(0).total_memory /
    1024 ** 3
)

logger.info(
    "GPU memory: %.2f GB",
    gpu_memory_gb
)


# ==============================================================================
# 6. CHECK INPUT DIRECTORY
# ==============================================================================

if not INPUT_DIR.exists():
    raise FileNotFoundError(
        f"TERRA input directory does not exist:\n{INPUT_DIR}"
    )


logger.info(
    "Input directory: %s",
    INPUT_DIR
)


# ==============================================================================
# 7. INPUT-LOADING FUNCTION
# ==============================================================================

def load_terra_sample(
    sample_id: str
) -> ad.AnnData:
    """
    Read one DLPFC Visium tissue section exported by
    02_export_TERRA_input.R and convert it to AnnData.

    Returns
    -------
    AnnData
        observations = Visium spots
        variables    = genes

    AnnData.X:
        raw integer counts

    AnnData.obsm["spatial"]:
        Visium array-row / array-column coordinates
    """

    counts_file = (
        INPUT_DIR /
        f"sample_{sample_id}_counts.mtx"
    )

    genes_file = (
        INPUT_DIR /
        f"sample_{sample_id}_genes.tsv"
    )

    spots_file = (
        INPUT_DIR /
        f"sample_{sample_id}_spots.tsv"
    )


    # ----------------------------------------------------------------------
    # Verify files exist
    # ----------------------------------------------------------------------

    for path in [
        counts_file,
        genes_file,
        spots_file,
    ]:

        if not path.exists():
            raise FileNotFoundError(
                f"Missing input file:\n{path}"
            )


    logger.info(
        "Loading sample %s",
        sample_id
    )


    # ----------------------------------------------------------------------
    # Counts
    #
    # Matrix was already exported from R as:
    #
    # spots x genes
    # ----------------------------------------------------------------------

    X = mmread(
        counts_file
    )

    X = sparse.csr_matrix(
        X
    )


    # ----------------------------------------------------------------------
    # Genes
    # ----------------------------------------------------------------------

    genes = pd.read_csv(
        genes_file,
        sep="\t",
        header=None,
        names=["gene"],
        dtype=str,
    )


    # ----------------------------------------------------------------------
    # Spots
    # ----------------------------------------------------------------------

    spots = pd.read_csv(
        spots_file,
        sep="\t",
        dtype={
            "spot_id": str,
            "barcode": str,
            "sample_id": str,
            "subject": str,
        },
    )


    # ----------------------------------------------------------------------
    # Dimensions
    # ----------------------------------------------------------------------

    if X.shape[0] != spots.shape[0]:
        raise ValueError(
            f"Sample {sample_id}: "
            f"matrix has {X.shape[0]} spots but "
            f"spot metadata has {spots.shape[0]} rows."
        )


    if X.shape[1] != genes.shape[0]:
        raise ValueError(
            f"Sample {sample_id}: "
            f"matrix has {X.shape[1]} genes but "
            f"gene file has {genes.shape[0]} rows."
        )


    # ----------------------------------------------------------------------
    # Gene uniqueness
    # ----------------------------------------------------------------------

    if genes["gene"].duplicated().any():
        raise ValueError(
            f"Sample {sample_id}: duplicated gene symbols detected."
        )


    # ----------------------------------------------------------------------
    # Spot uniqueness
    # ----------------------------------------------------------------------

    if spots["spot_id"].duplicated().any():
        raise ValueError(
            f"Sample {sample_id}: duplicated spot IDs detected."
        )


    # ----------------------------------------------------------------------
    # Verify raw-count properties
    # ----------------------------------------------------------------------

    if X.nnz > 0:

        if np.min(
            X.data
        ) < 0:
            raise ValueError(
                f"Sample {sample_id}: negative counts detected."
            )


        if not np.allclose(
            X.data,
            np.round(
                X.data
            )
        ):
            raise ValueError(
                f"Sample {sample_id}: "
                "counts are not integer-like."
            )


    # ----------------------------------------------------------------------
    # Construct AnnData
    # ----------------------------------------------------------------------

    obs = spots.copy()

    obs.index = spots[
        "spot_id"
    ].astype(str)


    var = pd.DataFrame(
        index=genes[
            "gene"
        ].astype(str)
    )

    var.index.name = "gene_symbol"


    adata = ad.AnnData(
        X=X,
        obs=obs,
        var=var,
    )


    # ----------------------------------------------------------------------
    # TERRA expects spatial coordinates here.
    # ----------------------------------------------------------------------

    spatial = spots[
        SPATIAL_COLUMNS
    ].to_numpy(
        dtype=np.float32
    )


    if not np.isfinite(
        spatial
    ).all():
        raise ValueError(
            f"Sample {sample_id}: "
            "non-finite spatial coordinates detected."
        )


    adata.obsm[
        "spatial"
    ] = spatial


    # ----------------------------------------------------------------------
    # Explicit sample identity.
    #
    # This becomes important when all 12 tissue sections are combined.
    # ----------------------------------------------------------------------

    adata.obs[
        "sample"
    ] = str(
        sample_id
    )


    # ----------------------------------------------------------------------
    # Preserve subject information.
    # ----------------------------------------------------------------------

    if "subject" in spots.columns:

        adata.obs[
            "subject"
        ] = spots[
            "subject"
        ].astype(str)


    logger.info(
        "Sample %s loaded: %s spots x %s genes",
        sample_id,
        adata.n_obs,
        adata.n_vars,
    )


    logger.info(
        "Count nnz: %s",
        adata.X.nnz
    )


    logger.info(
        "Spatial coordinate range: row %.1f–%.1f | col %.1f–%.1f",
        spatial[:, 0].min(),
        spatial[:, 0].max(),
        spatial[:, 1].min(),
        spatial[:, 1].max(),
    )


    return adata


# ==============================================================================
# 8. LOAD AND VALIDATE SELECTED SAMPLES
# ==============================================================================

adata_list = []


for sample_id in SAMPLE_IDS:

    adata_sample = load_terra_sample(
        sample_id
    )

    adata_list.append(
        adata_sample
    )


# ==============================================================================
# 9. COMBINE TISSUE SECTIONS
# ==============================================================================

if len(
    adata_list
) == 1:

    adata = adata_list[0]

else:

    # ----------------------------------------------------------------------
    # Concatenate sections while preserving sample identity.
    #
    # TERRA will later receive:
    #
    #     sample_key = "sample"
    #
    # so neighbourhood graphs are constructed separately for each section.
    # ----------------------------------------------------------------------

    adata = ad.concat(
        adata_list,
        axis=0,
        join="inner",
        merge="same",
        uns_merge="same",
        index_unique=None,
    )


logger.info(
    "Combined AnnData: %s spots x %s genes",
    adata.n_obs,
    adata.n_vars
)


logger.info(
    "Samples represented: %s",
    adata.obs[
        "sample"
    ].value_counts().to_dict()
)


# ==============================================================================
# 10. SAVE PRE-TERRA ANNDATA
# ==============================================================================

if TEST_MODE:

    pre_terra_file = (
        TERRA_OUTPUT_DIR /
        f"sample_{TEST_SAMPLE}_raw_input.h5ad"
    )

else:

    pre_terra_file = (
        TERRA_OUTPUT_DIR /
        "DLPFC_all12_raw_input.h5ad"
    )


adata.write_h5ad(
    pre_terra_file
)


logger.info(
    "Raw AnnData saved: %s",
    pre_terra_file
)


# ==============================================================================
# 11. DOWNLOAD PRETRAINED TERRA-96M
# ==============================================================================

logger.info(
    "Downloading / locating pretrained model: %s",
    MODEL_NAME
)


model_dir = download_pretrained(
    MODEL_NAME,
    local_dir=str(
        MODEL_DIR
    ),
)


logger.info(
    "Model directory: %s",
    model_dir
)


# ==============================================================================
# 12. RECORD MODEL BUNDLE
# ==============================================================================

model_files = sorted(
    [
        p.name
        for p in Path(
            model_dir
        ).iterdir()
    ]
)


with open(
    ENVIRONMENT_DIR /
    "TERRA_model_bundle_files.json",
    "w",
) as handle:

    json.dump(
        model_files,
        handle,
        indent=2,
    )


# ==============================================================================
# 13. HARMONISE AGAINST TERRA GENE VOCABULARY
# ==============================================================================

logger.info(
    "Harmonising genes against TERRA-96M vocabulary."
)


gene_mapping_file = (
    Path(
        model_dir
    ) /
    "ensembl_dictionary.pkl"
)


gene_occurrence_file = (
    Path(
        model_dir
    ) /
    "gene_count_dictionary.pkl"
)


n_genes_before = (
    adata.n_vars
)


adata_harmonized = harmonize_adata(

    adata,

    gene_mapping_dict_file_path=str(
        gene_mapping_file
    ),

    gene_occurrence_count_file_path=str(
        gene_occurrence_file
    ),

    min_genes_per_cell=0,

    min_cells_per_gene=0,
)


logger.info(
    "Genes before harmonisation: %s",
    n_genes_before
)


logger.info(
    "Genes after harmonisation: %s",
    adata_harmonized.n_vars
)


logger.info(
    "Spots after harmonisation: %s",
    adata_harmonized.n_obs
)


# ==============================================================================
# 14. SAVE HARMONISED ANNDATA
# ==============================================================================

if TEST_MODE:

    harmonized_file = (
        TERRA_OUTPUT_DIR /
        f"sample_{TEST_SAMPLE}_harmonized.h5ad"
    )

else:

    harmonized_file = (
        TERRA_OUTPUT_DIR /
        "DLPFC_all12_harmonized.h5ad"
    )


adata_harmonized.write_h5ad(
    harmonized_file
)


logger.info(
    "Harmonised AnnData saved: %s",
    harmonized_file
)


# ==============================================================================
# 15. TOKENISE
# ==============================================================================

logger.info(
    "Tokenising spatial transcriptomic data."
)


# --------------------------------------------------------------------------
# TERRA documentation recommends keeping individual spatial samples separate.
#
# For the single-sample test:
#     tokenize directly.
#
# For the complete 12-sample run:
#     the safest approach is to tokenize each sample separately and concatenate
#     the resulting Hugging Face datasets.
# --------------------------------------------------------------------------

from datasets import concatenate_datasets


tokenized_datasets = []


for sample_id in SAMPLE_IDS:

    logger.info(
        "Tokenising sample %s",
        sample_id
    )


    sample_mask = (
        adata_harmonized.obs[
            "sample"
        ].astype(str) ==
        str(
            sample_id
        )
    )


    adata_sample = (
        adata_harmonized[
            sample_mask
        ].copy()
    )


    sample_cache = (
        CACHE_DIR /
        f"sample_{sample_id}"
    )


    sample_cache.mkdir(
        parents=True,
        exist_ok=True
    )


    dataset_sample = tokenize_adata(

        adata=adata_sample,

        model_folder_path=str(
            model_dir
        ),

        cache_directory_path=str(
            sample_cache
        ),
    )


    tokenized_datasets.append(
        dataset_sample
    )


if len(
    tokenized_datasets
) == 1:

    dataset = (
        tokenized_datasets[0]
    )

else:

    dataset = concatenate_datasets(
        tokenized_datasets
    )


logger.info(
    "Tokenized observations: %s",
    len(
        dataset
    )
)


# ==============================================================================
# 16. SAVE TOKENISED DATASET
# ==============================================================================

if TEST_MODE:

    tokenized_path = (
        TERRA_OUTPUT_DIR /
        f"sample_{TEST_SAMPLE}_tokenized"
    )

else:

    tokenized_path = (
        TERRA_OUTPUT_DIR /
        "DLPFC_all12_tokenized"
    )


dataset.save_to_disk(
    str(
        tokenized_path
    )
)


logger.info(
    "Tokenized dataset saved: %s",
    tokenized_path
)


# ==============================================================================
# 17. ZERO-SHOT TERRA EMBEDDING
# ==============================================================================

logger.info(
    "Generating zero-shot TERRA embeddings."
)


# --------------------------------------------------------------------------
# Conservative T4 settings.
#
# If GPU memory errors occur, reduce batch_size to 16.
# --------------------------------------------------------------------------

embeddings = embed_dataset(

    dataset=dataset,

    model_folder_path=str(
        model_dir
    ),

    batch_size=32,

    num_workers=2,

    pin_memory=True,

    include_spatial_cell_emb=True,
)


logger.info(
    "Embedding types returned: %s",
    list(
        embeddings.keys()
    )
)


for name, values in embeddings.items():

    logger.info(
        "%s shape: %s",
        name,
        values.shape
    )


# ==============================================================================
# 18. SAVE SPOT-LEVEL EMBEDDINGS
# ==============================================================================

spot_ids = np.asarray(
    dataset[
        "cell_id"
    ]
)


for embedding_name in [

    "cell_emb",

    "spatial_cell_emb",

    "neighborhood_emb",

]:

    if embedding_name not in embeddings:
        continue


    embedding_matrix = embeddings[
        embedding_name
    ]


    output_file = (
        EMBEDDING_DIR /
        (
            f"{'test_' if TEST_MODE else ''}"
            f"TERRA_{embedding_name}.npz"
        )
    )


    np.savez_compressed(

        output_file,

        embedding=embedding_matrix,

        spot_id=spot_ids,
    )


    logger.info(
        "Saved %s",
        output_file
    )


# ==============================================================================
# 19. SAVE INFERENCE METADATA
# ==============================================================================

run_metadata = {

    "test_mode":
        TEST_MODE,

    "samples":
        SAMPLE_IDS,

    "model":
        MODEL_NAME,

    "terra_version":
        "0.1.13",

    "pytorch_version":
        torch.__version__,

    "cuda_version":
        torch.version.cuda,

    "gpu":
        torch.cuda.get_device_name(
            0
        ),

    "n_spots":
        int(
            len(
                dataset
            )
        ),

    "n_genes_before_harmonization":
        int(
            n_genes_before
        ),

    "n_genes_after_harmonization":
        int(
            adata_harmonized.n_vars
        ),

    "spatial_coordinates":
        SPATIAL_COLUMNS,

    "batch_size":
        32,

    "num_workers":
        2,
}


metadata_file = (
    ENVIRONMENT_DIR /
    (
        "TERRA_test_run_metadata.json"
        if TEST_MODE
        else
        "TERRA_full_run_metadata.json"
    )
)


with open(
    metadata_file,
    "w",
) as handle:

    json.dump(
        run_metadata,
        handle,
        indent=2,
    )


logger.info(
    "Run metadata saved: %s",
    metadata_file
)


# ==============================================================================
# 20. FINAL SUMMARY
# ==============================================================================

print(
    "\n============================================================"
)

print(
    "TERRA ZERO-SHOT RUN COMPLETE"
)

print(
    "============================================================"
)

print(
    "Test mode:",
    TEST_MODE
)

print(
    "Samples:",
    SAMPLE_IDS
)

print(
    "Tokenized observations:",
    len(
        dataset
    )
)

print(
    "Genes after TERRA harmonisation:",
    adata_harmonized.n_vars
)

print(
    "Embedding types:",
    list(
        embeddings.keys()
    )
)

for key in embeddings:

    print(
        key,
        embeddings[key].shape
    )

print(
    "\nNo LongOmicsTraj topology labels were used during TERRA inference."
)

print(
    "============================================================"
)
