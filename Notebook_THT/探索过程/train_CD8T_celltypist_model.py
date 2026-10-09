#!/usr/bin/env python
# -*- coding: utf-8 -*-

# =============================================================================
# Train a CellTypist model using the reannotated CD8 T-cell reference
#
# Initial feature-selection iterations: 30
# Top genes per cell type: 500
# Final model iterations: 100
# =============================================================================

from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd
import scanpy as sc
import celltypist
import matplotlib.pyplot as plt
import seaborn as sns

from scipy import sparse
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    f1_score,
    classification_report,
    confusion_matrix
)

warnings.filterwarnings("ignore")


# =============================================================================
# 1. Parameters
# =============================================================================

BASE_DIR = Path(
    "/home/data/t190513/FUSCC-ESCC-neoadjuvant_thrapy"
)

REFERENCE_PATH = BASE_DIR / "RData/CD8T_reanno.h5ad"

OUTPUT_DIR = BASE_DIR / "output/CellTypist_CD8T_reference_validation"

MODEL_PATH = OUTPUT_DIR / "CellTypist_model_CD8T_reanno_top500.pkl"

LABEL_COLUMN = "minor_celltype"

# 用于患者分层交叉验证
# 如果参考数据中的患者列名不是patient，请在这里修改
PATIENT_COLUMN = "patient"

COUNTS_LAYER = "counts"

N_JOBS = 10

# 初步特征筛选模型迭代次数
FEATURE_SELECTION_MAX_ITER = 30

# 每个亚群选择权重最高的500个基因
TOP_N_GENES_PER_CLASS = 500

# 最终模型迭代次数
FINAL_MODEL_MAX_ITER = 100

# 是否进行患者层面的交叉验证
RUN_PATIENT_CV = True

# 患者层面交叉验证折数
N_CV_SPLITS = 5

RANDOM_STATE = 123


OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

sc.settings.figdir = OUTPUT_DIR

print("=" * 80)
print("Reference path:", REFERENCE_PATH)
print("Output directory:", OUTPUT_DIR)
print("Model path:", MODEL_PATH)
print("=" * 80)

if not REFERENCE_PATH.exists():
    raise FileNotFoundError(
        f"Reference h5ad file does not exist: {REFERENCE_PATH}"
    )


# =============================================================================
# 2. Genes to be excluded
# =============================================================================

PREFIX_PATTERN = r"^(LINC|ENSG)"

STRESS_GENES = [
    "CXCL2",
    "ZFP36",
    "ATF3",
    "CXCL8",
    "CXCL3",
    "PP1R15A",
    "PPP1R15A",
    "JUNB",
    "EGR1",
    "HSPA1A",
    "HSPA1B",
    "SOCS3",
    "KLF6",
    "JUN",
    "IER2",
    "CXCL1",
    "NFKBIA",
    "HSPA6",
    "DNAJB1",
    "IER3",
    "CCNL1",
    "MTRNR2L2",
    "IER5",
    "ID1",
    "CEBPD",
    "KRT16A",
    "CYR61",
    "DEPP1",
    "CLDN4",
    "BTG2",
    "PLAUR",
    "MAFF",
    "KLF4",
    "PHLDA2",
    "TNFAIP3"
]

STRESS_GENES_UPPER = {
    gene.upper() for gene in STRESS_GENES
}


# =============================================================================
# 3. Helper functions
# =============================================================================

def standardize_gene_names(adata, dataset_name="dataset"):
    """
    Use an available gene-symbol column as var_names and remove invalid or
    duplicated gene names.
    """

    adata = adata.copy()

    print(f"\n[{dataset_name}] Original shape: {adata.shape}")
    print(f"[{dataset_name}] var columns:")
    print(list(adata.var.columns))

    candidate_columns = [
        "feature_name",
        "gene_symbols",
        "gene_symbol",
        "gene_name"
    ]

    symbol_column = None

    for column in candidate_columns:
        if column not in adata.var.columns:
            continue

        gene_values = (
            adata.var[column]
            .astype(str)
            .str.strip()
        )

        valid_fraction = (
            ~gene_values.isin(
                ["", "nan", "None", "NA"]
            )
        ).mean()

        if valid_fraction > 0.5:
            symbol_column = column
            break

    if symbol_column is not None:
        print(
            f"[{dataset_name}] Using `{symbol_column}` "
            "as gene symbols."
        )

        adata.var_names = (
            adata.var[symbol_column]
            .astype(str)
            .str.strip()
        )

    else:
        print(
            f"[{dataset_name}] No gene-symbol column was found. "
            "Keeping the current var_names."
        )

        adata.var_names = pd.Index(
            adata.var_names.astype(str)
        ).str.strip()

    # Remove invalid gene names
    valid_gene_mask = ~pd.Index(
        adata.var_names
    ).isin(
        ["", "nan", "None", "NA"]
    )

    adata = adata[:, valid_gene_mask].copy()

    # Remove duplicated gene symbols
    duplicated_mask = pd.Index(
        adata.var_names
    ).duplicated(
        keep="first"
    )

    n_duplicated = int(duplicated_mask.sum())

    if n_duplicated > 0:
        print(
            f"[{dataset_name}] Removing "
            f"{n_duplicated} duplicated genes."
        )

        adata = adata[:, ~duplicated_mask].copy()

    print(
        f"[{dataset_name}] Shape after gene-name cleanup: "
        f"{adata.shape}"
    )

    return adata


def prepare_celltypist_expression(
    adata,
    dataset_name="dataset",
    counts_layer="counts"
):
    """
    Use raw counts from the specified layer and perform:
        normalize_total(target_sum=1e4)
        log1p
    """

    adata = adata.copy()

    print(f"\n[{dataset_name}] Available layers:")
    print(list(adata.layers.keys()))

    if counts_layer not in adata.layers:
        raise KeyError(
            f"[{dataset_name}] layers['{counts_layer}'] was not found. "
            "Please verify where raw counts are stored."
        )

    print(
        f"[{dataset_name}] Using layers['{counts_layer}'] "
        "as raw counts."
    )

    adata.X = adata.layers[counts_layer].copy()

    sc.pp.normalize_total(
        adata,
        target_sum=1e4
    )

    sc.pp.log1p(adata)

    if sparse.issparse(adata.X):
        x_min = (
            adata.X.data.min()
            if adata.X.nnz > 0
            else 0
        )

        x_max = (
            adata.X.data.max()
            if adata.X.nnz > 0
            else 0
        )

    else:
        x_min = np.nanmin(adata.X)
        x_max = np.nanmax(adata.X)

    print(
        f"[{dataset_name}] Processed X range: "
        f"{x_min:.4f} to {x_max:.4f}"
    )

    if x_min < 0:
        raise ValueError(
            f"[{dataset_name}] Negative values were detected "
            "after normalization."
        )

    return adata


def remove_unwanted_genes(adata):
    """
    Remove:
      1. Genes beginning with LINC or ENSG
      2. Prespecified stress-related genes
    """

    adata = adata.copy()

    gene_names = pd.Index(
        adata.var_names.astype(str)
    )

    prefix_mask = gene_names.str.match(
        PREFIX_PATTERN,
        case=False,
        na=False
    )

    stress_mask = gene_names.str.upper().isin(
        STRESS_GENES_UPPER
    )

    keep_mask = ~(prefix_mask | stress_mask)

    removed_prefix_genes = gene_names[
        prefix_mask
    ].tolist()

    removed_stress_genes = gene_names[
        stress_mask
    ].tolist()

    print("\nGene filtering:")
    print("Genes before filtering:", adata.n_vars)
    print("Prefix genes removed:", int(prefix_mask.sum()))
    print("Stress genes removed:", int(stress_mask.sum()))
    print("Genes retained:", int(keep_mask.sum()))

    print("\nRemoved stress genes:")
    print(removed_stress_genes)

    print("\nFirst 30 removed prefix genes:")
    print(removed_prefix_genes[:30])

    removal_table = pd.DataFrame(
        {
            "gene": (
                removed_prefix_genes +
                removed_stress_genes
            ),
            "reason": (
                ["LINC_or_ENSG_prefix"] *
                len(removed_prefix_genes) +
                ["stress_gene"] *
                len(removed_stress_genes)
            )
        }
    )

    removal_table.to_csv(
        OUTPUT_DIR / "removed_genes.csv",
        index=False
    )

    adata = adata[:, keep_mask].copy()

    return adata


def train_celltypist_model(
    adata_train,
    label_column,
    top_n=500,
    model_name="model"
):
    """
    Two-step CellTypist training:

    1. Preliminary SGD model with 30 iterations
    2. Select top 500 genes per cell type
    3. Train the final model with 100 iterations
    """

    print("\n" + "=" * 80)
    print(f"Training {model_name}")
    print("Training shape:", adata_train.shape)
    print("=" * 80)

    # -------------------------------------------------------------------------
    # Preliminary model for feature selection
    # -------------------------------------------------------------------------

    t_start = time.time()

    model_fs = celltypist.train(
        adata_train,
        labels=label_column,
        n_jobs=N_JOBS,
        max_iter=FEATURE_SELECTION_MAX_ITER,
        use_SGD=True,
        check_expression=False
    )

    t_end = time.time()

    print(
        f"Feature-selection model time: "
        f"{(t_end - t_start) / 60:.2f} minutes"
    )

    coefficients = model_fs.classifier.coef_

    model_feature_names = np.asarray(
        model_fs.features
    )

    if coefficients.shape[1] != len(model_feature_names):
        raise ValueError(
            "The number of classifier coefficients does not match "
            "the number of model features."
        )

    current_top_n = min(
        top_n,
        coefficients.shape[1]
    )

    # For every cell type, find the top genes based on absolute coefficients
    gene_index_per_class = np.argpartition(
        np.abs(coefficients),
        -current_top_n,
        axis=1
    )[:, -current_top_n:]

    selected_gene_indices = np.unique(
        gene_index_per_class.flatten()
    )

    selected_genes = model_feature_names[
        selected_gene_indices
    ].tolist()

    # Ensure CXCR4 is retained
    if (
        "CXCR4" in adata_train.var_names and
        "CXCR4" not in selected_genes
    ):
        selected_genes.append("CXCR4")

    # Keep gene order according to the input AnnData object
    selected_gene_set = set(selected_genes)

    selected_genes = [
        gene for gene in adata_train.var_names
        if gene in selected_gene_set
    ]

    print(
        f"Top genes selected per class: {current_top_n}"
    )

    print(
        f"Unique selected genes: {len(selected_genes)}"
    )

    print(
        "CXCR4 included:",
        "CXCR4" in selected_genes
    )

    # Save selected genes
    selected_gene_table = pd.DataFrame(
        {
            "gene": selected_genes
        }
    )

    selected_gene_table.to_csv(
        OUTPUT_DIR /
        f"{model_name}_selected_genes.csv",
        index=False
    )

    # -------------------------------------------------------------------------
    # Final model
    # -------------------------------------------------------------------------

    adata_train_selected = adata_train[
        :,
        selected_genes
    ].copy()

    t_start = time.time()

    final_model = celltypist.train(
        adata_train_selected,
        labels=label_column,
        check_expression=False,
        n_jobs=N_JOBS,
        max_iter=FINAL_MODEL_MAX_ITER
    )

    t_end = time.time()

    print(
        f"Final model training time: "
        f"{(t_end - t_start) / 60:.2f} minutes"
    )

    return (
        final_model,
        selected_genes,
        adata_train_selected
    )


def extract_predicted_labels(predictions, column="predicted_labels"):
    """
    Extract labels from a CellTypist AnnotationResult.
    """

    prediction_table = predictions.predicted_labels.copy()

    if column not in prediction_table.columns:
        raise KeyError(
            f"`{column}` is not present in the CellTypist "
            "prediction table."
        )

    labels = (
        prediction_table[column]
        .astype(str)
        .values
    )

    return labels


def save_confusion_matrix(
    y_true,
    y_pred,
    labels,
    output_file,
    title
):
    """
    Save a row-normalized confusion matrix.
    """

    matrix = confusion_matrix(
        y_true,
        y_pred,
        labels=labels,
        normalize="true"
    )

    matrix_df = pd.DataFrame(
        matrix,
        index=labels,
        columns=labels
    )

    matrix_df.to_csv(
        output_file.with_suffix(".csv")
    )

    figure_width = max(
        8,
        len(labels) * 1.2
    )

    figure_height = max(
        7,
        len(labels) * 1.0
    )

    plt.figure(
        figsize=(
            figure_width,
            figure_height
        )
    )

    sns.heatmap(
        matrix_df,
        annot=True,
        fmt=".2f",
        cmap="Blues",
        vmin=0,
        vmax=1,
        square=True,
        linewidths=0.5,
        cbar_kws={
            "label": "Fraction of reference cells"
        }
    )

    plt.xlabel(
        "Predicted label",
        fontsize=12
    )

    plt.ylabel(
        "Reference label",
        fontsize=12
    )

    plt.title(
        title,
        fontsize=14,
        fontweight="bold"
    )

    plt.xticks(
        rotation=45,
        ha="right"
    )

    plt.yticks(
        rotation=0
    )

    plt.tight_layout()

    plt.savefig(
        output_file,
        bbox_inches="tight"
    )

    plt.close()


def calculate_metrics(
    y_true,
    y_pred,
    labels,
    dataset_name
):
    """
    Calculate overall and class-specific metrics.
    """

    overall_metrics = pd.DataFrame(
        {
            "dataset": [dataset_name],
            "accuracy": [
                accuracy_score(
                    y_true,
                    y_pred
                )
            ],
            "balanced_accuracy": [
                balanced_accuracy_score(
                    y_true,
                    y_pred
                )
            ],
            "macro_f1": [
                f1_score(
                    y_true,
                    y_pred,
                    labels=labels,
                    average="macro",
                    zero_division=0
                )
            ],
            "weighted_f1": [
                f1_score(
                    y_true,
                    y_pred,
                    labels=labels,
                    average="weighted",
                    zero_division=0
                )
            ]
        }
    )

    report = classification_report(
        y_true,
        y_pred,
        labels=labels,
        output_dict=True,
        zero_division=0
    )

    class_metrics = pd.DataFrame(
        report
    ).T.reset_index()

    class_metrics = class_metrics.rename(
        columns={
            "index": "minor_celltype"
        }
    )

    class_metrics.insert(
        0,
        "dataset",
        dataset_name
    )

    return overall_metrics, class_metrics


# =============================================================================
# 4. Read and prepare reference data
# =============================================================================

print("\n" + "=" * 80)
print("Reading the CD8 T-cell reference dataset")
print("=" * 80)

adata_ref = sc.read_h5ad(
    REFERENCE_PATH
)

print(adata_ref)
print("\nReference obs columns:")
print(list(adata_ref.obs.columns))

print("\nReference layers:")
print(list(adata_ref.layers.keys()))

if LABEL_COLUMN not in adata_ref.obs.columns:
    raise KeyError(
        f"`{LABEL_COLUMN}` was not found in reference .obs."
    )

# Remove cells without labels
adata_ref = adata_ref[
    adata_ref.obs[LABEL_COLUMN].notna()
].copy()

adata_ref.obs[LABEL_COLUMN] = (
    adata_ref.obs[LABEL_COLUMN]
    .astype(str)
)

print("\nReference label counts:")
print(
    adata_ref.obs[LABEL_COLUMN]
    .value_counts()
    .sort_index()
)

# Save reference cell counts
reference_cell_counts = (
    adata_ref.obs[LABEL_COLUMN]
    .value_counts()
    .rename_axis(LABEL_COLUMN)
    .reset_index(name="n_cells")
)

reference_cell_counts.to_csv(
    OUTPUT_DIR / "reference_celltype_counts.csv",
    index=False
)

# Standardize gene names
adata_ref = standardize_gene_names(
    adata_ref,
    dataset_name="Reference CD8T"
)

# Normalize from raw counts
adata_ref = prepare_celltypist_expression(
    adata_ref,
    dataset_name="Reference CD8T",
    counts_layer=COUNTS_LAYER
)

# Remove stress and unrelated genes
adata_ref = remove_unwanted_genes(
    adata_ref
)

print("\nReference shape after all preprocessing:")
print(adata_ref.shape)

# Check important genes
genes_to_check = [
    "CXCR4",
    "CD69",
    "NR4A2",
    "BTG1",
    "ZFP36L2",
    "SARAF"
]

gene_check = pd.DataFrame(
    {
        "gene": genes_to_check,
        "present_in_reference": [
            gene in adata_ref.var_names
            for gene in genes_to_check
        ]
    }
)

print("\nImportant gene check:")
print(gene_check)

gene_check.to_csv(
    OUTPUT_DIR / "important_gene_check.csv",
    index=False
)


# =============================================================================
# 5. Train the final model using all reference cells
# =============================================================================

final_model, final_selected_genes, adata_ref_selected = (
    train_celltypist_model(
        adata_train=adata_ref,
        label_column=LABEL_COLUMN,
        top_n=TOP_N_GENES_PER_CLASS,
        model_name="full_reference"
    )
)

final_model.write(
    str(MODEL_PATH)
)

print("\nFinal CellTypist model saved to:")
print(MODEL_PATH)


# =============================================================================
# 6. Self-prediction on the complete reference dataset
# =============================================================================

print("\n" + "=" * 80)
print("Self-prediction on the complete reference dataset")
print("=" * 80)

t_start = time.time()

reference_predictions = celltypist.annotate(
    adata_ref_selected,
    model=str(MODEL_PATH),
    majority_voting=True
)

t_end = time.time()

print(
    f"Reference prediction time: "
    f"{t_end - t_start:.2f} seconds"
)

reference_prediction_table = (
    reference_predictions.predicted_labels.copy()
)

reference_prediction_table.index = (
    adata_ref_selected.obs_names
)

reference_prediction_table[
    "reference_label"
] = (
    adata_ref_selected.obs[LABEL_COLUMN]
    .astype(str)
    .values
)

# Add prediction confidence
reference_probability = (
    reference_predictions.probability_matrix.copy()
)

reference_probability.index = (
    adata_ref_selected.obs_names
)

reference_prediction_table[
    "prediction_confidence"
] = reference_probability.max(
    axis=1
)

reference_prediction_table.to_csv(
    OUTPUT_DIR /
    "reference_self_prediction_labels.csv"
)

labels = sorted(
    adata_ref_selected.obs[
        LABEL_COLUMN
    ].astype(str).unique()
)

y_true = (
    adata_ref_selected.obs[
        LABEL_COLUMN
    ].astype(str).values
)

y_pred_raw = extract_predicted_labels(
    reference_predictions,
    column="predicted_labels"
)

# -------------------------------------------------------------------------
# Metrics for raw predicted labels
# -------------------------------------------------------------------------

overall_raw, class_raw = calculate_metrics(
    y_true=y_true,
    y_pred=y_pred_raw,
    labels=labels,
    dataset_name="Full_reference_raw_prediction"
)

overall_raw.to_csv(
    OUTPUT_DIR /
    "reference_self_prediction_overall_metrics_raw.csv",
    index=False
)

class_raw.to_csv(
    OUTPUT_DIR /
    "reference_self_prediction_class_metrics_raw.csv",
    index=False
)

save_confusion_matrix(
    y_true=y_true,
    y_pred=y_pred_raw,
    labels=labels,
    output_file=(
        OUTPUT_DIR /
        "reference_self_prediction_confusion_raw.pdf"
    ),
    title=(
        "Reference self-prediction: "
        "CellTypist predicted labels"
    )
)

print("\nRaw prediction overall metrics:")
print(overall_raw)

print("\nRaw prediction class-specific metrics:")
print(class_raw)

# -------------------------------------------------------------------------
# Metrics for majority-voting labels
# -------------------------------------------------------------------------

if (
    "majority_voting"
    in reference_predictions.predicted_labels.columns
):
    y_pred_majority = extract_predicted_labels(
        reference_predictions,
        column="majority_voting"
    )

    overall_majority, class_majority = calculate_metrics(
        y_true=y_true,
        y_pred=y_pred_majority,
        labels=labels,
        dataset_name="Full_reference_majority_voting"
    )

    overall_majority.to_csv(
        OUTPUT_DIR /
        "reference_self_prediction_overall_metrics_majority.csv",
        index=False
    )

    class_majority.to_csv(
        OUTPUT_DIR /
        "reference_self_prediction_class_metrics_majority.csv",
        index=False
    )

    save_confusion_matrix(
        y_true=y_true,
        y_pred=y_pred_majority,
        labels=labels,
        output_file=(
            OUTPUT_DIR /
            "reference_self_prediction_confusion_majority.pdf"
        ),
        title=(
            "Reference self-prediction: "
            "CellTypist majority voting"
        )
    )

    print("\nMajority-voting overall metrics:")
    print(overall_majority)

    print("\nMajority-voting class-specific metrics:")
    print(class_majority)


# CellTypist built-in dot plot
try:
    celltypist.dotplot(
        reference_predictions,
        use_as_reference=LABEL_COLUMN,
        use_as_prediction="predicted_labels",
        save="reference_CellTypist_raw_prediction_dotplot.pdf"
    )

    if (
        "majority_voting"
        in reference_predictions.predicted_labels.columns
    ):
        celltypist.dotplot(
            reference_predictions,
            use_as_reference=LABEL_COLUMN,
            use_as_prediction="majority_voting",
            save="reference_CellTypist_majority_voting_dotplot.pdf"
        )

except Exception as error:
    print(
        "\nWarning: CellTypist dotplot could not be generated:"
    )
    print(error)


# =============================================================================
# 7. Patient-level cross-validation
# =============================================================================
#
# Self-prediction uses the same cells for training and testing and therefore
# overestimates model performance. Patient-level cross-validation provides a
# more stringent estimate of model stability.
# =============================================================================

if RUN_PATIENT_CV:

    print("\n" + "=" * 80)
    print("Patient-level cross-validation")
    print("=" * 80)

    if PATIENT_COLUMN not in adata_ref.obs.columns:

        print(
            f"\nPatient-level CV was skipped because "
            f"`{PATIENT_COLUMN}` was not found in reference .obs."
        )

    else:

        from sklearn.model_selection import StratifiedGroupKFold

        patient_values = (
            adata_ref.obs[PATIENT_COLUMN]
            .astype(str)
            .values
        )

        label_values = (
            adata_ref.obs[LABEL_COLUMN]
            .astype(str)
            .values
        )

        unique_patients = np.unique(
            patient_values
        )

        n_splits = min(
            N_CV_SPLITS,
            len(unique_patients)
        )

        if n_splits < 2:
            print(
                "Patient-level CV was skipped because "
                "fewer than two patients were available."
            )

        else:

            print(
                "Number of patients:",
                len(unique_patients)
            )

            print(
                "Number of CV folds:",
                n_splits
            )

            cv_splitter = StratifiedGroupKFold(
                n_splits=n_splits,
                shuffle=True,
                random_state=RANDOM_STATE
            )

            cv_overall_results = []
            cv_class_results = []
            cv_prediction_results = []
            cv_feature_results = []

            split_iterator = cv_splitter.split(
                X=np.zeros(adata_ref.n_obs),
                y=label_values,
                groups=patient_values
            )

            for fold_number, (
                train_index,
                test_index
            ) in enumerate(
                split_iterator,
                start=1
            ):

                print("\n" + "-" * 80)
                print(f"Cross-validation fold {fold_number}")
                print("-" * 80)

                adata_train = adata_ref[
                    train_index
                ].copy()

                adata_test = adata_ref[
                    test_index
                ].copy()

                train_patients = sorted(
                    adata_train.obs[
                        PATIENT_COLUMN
                    ].astype(str).unique()
                )

                test_patients = sorted(
                    adata_test.obs[
                        PATIENT_COLUMN
                    ].astype(str).unique()
                )

                print(
                    "Training patients:",
                    len(train_patients)
                )

                print(
                    "Testing patients:",
                    len(test_patients)
                )

                print(
                    "Training cells:",
                    adata_train.n_obs
                )

                print(
                    "Testing cells:",
                    adata_test.n_obs
                )

                train_labels = set(
                    adata_train.obs[
                        LABEL_COLUMN
                    ].astype(str).unique()
                )

                test_labels = set(
                    adata_test.obs[
                        LABEL_COLUMN
                    ].astype(str).unique()
                )

                missing_in_train = (
                    test_labels - train_labels
                )

                if len(missing_in_train) > 0:
                    print(
                        "Fold skipped because the following "
                        "test labels were absent from training:"
                    )
                    print(missing_in_train)
                    continue

                fold_model, fold_genes, _ = (
                    train_celltypist_model(
                        adata_train=adata_train,
                        label_column=LABEL_COLUMN,
                        top_n=TOP_N_GENES_PER_CLASS,
                        model_name=f"CV_fold_{fold_number}"
                    )
                )

                # Save selected genes for feature-stability analysis
                fold_gene_set = set(fold_genes)
                final_gene_set = set(
                    final_selected_genes
                )

                intersection_size = len(
                    fold_gene_set.intersection(
                        final_gene_set
                    )
                )

                union_size = len(
                    fold_gene_set.union(
                        final_gene_set
                    )
                )

                feature_jaccard = (
                    intersection_size / union_size
                    if union_size > 0
                    else np.nan
                )

                cv_feature_results.append(
                    {
                        "fold": fold_number,
                        "n_selected_genes": len(fold_genes),
                        "overlap_with_full_model": intersection_size,
                        "jaccard_with_full_model": feature_jaccard,
                        "CXCR4_selected": "CXCR4" in fold_genes
                    }
                )

                # CellTypist automatically uses model features that are
                # available in the test data.
                test_predictions = celltypist.annotate(
                    adata_test,
                    model=fold_model,
                    majority_voting=False
                )

                test_y_true = (
                    adata_test.obs[
                        LABEL_COLUMN
                    ].astype(str).values
                )

                test_y_pred = extract_predicted_labels(
                    test_predictions,
                    column="predicted_labels"
                )

                fold_overall, fold_class = (
                    calculate_metrics(
                        y_true=test_y_true,
                        y_pred=test_y_pred,
                        labels=labels,
                        dataset_name=f"CV_fold_{fold_number}"
                    )
                )

                fold_overall.insert(
                    1,
                    "fold",
                    fold_number
                )

                fold_class.insert(
                    1,
                    "fold",
                    fold_number
                )

                cv_overall_results.append(
                    fold_overall
                )

                cv_class_results.append(
                    fold_class
                )

                fold_prediction_table = pd.DataFrame(
                    {
                        "cell_id": adata_test.obs_names,
                        "patient": (
                            adata_test.obs[
                                PATIENT_COLUMN
                            ].astype(str).values
                        ),
                        "reference_label": test_y_true,
                        "predicted_label": test_y_pred,
                        "fold": fold_number
                    }
                )

                cv_prediction_results.append(
                    fold_prediction_table
                )

                print(
                    f"Fold {fold_number} metrics:"
                )
                print(fold_overall)

            # -----------------------------------------------------------------
            # Combine CV results
            # -----------------------------------------------------------------

            if len(cv_overall_results) > 0:

                cv_overall_df = pd.concat(
                    cv_overall_results,
                    ignore_index=True
                )

                cv_class_df = pd.concat(
                    cv_class_results,
                    ignore_index=True
                )

                cv_prediction_df = pd.concat(
                    cv_prediction_results,
                    ignore_index=True
                )

                cv_feature_df = pd.DataFrame(
                    cv_feature_results
                )

                cv_overall_df.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_overall_metrics.csv",
                    index=False
                )

                cv_class_df.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_class_metrics.csv",
                    index=False
                )

                cv_prediction_df.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_cell_predictions.csv",
                    index=False
                )

                cv_feature_df.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_feature_stability.csv",
                    index=False
                )

                # Summary across folds
                cv_summary = (
                    cv_overall_df[
                        [
                            "accuracy",
                            "balanced_accuracy",
                            "macro_f1",
                            "weighted_f1"
                        ]
                    ]
                    .agg(
                        ["mean", "std", "min", "max"]
                    )
                    .T
                    .reset_index()
                    .rename(
                        columns={
                            "index": "metric"
                        }
                    )
                )

                cv_summary.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_summary.csv",
                    index=False
                )

                print("\nPatient-level CV summary:")
                print(cv_summary)

                print("\nFeature stability:")
                print(cv_feature_df)

                # Combined CV confusion matrix
                save_confusion_matrix(
                    y_true=(
                        cv_prediction_df[
                            "reference_label"
                        ].values
                    ),
                    y_pred=(
                        cv_prediction_df[
                            "predicted_label"
                        ].values
                    ),
                    labels=labels,
                    output_file=(
                        OUTPUT_DIR /
                        "patient_CV_combined_confusion_matrix.pdf"
                    ),
                    title=(
                        "Patient-level cross-validation"
                    )
                )

                # Summarize performance for each cell type
                cv_celltype_summary = (
                    cv_class_df[
                        cv_class_df[
                            "minor_celltype"
                        ].isin(labels)
                    ]
                    .groupby(
                        "minor_celltype"
                    )[
                        [
                            "precision",
                            "recall",
                            "f1-score",
                            "support"
                        ]
                    ]
                    .agg(
                        ["mean", "std"]
                    )
                )

                cv_celltype_summary.columns = [
                    "_".join(column)
                    for column in
                    cv_celltype_summary.columns
                ]

                cv_celltype_summary = (
                    cv_celltype_summary
                    .reset_index()
                )

                cv_celltype_summary.to_csv(
                    OUTPUT_DIR /
                    "patient_CV_celltype_summary.csv",
                    index=False
                )

                print(
                    "\nCell-type-specific CV summary:"
                )
                print(cv_celltype_summary)

                # Specifically print c01 performance
                c01_label = (
                    "CD8_c01_Tem/Teff_CXCR4"
                )

                c01_cv_result = (
                    cv_celltype_summary[
                        cv_celltype_summary[
                            "minor_celltype"
                        ] == c01_label
                    ]
                )

                print(
                    "\nCXCR4+ CD8 T-cell CV performance:"
                )
                print(c01_cv_result)

            else:
                print(
                    "\nNo valid patient-level CV fold "
                    "was completed."
                )


# =============================================================================
# 8. Final output summary
# =============================================================================

print("\n" + "=" * 80)
print("CellTypist model training and validation completed")
print("=" * 80)

print("Final model:")
print(MODEL_PATH)

print("\nSelected feature genes:")
print(
    OUTPUT_DIR /
    "full_reference_selected_genes.csv"
)

print("\nReference self-prediction results:")
print(
    OUTPUT_DIR /
    "reference_self_prediction_labels.csv"
)

if RUN_PATIENT_CV:
    print("\nPatient-level cross-validation results:")
    print(
        OUTPUT_DIR /
        "patient_CV_summary.csv"
    )

print("\nAll outputs were saved to:")
print(OUTPUT_DIR)