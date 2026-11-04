# ==============================================================================
# MODULE 07 — ML SURROGATE PRODUCTION ANALYSIS
# ==============================================================================
#
# Purpose
# -------
# Train and evaluate the four prespecified ML surrogate models:
#   1. Linear Regression
#   2. XGBoost
#   3. TabPFN
#   4. TabICLv2
#
# Primary target:
#   p_vra = P(net VRA benefit > MERB | data)
#
# Frozen split architecture for outer fold k:
#   Train  : development contexts, environment_fold != k
#   Test A : development contexts, environment_fold == k
#   Test B : held-out contexts, environment_fold != k
#   Test C : held-out contexts, environment_fold == k
#
# Decision rule:
#   predicted p_vra >= 0.80 -> recommend VRA
#
# Notes
# -----
# - Entire biological environments remain grouped.
# - Held-out contexts are never used for tuning.
# - TabPFN is trained on a deterministic, target-blind, balanced 50,000-row
#   subset of each 76,800-row training fold.
# - All other models use the full training fold.
# - Predictions are saved raw and explicitly bounded to [0,1].
# - Checkpoints permit safe resume.
#
# ==============================================================================

from __future__ import annotations

import gc
import argparse
import hashlib
import os
import json
import math
import platform
import sys
import time
import traceback
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import psutil
import torch

from scipy.stats import pearsonr

from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold

from xgboost import XGBRegressor
from tabpfn import TabPFNRegressor
from tabicl import TabICLRegressor


# ==============================================================================
# 1. FROZEN CONFIGURATION
# ==============================================================================

MASTER_SEED = 20260903
DECISION_THRESHOLD = 0.80

EXPECTED_PREDICTOR_COUNT = 39
EXPECTED_FOLDS = [1, 2, 3, 4, 5]

TABPFN_TRAIN_SIZE = 50_000
PREDICTION_BATCH_SIZE = 2_000

XGB_INNER_FOLDS = 3

XGB_PARAM_GRID = [
    {
        "n_estimators": 300,
        "max_depth": 4,
        "learning_rate": 0.05,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "n_estimators": 500,
        "max_depth": 6,
        "learning_rate": 0.05,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "n_estimators": 700,
        "max_depth": 4,
        "learning_rate": 0.03,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
    {
        "n_estimators": 500,
        "max_depth": 8,
        "learning_rate": 0.03,
        "subsample": 0.8,
        "colsample_bytree": 0.8,
    },
]

# Locate the repository automatically
PROJECT_DIR = Path(__file__).resolve().parent.parent

ML_ROOT = PROJECT_DIR / "Simulations" / "Output" / "ML_Surrogate"

FEATURE_FILE = (
    ML_ROOT
    / "Features_Implementable"
    / "ml_feature_table.csv"
)

FEATURE_DICTIONARY_FILE = FEATURE_FILE.with_name("ml_feature_dictionary.csv")

OUTPUT_DIR = ML_ROOT / "ML_Production"

PREDICTION_DIR = OUTPUT_DIR / "Predictions"
METRIC_DIR = OUTPUT_DIR / "Metrics"
MODEL_META_DIR = OUTPUT_DIR / "Model_Metadata"

parser = argparse.ArgumentParser(description="Module 07 surrogate training")
parser.add_argument("--mode", choices=["check", "smoke", "production"], default="check",
                    help="check: validate inputs; smoke: small feasibility test; production: full CV")
parser.add_argument("--smoke-model", choices=["LinearRegression", "XGBoost", "TabPFN", "TabICLv2"],
                    default="TabICLv2")
parser.add_argument("--smoke-train", type=int, default=1024)
parser.add_argument("--smoke-test", type=int, default=64)
args = parser.parse_args()

# The smoke test never writes production checkpoints.
if args.mode == "production":
    for p in [OUTPUT_DIR, PREDICTION_DIR, METRIC_DIR, MODEL_META_DIR]:
        p.mkdir(parents=True, exist_ok=True)



# ==============================================================================
# 2. UTILITIES
# ==============================================================================

def print_header(text: str) -> None:
    print("\n" + "=" * 80)
    print(text)
    print("=" * 80)


def package_version(name: str) -> str:
    try:
        return version(name)
    except Exception:
        return "unknown"


def reset_torch_memory() -> None:
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()


def gpu_peak_mb() -> float:
    if not torch.cuda.is_available():
        return 0.0
    return float(torch.cuda.max_memory_allocated() / 1024**2)


def first_existing_column(columns, candidates, purpose):
    for candidate in candidates:
        if candidate in columns:
            return candidate
    raise KeyError(
        f"Could not identify column for {purpose}. "
        f"Tried {candidates}. Available: {list(columns)}"
    )


def safe_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.astype(bool)

    if pd.api.types.is_numeric_dtype(series):
        return series.astype(int).astype(bool)

    mapped = (
        series.astype(str)
        .str.strip()
        .str.lower()
        .map(
            {
                "true": True,
                "false": False,
                "1": True,
                "0": False,
                "yes": True,
                "no": False,
            }
        )
    )

    if mapped.isna().any():
        bad = series.loc[mapped.isna()].unique()[:10]
        raise ValueError(f"Could not convert to bool: {bad}")

    return mapped.astype(bool)


# ==============================================================================
# 3. ENVIRONMENT RECORD
# ==============================================================================

environment_record = {
    "python": sys.version,
    "python_executable": sys.executable,
    "platform": platform.platform(),
    "numpy": np.__version__,
    "pandas": pd.__version__,
    "scikit_learn": package_version("scikit-learn"),
    "xgboost": package_version("xgboost"),
    "torch": torch.__version__,
    "tabpfn": package_version("tabpfn"),
    "tabicl": package_version("tabicl"),
    "cuda_available": bool(torch.cuda.is_available()),
    "torch_cuda_runtime": torch.version.cuda,
    "gpu_name": (
        torch.cuda.get_device_name(0)
        if torch.cuda.is_available()
        else None
    ),
    "gpu_total_memory_gb": (
        round(
            torch.cuda.get_device_properties(0).total_memory / 1024**3,
            3,
        )
        if torch.cuda.is_available()
        else None
    ),
    "system_ram_gb": round(psutil.virtual_memory().total / 1024**3, 2),
    "master_seed": MASTER_SEED,
    "decision_threshold": DECISION_THRESHOLD,
    "tabpfn_train_size": TABPFN_TRAIN_SIZE,
    "prediction_batch_size": PREDICTION_BATCH_SIZE,
}

if args.mode == "production":
    with open(OUTPUT_DIR / "module07_environment.json", "w", encoding="utf-8") as f:
        json.dump(environment_record, f, indent=2)

print_header("MODULE 07 — ENVIRONMENT")
print(json.dumps(environment_record, indent=2))


# ==============================================================================
# 4. LOAD FROZEN MODULE 06 FEATURE TABLE
# ==============================================================================

print_header("LOADING FROZEN MODULE 06 FEATURE TABLE")

if not FEATURE_FILE.exists():
    raise FileNotFoundError(f"Feature table not found:\n{FEATURE_FILE}")

df = pd.read_csv(FEATURE_FILE)

print(f"Rows loaded: {len(df):,}")
print(f"Columns loaded: {df.shape[1]:,}")


# ==============================================================================
# 5. IDENTIFY STRUCTURAL COLUMNS
# ==============================================================================

columns = list(df.columns)

environment_id_col = first_existing_column(
    columns,
    [
        "ml_environment_id",
        "biological_environment_id",
        "environment_id",
        "biological_environment",
    ],
    "biological environment ID",
)

dataset_id_col = first_existing_column(
    columns,
    ["experimental_dataset_id", "dataset_id"],
    "dataset ID",
)

context_id_col = first_existing_column(
    columns,
    ["context_id", "decision_context_id", "ml_context_id"],
    "context ID",
)

fold_col = first_existing_column(
    columns,
    ["environment_fold", "biological_environment_fold", "ml_fold", "fold"],
    "environment fold",
)

context_partition_col = first_existing_column(
    columns,
    ["context_partition", "context_split", "context_set", "context_group"],
    "context partition",
)

target_col = first_existing_column(
    columns,
    ["p_vra"],
    "target",
)

bayesian_decision_col = first_existing_column(
    columns,
    ["bayesian_recommend_vra", "bayesian_recommendation"],
    "Bayesian decision",
)

truth_decision_col = first_existing_column(
    columns,
    ["true_vra_worthwhile", "true_vra_decision"],
    "truth decision",
)

print(f"Environment ID column : {environment_id_col}")
print(f"Dataset ID column     : {dataset_id_col}")
print(f"Context ID column     : {context_id_col}")
print(f"Fold column           : {fold_col}")
print(f"Context partition     : {context_partition_col}")
print(f"Target                : {target_col}")
print(f"Bayesian decision     : {bayesian_decision_col}")
print(f"Truth decision        : {truth_decision_col}")


# ==============================================================================
# 6. NORMALIZE CONTEXT PARTITIONS
# ==============================================================================

partition_normalized = (
    df[context_partition_col]
    .astype(str)
    .str.strip()
    .str.lower()
    .str.replace("-", "_", regex=False)
    .str.replace(" ", "_", regex=False)
)

development_labels = {"development", "develop", "dev", "training", "train"}
held_out_labels = {"held_out", "heldout", "held", "test", "holdout"}

unknown_partition_values = (
    set(partition_normalized.unique())
    - development_labels
    - held_out_labels
)

if unknown_partition_values:
    raise ValueError(
        f"Unexpected context partition labels: {sorted(unknown_partition_values)}"
    )

df["_context_partition_normalized"] = np.where(
    partition_normalized.isin(development_labels),
    "development",
    "held_out",
)


# ==============================================================================
# 7. FROZEN 39-PREDICTOR GUARD
# ==============================================================================

# Read the exact frozen allowlist rather than selecting numeric columns by exclusion.
if not FEATURE_DICTIONARY_FILE.exists():
    raise FileNotFoundError(f"Module 06 feature dictionary missing: {FEATURE_DICTIONARY_FILE}")
feature_dictionary = pd.read_csv(FEATURE_DICTIONARY_FILE)
print("Feature dictionary columns:", list(feature_dictionary.columns))
name_column = first_existing_column(feature_dictionary.columns,
                                    ["feature", "predictor", "feature_name", "predictor_name"],
                                    "feature dictionary predictor name")
predictor_columns = feature_dictionary[name_column].astype(str).tolist()
if len(predictor_columns) != EXPECTED_PREDICTOR_COUNT or len(set(predictor_columns)) != EXPECTED_PREDICTOR_COUNT:
    raise ValueError("Frozen feature dictionary must contain 39 unique predictor names")
missing_predictors = sorted(set(predictor_columns) - set(df.columns))
if missing_predictors:
    raise ValueError(f"Frozen predictors missing from feature table: {missing_predictors}")
if any(not pd.api.types.is_numeric_dtype(df[c]) for c in predictor_columns):
    raise ValueError("Frozen predictors must all be numeric")
if any(c.lower().startswith(("true_", "realized_", "posterior_", "oracle_"))
       or c.lower() in {"p_vra", "bayesian_recommend_vra"} for c in predictor_columns):
    raise ValueError("Leakage candidate in frozen predictor dictionary")

# All rows and groups must have their expected experimental structure.
if len(df) != 120_000 or df[environment_id_col].nunique() != 200 or df[dataset_id_col].nunique() != 1200:
    raise ValueError("Unexpected frozen Module 06 dimensions")
if df.duplicated([dataset_id_col, context_id_col]).any():
    raise ValueError("Duplicate dataset/context combinations")
if df.groupby(environment_id_col)[fold_col].nunique().max() != 1:
    raise ValueError("An environment occurs in multiple folds")
if df.groupby(context_id_col)["_context_partition_normalized"].nunique().max() != 1:
    raise ValueError("A context occurs in multiple partitions")
if df.loc[df["_context_partition_normalized"] == "development", context_id_col].nunique() != 80:
    raise ValueError("Expected 80 development contexts")
if df.loc[df["_context_partition_normalized"] == "held_out", context_id_col].nunique() != 20:
    raise ValueError("Expected 20 held-out contexts")

if df[predictor_columns].isna().any().any():
    raise ValueError("Missing values detected in predictors.")

if not np.isfinite(
    df[predictor_columns].to_numpy(dtype=float)
).all():
    raise ValueError("Non-finite predictor values detected.")

if df[target_col].isna().any():
    raise ValueError("Missing p_vra target values.")

if not df[target_col].between(0, 1).all():
    raise ValueError("p_vra contains values outside [0,1].")

df[bayesian_decision_col] = safe_bool(df[bayesian_decision_col])
df[truth_decision_col] = safe_bool(df[truth_decision_col])
for economic_column in ["realized_net_benefit", "realized_vra_worthwhile", "true_net_benefit", "merb"]:
    if economic_column not in df.columns:
        raise ValueError(f"Required economic evaluation column missing: {economic_column}")

fold_values = sorted(df[fold_col].astype(int).unique().tolist())

if fold_values != EXPECTED_FOLDS:
    raise ValueError(
        f"Expected folds {EXPECTED_FOLDS}, found {fold_values}"
    )

if args.mode == "production":
    with open(OUTPUT_DIR / "module07_predictor_columns.json", "w", encoding="utf-8") as f:
        json.dump(predictor_columns, f, indent=2)

print(f"Frozen predictors detected: {len(predictor_columns)}")
print("Predictor guard: PASS")
print("Fold training size: 160 environments × 6 datasets × 80 contexts = 76,800 rows")
if args.mode == "check":
    print("CHECK MODE COMPLETE. No models fitted or production outputs written.")
    sys.exit(0)



# ==============================================================================
# 8. TABPFN TARGET-BLIND BALANCED 50,000-ROW SUBSET
# ==============================================================================

def make_tabpfn_training_subset(
    train_df,
    dataset_col,
    context_col,
    desired_n,
    seed,
):
    if desired_n > len(train_df):
        raise ValueError(
            f"Requested {desired_n:,} rows, only {len(train_df):,} available."
        )

    groups = list(train_df.groupby(dataset_col, sort=True))
    n_datasets = len(groups)

    base_per_dataset = desired_n // n_datasets
    remainder = desired_n % n_datasets

    rng = np.random.default_rng(seed)

    extra_positions = set(
        rng.permutation(n_datasets)[:remainder].tolist()
    )

    chosen_indices = []

    for pos, (_, group) in enumerate(groups):
        n_take = base_per_dataset + (1 if pos in extra_positions else 0)

        if n_take > len(group):
            raise ValueError(
                f"Dataset has only {len(group)} rows but needs {n_take}."
            )

        group_sorted = group.sort_values(context_col)
        group_indices = group_sorted.index.to_numpy()

        local_order = rng.permutation(len(group_indices))
        chosen = group_indices[local_order[:n_take]]

        chosen_indices.extend(chosen.tolist())

    subset = (
        train_df
        .loc[chosen_indices]
        .sample(frac=1.0, random_state=seed)
        .reset_index(drop=True)
    )

    if len(subset) != desired_n:
        raise RuntimeError(
            f"TabPFN subset has {len(subset):,}, expected {desired_n:,}."
        )

    if subset[dataset_col].nunique() != train_df[dataset_col].nunique():
        raise RuntimeError("TabPFN subset lost one or more datasets.")

    return subset


# ==============================================================================
# 9. XGBOOST INNER GROUPED-CV TUNING
# ==============================================================================

def tune_xgboost(
    X_train,
    y_train,
    groups,
    seed,
):
    splitter = GroupKFold(n_splits=XGB_INNER_FOLDS)

    candidate_results = []

    for candidate_index, params in enumerate(XGB_PARAM_GRID, start=1):
        fold_rmses = []

        for inner_train_idx, inner_valid_idx in splitter.split(
            X_train,
            y_train,
            groups=groups,
        ):
            model = XGBRegressor(
                **params,
                objective="reg:squarederror",
                random_state=seed,
                tree_method="hist",
                device="cuda",
                n_jobs=-1,
            )

            model.fit(
                X_train[inner_train_idx],
                y_train[inner_train_idx],
            )

            pred = model.predict(
                X_train[inner_valid_idx]
            )

            rmse = math.sqrt(
                mean_squared_error(
                    y_train[inner_valid_idx],
                    pred,
                )
            )

            fold_rmses.append(float(rmse))

        candidate_results.append(
            {
                "candidate_index": candidate_index,
                "params": params,
                "inner_fold_rmses": fold_rmses,
                "mean_rmse": float(np.mean(fold_rmses)),
            }
        )

    best = min(candidate_results, key=lambda x: x["mean_rmse"])

    return best["params"].copy(), candidate_results


# ==============================================================================
# 10. MODEL BUILDERS
# ==============================================================================

def build_linear_model():
    return make_pipeline(StandardScaler(), LinearRegression())


def build_xgb_model(params, seed):
    return XGBRegressor(
        **params,
        objective="reg:squarederror",
        random_state=seed,
        tree_method="hist",
        device="cuda",
        n_jobs=-1,
    )


def build_tabpfn_model():
    return TabPFNRegressor(
        device="cuda",
        n_estimators=2,
        fit_mode="low_memory",
        memory_saving_mode=True,
        inference_precision="autocast",
        ignore_pretraining_limits=False,
    )


def build_tabicl_model():
    return TabICLRegressor(
        device="cuda",
        batch_size=1,
        kv_cache=False,
        use_amp="auto",
        offload_mode="auto",
    )


# ==============================================================================
# 11. PREDICTION
# ==============================================================================

def predict_in_batches(model, X, batch_size=PREDICTION_BATCH_SIZE):
    chunks = []

    for start in range(0, len(X), batch_size):
        end = min(start + batch_size, len(X))

        pred = np.asarray(
            model.predict(X[start:end]),
            dtype=float,
        ).reshape(-1)

        chunks.append(pred)

    return np.concatenate(chunks)


# ==============================================================================
# 12. METRICS
# ==============================================================================

def continuous_metrics(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)

    mae = mean_absolute_error(y_true, y_pred)
    rmse = math.sqrt(mean_squared_error(y_true, y_pred))
    r2 = r2_score(y_true, y_pred)

    if np.std(y_true) > 0 and np.std(y_pred) > 0:
        corr = pearsonr(y_true, y_pred).statistic
    else:
        corr = np.nan

    X_cal = np.column_stack([np.ones(len(y_pred)), y_pred])

    coef, _, _, _ = np.linalg.lstsq(
        X_cal,
        y_true,
        rcond=None,
    )

    return {
        "mae": float(mae),
        "rmse": float(rmse),
        "r2": float(r2),
        "pearson_correlation": float(corr),
        "calibration_intercept": float(coef[0]),
        "calibration_slope": float(coef[1]),
    }


def binary_metrics(truth, prediction):
    truth = np.asarray(truth, dtype=bool)
    prediction = np.asarray(prediction, dtype=bool)

    tp = int(np.sum(truth & prediction))
    tn = int(np.sum((~truth) & (~prediction)))
    fp = int(np.sum((~truth) & prediction))
    fn = int(np.sum(truth & (~prediction)))

    def safe_div(a, b):
        return float(a / b) if b else np.nan

    sensitivity = safe_div(tp, tp + fn)
    specificity = safe_div(tn, tn + fp)

    return {
        "tp": tp,
        "tn": tn,
        "fp": fp,
        "fn": fn,
        "accuracy": safe_div(tp + tn, tp + tn + fp + fn),
        "sensitivity": sensitivity,
        "specificity": specificity,
        "fpr": safe_div(fp, fp + tn),
        "fnr": safe_div(fn, fn + tp),
        "ppv": safe_div(tp, tp + fp),
        "npv": safe_div(tn, tn + fn),
        "balanced_accuracy": (
            float((sensitivity + specificity) / 2)
            if not np.isnan(sensitivity) and not np.isnan(specificity)
            else np.nan
        ),
    }


def threshold_distance_band(p_vra):
    d = np.abs(np.asarray(p_vra, dtype=float) - DECISION_THRESHOLD)

    labels = np.empty(len(d), dtype=object)

    labels[d <= 0.05] = "d<=0.05"
    labels[(d > 0.05) & (d <= 0.10)] = "0.05<d<=0.10"
    labels[(d > 0.10) & (d <= 0.20)] = "0.10<d<=0.20"
    labels[d > 0.20] = "d>0.20"

    return labels


# ==============================================================================
# 13. PREDICTION FRAME
# ==============================================================================

def assemble_prediction_frame(
    source_df,
    model_name,
    outer_fold,
    test_name,
    prediction_raw,
):
    prediction_raw = np.asarray(prediction_raw, dtype=float)

    if not np.isfinite(prediction_raw).all():
        raise ValueError("Model generated non-finite predictions")
    prediction = np.clip(prediction_raw, 0.0, 1.0)
    clipped = prediction_raw != prediction

    ml_decision = prediction >= DECISION_THRESHOLD

    result = pd.DataFrame(
        {
            environment_id_col:
                source_df[environment_id_col].to_numpy(),
            dataset_id_col:
                source_df[dataset_id_col].to_numpy(),
            context_id_col:
                source_df[context_id_col].to_numpy(),
            fold_col:
                source_df[fold_col].to_numpy(),
            context_partition_col:
                source_df[context_partition_col].to_numpy(),
            "model": model_name,
            "outer_fold": outer_fold,
            "test_set": test_name,
            "p_vra":
                source_df[target_col].to_numpy(dtype=float),
            "prediction_raw":
                prediction_raw,
            "prediction":
                prediction,
            "prediction_was_clipped":
                clipped,
            "ml_recommend_vra":
                ml_decision,
            "bayesian_recommend_vra":
                source_df[bayesian_decision_col].to_numpy(dtype=bool),
            "true_vra_worthwhile":
                source_df[truth_decision_col].to_numpy(dtype=bool),
            "true_net_benefit": source_df["true_net_benefit"].to_numpy(dtype=float),
            "realized_net_benefit": source_df["realized_net_benefit"].to_numpy(dtype=float),
            "realized_vra_worthwhile": safe_bool(source_df["realized_vra_worthwhile"]).to_numpy(),
            "merb": source_df["merb"].to_numpy(dtype=float),
        }
    )

    result["target_threshold_distance"] = np.abs(
        result["p_vra"] - DECISION_THRESHOLD
    )

    result["threshold_distance_band"] = threshold_distance_band(
        result["p_vra"]
    )

    result["ml_truth_correct"] = (
        result["ml_recommend_vra"]
        == result["true_vra_worthwhile"]
    )

    result["bayesian_truth_correct"] = (
        result["bayesian_recommend_vra"]
        == result["true_vra_worthwhile"]
    )

    return result


# ==============================================================================
# 14. SUMMARIES
# ==============================================================================

def summarize_prediction_frame(pred_df):
    continuous = continuous_metrics(
        pred_df["p_vra"],
        pred_df["prediction"],
    )

    fidelity = binary_metrics(
        pred_df["bayesian_recommend_vra"],
        pred_df["ml_recommend_vra"],
    )

    truth = binary_metrics(
        pred_df["true_vra_worthwhile"],
        pred_df["ml_recommend_vra"],
    )

    ml_correct = pred_df["ml_truth_correct"].to_numpy(dtype=bool)
    bayes_correct = pred_df["bayesian_truth_correct"].to_numpy(dtype=bool)

    paired = {
        "both_correct": int(np.sum(ml_correct & bayes_correct)),
        "both_wrong": int(np.sum((~ml_correct) & (~bayes_correct))),
        "ml_only_correct": int(np.sum(ml_correct & (~bayes_correct))),
        "bayesian_only_correct": int(np.sum((~ml_correct) & bayes_correct)),
    }

    row = {
        "model": pred_df["model"].iloc[0],
        "outer_fold": int(pred_df["outer_fold"].iloc[0]),
        "test_set": pred_df["test_set"].iloc[0],
        "n": len(pred_df),
        "n_prediction_clipped": int(
            pred_df["prediction_was_clipped"].sum()
        ),
        "fraction_prediction_clipped": float(
            pred_df["prediction_was_clipped"].mean()
        ),
    }

    row.update({f"probability_{k}": v for k, v in continuous.items()})
    row.update({f"bayesian_fidelity_{k}": v for k, v in fidelity.items()})
    row.update({f"truth_validity_{k}": v for k, v in truth.items()})
    row.update({f"paired_{k}": v for k, v in paired.items()})
    # A policy-level comparison of MERB-adjusted realized benefit.
    # MERB is a decision hurdle, not necessarily a cash expense.
    # ML changes whether VRA is adopted; it does NOT optimize new nitrogen rates.
    margin = pred_df["realized_net_benefit"].to_numpy() - pred_df["merb"].to_numpy()
    ml = pred_df["ml_recommend_vra"].to_numpy(dtype=bool)
    bayes = pred_df["bayesian_recommend_vra"].to_numpy(dtype=bool)
    row["economic_ml_merb_adjusted_surplus"] = float(np.mean(np.where(ml, margin, 0.0)))
    row["economic_bayesian_merb_adjusted_surplus"] = float(np.mean(np.where(bayes, margin, 0.0)))
    row["economic_ml_minus_bayesian_merb_adjusted_surplus"] = float(np.mean((ml.astype(float) - bayes.astype(float)) * margin))
    row["economic_ml_vra_recommendation_rate"] = float(np.mean(ml))
    row["economic_bayesian_vra_recommendation_rate"] = float(np.mean(bayes))

    return row


def summarize_threshold_bands(pred_df):
    rows = []

    for band in [
        "d<=0.05",
        "0.05<d<=0.10",
        "0.10<d<=0.20",
        "d>0.20",
    ]:
        band_df = pred_df.loc[
            pred_df["threshold_distance_band"] == band
        ]

        if len(band_df) == 0:
            continue

        fidelity = binary_metrics(
            band_df["bayesian_recommend_vra"],
            band_df["ml_recommend_vra"],
        )

        truth = binary_metrics(
            band_df["true_vra_worthwhile"],
            band_df["ml_recommend_vra"],
        )

        rows.append(
            {
                "model": pred_df["model"].iloc[0],
                "outer_fold": int(pred_df["outer_fold"].iloc[0]),
                "test_set": pred_df["test_set"].iloc[0],
                "threshold_distance_band": band,
                "n": len(band_df),
                "mean_target_threshold_distance": float(
                    band_df["target_threshold_distance"].mean()
                ),
                "bayesian_fidelity_accuracy": fidelity["accuracy"],
                "bayesian_fidelity_sensitivity": fidelity["sensitivity"],
                "bayesian_fidelity_specificity": fidelity["specificity"],
                "truth_validity_accuracy": truth["accuracy"],
                "truth_validity_sensitivity": truth["sensitivity"],
                "truth_validity_specificity": truth["specificity"],
            }
        )

    return rows


# ==============================================================================
# 15. OUTER-FOLD PRODUCTION LOOP
# ==============================================================================

if args.mode == "smoke":
    print_header(f"SMOKE TEST — {args.smoke_model}")
    # Only development contexts, excluding environment fold 1.
    smoke_source = df.loc[(df["_context_partition_normalized"] == "development") &
                          (df[fold_col].astype(int) != 1)].copy()
    n_fit = min(args.smoke_train, len(smoke_source))
    if n_fit < 2:
        raise ValueError("Smoke training sample too small")
    smoke_fit = smoke_source.sample(n=n_fit, random_state=MASTER_SEED)
    smoke_test = df.loc[(df["_context_partition_normalized"] == "development") &
                        (df[fold_col].astype(int) == 1)].head(args.smoke_test)
    Xs = smoke_fit[predictor_columns].to_numpy(dtype=np.float32)
    ys = smoke_fit[target_col].to_numpy(dtype=np.float32)
    Xt = smoke_test[predictor_columns].to_numpy(dtype=np.float32)
    if args.smoke_model == "LinearRegression":
        smoke_model = build_linear_model()
    elif args.smoke_model == "XGBoost":
        smoke_model = build_xgb_model(XGB_PARAM_GRID[0], MASTER_SEED)
    elif args.smoke_model == "TabPFN":
        smoke_model = build_tabpfn_model()
    else:
        smoke_model = build_tabicl_model()
    start = time.perf_counter()
    smoke_model.fit(Xs, ys)
    fit_sec = time.perf_counter() - start
    preds = predict_in_batches(smoke_model, Xt, min(PREDICTION_BATCH_SIZE, len(Xt)))
    if len(preds) != len(Xt) or not np.isfinite(preds).all():
        raise RuntimeError("Smoke test produced invalid predictions")
    print(f"SMOKE PASS: train={n_fit:,}, test={len(Xt):,}, fit_sec={fit_sec:.1f}, "
          f"GPU peak MB={gpu_peak_mb():.1f}")
    print("A small smoke test does NOT prove full 76,800-row feasibility.")
    sys.exit(0)

# Configuration fingerprint prevents silent checkpoint reuse across changed inputs.
def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

fingerprint_data = {
    "feature_sha256": file_sha256(FEATURE_FILE),
    "dictionary_sha256": file_sha256(FEATURE_DICTIONARY_FILE),
    "models": ["LinearRegression", "XGBoost", "TabPFN", "TabICLv2"],
    "xgb_grid": XGB_PARAM_GRID,
    "seed": MASTER_SEED,
    "threshold": DECISION_THRESHOLD,
    "tabpfn_train_size": TABPFN_TRAIN_SIZE,
    "batch_size": PREDICTION_BATCH_SIZE,
    "versions": {k: environment_record[k] for k in ["scikit_learn", "xgboost", "tabpfn", "tabicl", "torch"]},
}
fingerprint = hashlib.sha256(json.dumps(fingerprint_data, sort_keys=True).encode()).hexdigest()
manifest_path = OUTPUT_DIR / "module07_run_fingerprint.json"
if manifest_path.exists():
    old = json.loads(manifest_path.read_text(encoding="utf-8"))
    if old.get("fingerprint") != fingerprint:
        raise RuntimeError("Existing production output uses different inputs/configuration. "
                           "Archive or move ML_Production before starting a new run.")
else:
    if any(PREDICTION_DIR.glob("*.parquet")) or any(MODEL_META_DIR.glob("*xgb_tuning.json")):
        raise RuntimeError("Existing checkpoints have no matching fingerprint; archive them first")
    manifest_path.write_text(json.dumps({"fingerprint": fingerprint, "configuration": fingerprint_data}, indent=2), encoding="utf-8")

all_metric_rows = []
all_threshold_rows = []
run_manifest = []

model_order = [
    "LinearRegression",
    "XGBoost",
    "TabPFN",
    "TabICLv2",
]

for outer_fold in EXPECTED_FOLDS:

    print_header(f"OUTER FOLD {outer_fold}")

    train_mask = (
        (df["_context_partition_normalized"] == "development")
        & (df[fold_col].astype(int) != outer_fold)
    )

    test_A_mask = (
        (df["_context_partition_normalized"] == "development")
        & (df[fold_col].astype(int) == outer_fold)
    )

    test_B_mask = (
        (df["_context_partition_normalized"] == "held_out")
        & (df[fold_col].astype(int) != outer_fold)
    )

    test_C_mask = (
        (df["_context_partition_normalized"] == "held_out")
        & (df[fold_col].astype(int) == outer_fold)
    )

    train_df = df.loc[train_mask].copy()

    test_sets = {
        "A_unseen_biology": df.loc[test_A_mask].copy(),
        "B_unseen_context": df.loc[test_B_mask].copy(),
        "C_unseen_biology_and_context": df.loc[test_C_mask].copy(),
    }

    if len(train_df) != 76_800 or any(len(test_sets[k]) != n for k, n in {
        "A_unseen_biology": 19_200,
        "B_unseen_context": 19_200,
        "C_unseen_biology_and_context": 4_800,
    }.items()):
        raise RuntimeError(f"Unexpected split sizes in outer fold {outer_fold}")
    print(
        f"Train rows: {len(train_df):,} | "
        f"Train environments: {train_df[environment_id_col].nunique():,}"
    )

    for test_name, test_df in test_sets.items():
        print(
            f"{test_name}: {len(test_df):,} rows | "
            f"{test_df[environment_id_col].nunique():,} environments"
        )

    X_train_full = train_df[
        predictor_columns
    ].to_numpy(dtype=np.float32)

    y_train_full = train_df[
        target_col
    ].to_numpy(dtype=np.float32)

    groups_train = train_df[
        environment_id_col
    ].to_numpy()

    # TabPFN balanced subset
    tabpfn_train_df = make_tabpfn_training_subset(
        train_df=train_df,
        dataset_col=dataset_id_col,
        context_col=context_id_col,
        desired_n=TABPFN_TRAIN_SIZE,
        seed=MASTER_SEED + outer_fold,
    )

    X_train_tabpfn = tabpfn_train_df[
        predictor_columns
    ].to_numpy(dtype=np.float32)

    y_train_tabpfn = tabpfn_train_df[
        target_col
    ].to_numpy(dtype=np.float32)

    subset_summary = {
        "outer_fold": outer_fold,
        "n_rows": len(tabpfn_train_df),
        "n_environments": int(
            tabpfn_train_df[environment_id_col].nunique()
        ),
        "n_datasets": int(
            tabpfn_train_df[dataset_id_col].nunique()
        ),
        "n_contexts": int(
            tabpfn_train_df[context_id_col].nunique()
        ),
    }

    with open(
        MODEL_META_DIR / f"fold_{outer_fold}_tabpfn_subset_summary.json",
        "w",
        encoding="utf-8",
    ) as f:
        json.dump(subset_summary, f, indent=2)

    print(
        "TabPFN balanced subset: "
        f"{subset_summary['n_rows']:,} rows | "
        f"{subset_summary['n_environments']} environments | "
        f"{subset_summary['n_datasets']} datasets | "
        f"{subset_summary['n_contexts']} contexts"
    )

    # XGBoost tuning
    xgb_meta_file = (
        MODEL_META_DIR / f"fold_{outer_fold}_xgb_tuning.json"
    )

    if xgb_meta_file.exists():
        with open(xgb_meta_file, "r", encoding="utf-8") as f:
            xgb_tuning_record = json.load(f)

        best_xgb_params = xgb_tuning_record["best_params"]
        print("Using existing XGBoost tuning record (fingerprint verified).")

    else:
        print("Tuning XGBoost with grouped biological-environment CV...")

        best_xgb_params, candidate_results = tune_xgboost(
            X_train=X_train_full,
            y_train=y_train_full,
            groups=groups_train,
            seed=MASTER_SEED + outer_fold,
        )

        xgb_tuning_record = {
            "outer_fold": outer_fold,
            "best_params": best_xgb_params,
            "candidate_results": candidate_results,
        }

        with open(xgb_meta_file, "w", encoding="utf-8") as f:
            json.dump(xgb_tuning_record, f, indent=2)

    print(f"Selected XGBoost parameters: {best_xgb_params}")

    for model_name in model_order:

        print_header(f"FOLD {outer_fold} — {model_name}")

        if model_name == "LinearRegression":
            model = build_linear_model()
            X_fit = X_train_full
            y_fit = y_train_full

        elif model_name == "XGBoost":
            model = build_xgb_model(
                params=best_xgb_params,
                seed=MASTER_SEED + outer_fold,
            )
            X_fit = X_train_full
            y_fit = y_train_full

        elif model_name == "TabPFN":
            model = build_tabpfn_model()
            X_fit = X_train_tabpfn
            y_fit = y_train_tabpfn

        elif model_name == "TabICLv2":
            model = build_tabicl_model()
            X_fit = X_train_full
            y_fit = y_train_full

        else:
            raise RuntimeError(f"Unknown model: {model_name}")

        checkpoint_files = {
            test_name:
                PREDICTION_DIR
                / (
                    f"fold_{outer_fold}"
                    f"__{model_name}"
                    f"__{test_name}.parquet"
                )
            for test_name in test_sets
        }

        all_exist = all(path.exists() for path in checkpoint_files.values())

        if all_exist:
            print("All prediction checkpoints exist; skipping fit.")

        else:
            reset_torch_memory()
            fit_start = time.perf_counter()

            try:
                model.fit(X_fit, y_fit)

                fit_elapsed = time.perf_counter() - fit_start

                print(f"Fit completed in {fit_elapsed:.1f} sec")

                for test_name, test_df in test_sets.items():

                    output_file = checkpoint_files[test_name]

                    if output_file.exists():
                        print(f"{test_name}: checkpoint exists; skipping.")
                        continue

                    X_test = test_df[
                        predictor_columns
                    ].to_numpy(dtype=np.float32)

                    pred_start = time.perf_counter()

                    if model_name in {"TabPFN", "TabICLv2"}:
                        pred_raw = predict_in_batches(
                            model,
                            X_test,
                            batch_size=PREDICTION_BATCH_SIZE,
                        )
                    else:
                        pred_raw = model.predict(X_test)

                    pred_elapsed = time.perf_counter() - pred_start

                    pred_frame = assemble_prediction_frame(
                        source_df=test_df,
                        model_name=model_name,
                        outer_fold=outer_fold,
                        test_name=test_name,
                        prediction_raw=pred_raw,
                    )

                    pred_frame.to_parquet(
                        output_file,
                        index=False,
                    )

                    print(
                        f"{test_name}: {len(test_df):,} predictions | "
                        f"{pred_elapsed:.1f} sec | saved {output_file.name}"
                    )

                run_manifest.append(
                    {
                        "outer_fold": outer_fold,
                        "model": model_name,
                        "status": "SUCCESS",
                        "training_rows": int(len(X_fit)),
                        "fit_elapsed_sec": float(fit_elapsed),
                        "gpu_peak_allocated_mb": float(gpu_peak_mb()),
                    }
                )

            except Exception as exc:
                error_text = f"{type(exc).__name__}: {exc}"

                print(f"FAILED: {error_text}")
                traceback.print_exc()

                run_manifest.append(
                    {
                        "outer_fold": outer_fold,
                        "model": model_name,
                        "status": "FAILED",
                        "training_rows": int(len(X_fit)),
                        "error": error_text,
                    }
                )

                pd.DataFrame(run_manifest).to_csv(
                    OUTPUT_DIR / "module07_run_manifest.csv",
                    index=False,
                )

                raise

            finally:
                del model
                gc.collect()
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()

        for test_name, output_file in checkpoint_files.items():
            pred_df = pd.read_parquet(output_file)

            all_metric_rows.append(
                summarize_prediction_frame(pred_df)
            )

            all_threshold_rows.extend(
                summarize_threshold_bands(pred_df)
            )

            del pred_df
            gc.collect()

    pd.DataFrame(all_metric_rows).to_csv(
        METRIC_DIR / "module07_metrics_by_fold_test_model.csv",
        index=False,
    )

    pd.DataFrame(all_threshold_rows).to_csv(
        METRIC_DIR / "module07_threshold_distance_metrics.csv",
        index=False,
    )

    pd.DataFrame(run_manifest).to_csv(
        OUTPUT_DIR / "module07_run_manifest.csv",
        index=False,
    )


# ==============================================================================
# 16. POOLED OUTER-FOLD METRICS
# ==============================================================================

print_header("AGGREGATING MODULE 07 RESULTS")
print("CAUTION: pooled Test B repeats held-out-context observations across four folds; "
      "it is a repeated-training-fit evaluation, not 96,000 independent observations.")

prediction_files = sorted(
    PREDICTION_DIR.glob("fold_*__*.parquet")
)

expected_prediction_files = (
    len(EXPECTED_FOLDS)
    * len(model_order)
    * 3
)

if len(prediction_files) != expected_prediction_files:
    raise RuntimeError(
        f"Expected {expected_prediction_files} prediction checkpoints, "
        f"found {len(prediction_files)}."
    )

aggregate_rows = []
aggregate_threshold_rows = []

for model_name in model_order:

    for test_name in [
        "A_unseen_biology",
        "B_unseen_context",
        "C_unseen_biology_and_context",
    ]:

        matching_files = [
            path
            for path in prediction_files
            if (
                f"__{model_name}__" in path.name
                and path.name.endswith(f"__{test_name}.parquet")
            )
        ]

        frames = [
            pd.read_parquet(path)
            for path in matching_files
        ]

        combined = pd.concat(frames, ignore_index=True)
        combined["outer_fold"] = 0

        aggregate_rows.append(
            summarize_prediction_frame(combined)
        )

        aggregate_threshold_rows.extend(
            summarize_threshold_bands(combined)
        )

        del frames
        del combined
        gc.collect()

aggregate_metrics = pd.DataFrame(aggregate_rows)
aggregate_threshold_metrics = pd.DataFrame(aggregate_threshold_rows)

aggregate_metrics.to_csv(
    METRIC_DIR / "module07_metrics_pooled_across_folds.csv",
    index=False,
)

aggregate_threshold_metrics.to_csv(
    METRIC_DIR / "module07_threshold_distance_metrics_pooled.csv",
    index=False,
)


# ==============================================================================
# 17. FINAL VALIDATION
# ==============================================================================

print_header("MODULE 07 FINAL VALIDATION")

validation = {
    "feature_rows_120000":
        len(df) == 120_000,

    "predictor_count_39":
        len(predictor_columns) == 39,

    "five_outer_folds":
        sorted(df[fold_col].astype(int).unique().tolist()) == EXPECTED_FOLDS,

    "prediction_checkpoint_count":
        len(prediction_files) == expected_prediction_files,

    "four_models_in_aggregate":
        set(aggregate_metrics["model"]) == set(model_order),

    "three_test_sets_in_aggregate":
        set(aggregate_metrics["test_set"])
        == {
            "A_unseen_biology",
            "B_unseen_context",
            "C_unseen_biology_and_context",
        },

    "aggregate_metric_rows_12":
        len(aggregate_metrics) == 12,

    "all_probability_predictions_bounded":
        True,
}

for path in prediction_files:
    check_df = pd.read_parquet(
        path,
        columns=["prediction"],
    )

    if not check_df["prediction"].between(0, 1).all():
        validation["all_probability_predictions_bounded"] = False
        break

validation_df = pd.DataFrame(
    {
        "validation_check": list(validation.keys()),
        "passed": list(validation.values()),
    }
)

validation_df.to_csv(
    OUTPUT_DIR / "module07_validation.csv",
    index=False,
)

print(validation_df.to_string(index=False))

if not all(validation.values()):
    raise RuntimeError(
        "One or more Module 07 validation checks failed."
    )


# ==============================================================================
# 18. FINAL SUMMARY
# ==============================================================================

print_header("MODULE 07 — POOLED METRICS")

display_columns = [
    "model",
    "test_set",
    "n",
    "probability_mae",
    "probability_rmse",
    "probability_r2",
    "probability_pearson_correlation",
    "bayesian_fidelity_accuracy",
    "truth_validity_accuracy",
    "truth_validity_sensitivity",
    "truth_validity_specificity",
    "paired_ml_only_correct",
    "paired_bayesian_only_correct",
]

print(
    aggregate_metrics[
        display_columns
    ].to_string(index=False)
)

print_header("MODULE 07 COMPLETED")

print(
    "Primary pooled metrics:\n"
    f"{METRIC_DIR / 'module07_metrics_pooled_across_folds.csv'}"
)

print(
    "\nFold-specific metrics:\n"
    f"{METRIC_DIR / 'module07_metrics_by_fold_test_model.csv'}"
)

print(
    "\nThreshold-distance metrics:\n"
    f"{METRIC_DIR / 'module07_threshold_distance_metrics_pooled.csv'}"
)

print(
    "\nPrediction checkpoints:\n"
    f"{PREDICTION_DIR}"
)

print(
    "\nValidation:\n"
    f"{OUTPUT_DIR / 'module07_validation.csv'}"
)
