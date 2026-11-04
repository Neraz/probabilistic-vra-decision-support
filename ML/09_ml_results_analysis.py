# ==============================================================================
# MODULE 09 — ML RESULTS ANALYSIS AND REPORTING
# ==============================================================================
# Reads frozen Module 07 outputs only. No model fitting or foundation-model
# inference occurs here.
#
# Main aims:
#   1. Probability fidelity to Bayesian p_vra
#   2. Fidelity to Bayesian recommendation at p_vra >= 0.80
#   3. Validity against simulation truth
#   4. Paired ML-vs-Bayesian correctness
#   5. Threshold-distance analysis
#   6. Fold-to-fold stability
#   7. Lightweight reporting tables and figures
#
# Test C (unseen biology + unseen decision context) is the primary
# generalization stress test.
# ============================================================================== 

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ==============================================================================
# 1. CONFIGURATION
# ==============================================================================

DECISION_THRESHOLD = 0.80

# Locate the repository automatically
PROJECT_DIR = Path(__file__).resolve().parent.parent

ML_ROOT = PROJECT_DIR / "Simulations" / "Output" / "ML_Surrogate"

MODULE07_DIR = ML_ROOT / "ML_Production"
PREDICTION_DIR = MODULE07_DIR / "Predictions"
MODULE07_METRIC_DIR = MODULE07_DIR / "Metrics"

OUTPUT_DIR = ML_ROOT / "ML_Analysis"
TABLE_DIR = OUTPUT_DIR / "Tables"
FIGURE_DIR = OUTPUT_DIR / "Figures"
DATA_DIR = OUTPUT_DIR / "Data"

# Validate frozen production inputs before creating any analysis outputs.
# No Module 07 checkpoint or existing Module 08 diagnostic is modified.


MODEL_ORDER = ["LinearRegression", "XGBoost", "TabPFN", "TabICLv2"]
TEST_ORDER = [
    "A_unseen_biology",
    "B_unseen_context",
    "C_unseen_biology_and_context",
]
TEST_LABELS = {
    "A_unseen_biology": "Test A: unseen biology",
    "B_unseen_context": "Test B: unseen decision context",
    "C_unseen_biology_and_context": "Test C: unseen biology + context",
}
PRIMARY_TEST = "C_unseen_biology_and_context"
THRESHOLD_BANDS = ["d<=0.05", "0.05<d<=0.10", "0.10<d<=0.20", "d>0.20"]


# ==============================================================================
# 2. UTILITIES
# ==============================================================================

def print_header(text: str) -> None:
    print("\n" + "=" * 80)
    print(text)
    print("=" * 80)


def safe_div(a, b):
    return float(a / b) if b else np.nan


def binary_metrics(truth, prediction):
    truth = np.asarray(truth, dtype=bool)
    prediction = np.asarray(prediction, dtype=bool)

    tp = int(np.sum(truth & prediction))
    tn = int(np.sum((~truth) & (~prediction)))
    fp = int(np.sum((~truth) & prediction))
    fn = int(np.sum(truth & (~prediction)))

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


def continuous_metrics(y_true, y_pred):
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    residual = y_pred - y_true

    mae = float(np.mean(np.abs(residual)))
    rmse = float(np.sqrt(np.mean(residual ** 2)))

    denom = np.sum((y_true - np.mean(y_true)) ** 2)
    r2 = float(1 - np.sum(residual ** 2) / denom) if denom > 0 else np.nan

    corr = (
        float(np.corrcoef(y_true, y_pred)[0, 1])
        if np.std(y_true) > 0 and np.std(y_pred) > 0
        else np.nan
    )

    X = np.column_stack([np.ones(len(y_pred)), y_pred])
    coef, _, _, _ = np.linalg.lstsq(X, y_true, rcond=None)

    return {
        "mae": mae,
        "rmse": rmse,
        "r2": r2,
        "pearson_correlation": corr,
        "calibration_intercept": float(coef[0]),
        "calibration_slope": float(coef[1]),
        "mean_error": float(np.mean(residual)),
    }


def threshold_band_from_target(p):
    d = np.abs(np.asarray(p, dtype=float) - DECISION_THRESHOLD)
    out = np.empty(len(d), dtype=object)
    out[d <= 0.05] = "d<=0.05"
    out[(d > 0.05) & (d <= 0.10)] = "0.05<d<=0.10"
    out[(d > 0.10) & (d <= 0.20)] = "0.10<d<=0.20"
    out[d > 0.20] = "d>0.20"
    return out


def stability_summary(series: pd.Series):
    x = pd.to_numeric(series, errors="coerce").dropna()
    return {
        "mean": float(x.mean()) if len(x) else np.nan,
        "sd": float(x.std(ddof=1)) if len(x) > 1 else 0.0,
        "min": float(x.min()) if len(x) else np.nan,
        "max": float(x.max()) if len(x) else np.nan,
    }


# ==============================================================================
# 3. VALIDATE MODULE 07 OUTPUTS
# ==============================================================================

print_header("MODULE 09 — VALIDATING FROZEN MODULE 07 OUTPUTS")

validation_file = MODULE07_DIR / "module07_validation.csv"
pooled_metric_file = MODULE07_METRIC_DIR / "module07_metrics_pooled_across_folds.csv"
fold_metric_file = MODULE07_METRIC_DIR / "module07_metrics_by_fold_test_model.csv"

for path in [validation_file, pooled_metric_file, fold_metric_file]:
    if not path.exists():
        raise FileNotFoundError(f"Required Module 07 output missing:\n{path}")

for p in [OUTPUT_DIR, TABLE_DIR, FIGURE_DIR, DATA_DIR]:
    p.mkdir(parents=True, exist_ok=True)

module07_validation = pd.read_csv(validation_file)
if not module07_validation["passed"].astype(str).str.strip().str.lower().eq("true").all():
    raise RuntimeError("Module 07 validation was not fully successful.")

prediction_files = sorted(PREDICTION_DIR.glob("fold_*__*.parquet"))
expected_prediction_files = 5 * len(MODEL_ORDER) * len(TEST_ORDER)

if len(prediction_files) != expected_prediction_files:
    raise RuntimeError(
        f"Expected {expected_prediction_files} prediction files, "
        f"found {len(prediction_files)}."
    )

print(f"Module 07 validation checks passed: {len(module07_validation):,}")
print(f"Prediction files found: {len(prediction_files):,}")


# ==============================================================================
# 4. LOAD FROZEN METRICS AND PREDICTIONS
# ==============================================================================

print_header("LOADING FROZEN MODULE 07 RESULTS")

pooled_metrics = pd.read_csv(pooled_metric_file)
fold_metrics = pd.read_csv(fold_metric_file)

frames = []
for i, path in enumerate(prediction_files, start=1):
    x = pd.read_parquet(path)
    required = {
        "model", "outer_fold", "test_set", "p_vra", "prediction",
        "prediction_raw", "prediction_was_clipped", "ml_recommend_vra",
        "bayesian_recommend_vra", "true_vra_worthwhile",
    }
    missing = required - set(x.columns)
    if missing:
        raise ValueError(f"{path.name} missing columns: {sorted(missing)}")
    frames.append(x)
    if i % 10 == 0:
        print(f"Loaded {i}/{len(prediction_files)} prediction files")

predictions = pd.concat(frames, ignore_index=True)
del frames

predictions["threshold_distance"] = np.abs(
    predictions["p_vra"] - DECISION_THRESHOLD
)
predictions["threshold_distance_band"] = threshold_band_from_target(
    predictions["p_vra"]
)
predictions["probability_error"] = predictions["prediction"] - predictions["p_vra"]
predictions["absolute_probability_error"] = np.abs(predictions["probability_error"])
predictions["ml_truth_correct"] = (
    predictions["ml_recommend_vra"] == predictions["true_vra_worthwhile"]
)
predictions["bayesian_truth_correct"] = (
    predictions["bayesian_recommend_vra"] == predictions["true_vra_worthwhile"]
)

print(f"Total prediction rows: {len(predictions):,}")


# ==============================================================================
# 5. PRIMARY PERFORMANCE TABLE
# ==============================================================================

print_header("BUILDING PRIMARY PERFORMANCE TABLE")

rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        d = predictions.loc[
            (predictions["model"] == model) & (predictions["test_set"] == test_set)
        ]

        prob = continuous_metrics(d["p_vra"], d["prediction"])
        bayes = binary_metrics(d["bayesian_recommend_vra"], d["ml_recommend_vra"])
        truth = binary_metrics(d["true_vra_worthwhile"], d["ml_recommend_vra"])

        row = {
            "model": model,
            "test_set": test_set,
            "test_label": TEST_LABELS[test_set],
            "n": len(d),
            "probability_mae": prob["mae"],
            "probability_rmse": prob["rmse"],
            "probability_r2": prob["r2"],
            "probability_pearson_correlation": prob["pearson_correlation"],
            "probability_calibration_intercept": prob["calibration_intercept"],
            "probability_calibration_slope": prob["calibration_slope"],
            "probability_mean_error": prob["mean_error"],
            "fraction_predictions_clipped": float(d["prediction_was_clipped"].mean()),
            "bayesian_agreement": bayes["accuracy"],
            "bayesian_sensitivity": bayes["sensitivity"],
            "bayesian_specificity": bayes["specificity"],
            "bayesian_fpr": bayes["fpr"],
            "bayesian_fnr": bayes["fnr"],
            "bayesian_ppv": bayes["ppv"],
            "bayesian_npv": bayes["npv"],
            "bayesian_balanced_accuracy": bayes["balanced_accuracy"],
            "truth_accuracy": truth["accuracy"],
            "truth_sensitivity": truth["sensitivity"],
            "truth_specificity": truth["specificity"],
            "truth_fpr": truth["fpr"],
            "truth_fnr": truth["fnr"],
            "truth_ppv": truth["ppv"],
            "truth_npv": truth["npv"],
            "truth_balanced_accuracy": truth["balanced_accuracy"],
        }
        rows.append(row)

performance = pd.DataFrame(rows)
performance.to_csv(TABLE_DIR / "module09_primary_performance_table.csv", index=False)

test_c = performance.loc[performance["test_set"] == PRIMARY_TEST].copy()
test_c.to_csv(TABLE_DIR / "module09_primary_test_C_table.csv", index=False)


# ==============================================================================
# 6. PAIRED ML-VERSUS-BAYESIAN CORRECTNESS
# ==============================================================================

print_header("BUILDING PAIRED CORRECTNESS TABLE")

paired_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        d = predictions.loc[
            (predictions["model"] == model) & (predictions["test_set"] == test_set)
        ]

        ml = d["ml_truth_correct"].to_numpy(dtype=bool)
        ba = d["bayesian_truth_correct"].to_numpy(dtype=bool)

        both_correct = int(np.sum(ml & ba))
        both_wrong = int(np.sum((~ml) & (~ba)))
        ml_only = int(np.sum(ml & (~ba)))
        bayes_only = int(np.sum((~ml) & ba))
        disagree = ml_only + bayes_only

        paired_rows.append({
            "model": model,
            "test_set": test_set,
            "n": len(d),
            "both_correct": both_correct,
            "both_wrong": both_wrong,
            "ml_only_correct": ml_only,
            "bayesian_only_correct": bayes_only,
            "correctness_disagreement": disagree,
            "ml_share_correct_when_disagree": safe_div(ml_only, disagree),
        })

paired = pd.DataFrame(paired_rows)
paired.to_csv(TABLE_DIR / "module09_paired_truth_correctness.csv", index=False)


# ==============================================================================
# 7. THRESHOLD-DISTANCE ANALYSIS
# ==============================================================================

print_header("BUILDING THRESHOLD-DISTANCE ANALYSIS")

threshold_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        for band in THRESHOLD_BANDS:
            d = predictions.loc[
                (predictions["model"] == model)
                & (predictions["test_set"] == test_set)
                & (predictions["threshold_distance_band"] == band)
            ]
            if len(d) == 0:
                continue

            prob = continuous_metrics(d["p_vra"], d["prediction"])
            bayes = binary_metrics(d["bayesian_recommend_vra"], d["ml_recommend_vra"])
            truth = binary_metrics(d["true_vra_worthwhile"], d["ml_recommend_vra"])

            threshold_rows.append({
                "model": model,
                "test_set": test_set,
                "threshold_distance_band": band,
                "n": len(d),
                "mean_target_threshold_distance": float(d["threshold_distance"].mean()),
                "probability_mae": prob["mae"],
                "probability_rmse": prob["rmse"],
                "bayesian_agreement": bayes["accuracy"],
                "bayesian_sensitivity": bayes["sensitivity"],
                "bayesian_specificity": bayes["specificity"],
                "truth_accuracy": truth["accuracy"],
                "truth_sensitivity": truth["sensitivity"],
                "truth_specificity": truth["specificity"],
            })

threshold_table = pd.DataFrame(threshold_rows)
threshold_table.to_csv(TABLE_DIR / "module09_threshold_distance_analysis.csv", index=False)


# ==============================================================================
# 8. FOLD-TO-FOLD STABILITY
# ==============================================================================

print_header("BUILDING FOLD-STABILITY TABLE")

stability_metrics = [
    "probability_mae",
    "probability_rmse",
    "probability_r2",
    "probability_pearson_correlation",
    "bayesian_fidelity_accuracy",
    "bayesian_fidelity_sensitivity",
    "bayesian_fidelity_specificity",
    "truth_validity_accuracy",
    "truth_validity_sensitivity",
    "truth_validity_specificity",
    "truth_validity_balanced_accuracy",
]

stability_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        d = fold_metrics.loc[
            (fold_metrics["model"] == model) & (fold_metrics["test_set"] == test_set)
        ]
        if len(d) != 5:
            raise RuntimeError(f"Expected 5 folds for {model}/{test_set}, found {len(d)}")

        for metric in stability_metrics:
            if metric not in d.columns:
                raise KeyError(f"Missing fold metric column: {metric}")
            s = stability_summary(d[metric])
            stability_rows.append({
                "model": model,
                "test_set": test_set,
                "metric": metric,
                **s,
            })

fold_stability = pd.DataFrame(stability_rows)
fold_stability.to_csv(TABLE_DIR / "module09_fold_stability_long.csv", index=False)

compact_metrics = [
    "probability_mae",
    "probability_rmse",
    "probability_r2",
    "bayesian_fidelity_accuracy",
    "truth_validity_sensitivity",
    "truth_validity_specificity",
]

compact_rows = []
for model in MODEL_ORDER:
    d = fold_metrics.loc[
        (fold_metrics["model"] == model) & (fold_metrics["test_set"] == PRIMARY_TEST)
    ]
    row = {"model": model}
    for metric in compact_metrics:
        s = stability_summary(d[metric])
        for stat, value in s.items():
            row[f"{metric}_{stat}"] = value
    compact_rows.append(row)

compact_stability = pd.DataFrame(compact_rows)
compact_stability.to_csv(TABLE_DIR / "module09_test_C_fold_stability.csv", index=False)


# ==============================================================================
# 9. CALIBRATION DATA
# ==============================================================================

print_header("BUILDING CALIBRATION DATA")

calibration_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        d = predictions.loc[
            (predictions["model"] == model) & (predictions["test_set"] == test_set)
        ].copy()

        d["calibration_bin"] = pd.qcut(
            d["prediction"], q=10, labels=False, duplicates="drop"
        )

        for bin_id, g in d.groupby("calibration_bin", dropna=True):
            calibration_rows.append({
                "model": model,
                "test_set": test_set,
                "calibration_bin": int(bin_id),
                "n": len(g),
                "mean_predicted_probability": float(g["prediction"].mean()),
                "mean_bayesian_target_probability": float(g["p_vra"].mean()),
                "mean_true_worthwhile_fraction": float(g["true_vra_worthwhile"].mean()),
            })

calibration = pd.DataFrame(calibration_rows)
calibration.to_csv(DATA_DIR / "module09_calibration_curve_data.csv", index=False)


# ==============================================================================
# 10. ERROR DISTRIBUTION SUMMARY
# ==============================================================================

print_header("BUILDING ERROR-DISTRIBUTION SUMMARY")

error_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        d = predictions.loc[
            (predictions["model"] == model) & (predictions["test_set"] == test_set)
        ]
        ae = d["absolute_probability_error"]
        error_rows.append({
            "model": model,
            "test_set": test_set,
            "n": len(d),
            "mean_error": float(d["probability_error"].mean()),
            "median_error": float(d["probability_error"].median()),
            "mean_absolute_error": float(ae.mean()),
            "q50_absolute_error": float(ae.quantile(0.50)),
            "q75_absolute_error": float(ae.quantile(0.75)),
            "q90_absolute_error": float(ae.quantile(0.90)),
            "q95_absolute_error": float(ae.quantile(0.95)),
            "q99_absolute_error": float(ae.quantile(0.99)),
            "fraction_abs_error_gt_0_05": float((ae > 0.05).mean()),
            "fraction_abs_error_gt_0_10": float((ae > 0.10).mean()),
            "fraction_abs_error_gt_0_20": float((ae > 0.20).mean()),
        })

error_summary = pd.DataFrame(error_rows)
error_summary.to_csv(TABLE_DIR / "module09_probability_error_distribution.csv", index=False)


# ==============================================================================
# 11. MODEL RANKINGS
# ==============================================================================

print_header("BUILDING MODEL RANKINGS")

ranking_specs = {
    "probability_mae": True,
    "probability_rmse": True,
    "probability_r2": False,
    "probability_pearson_correlation": False,
    "bayesian_agreement": False,
    "truth_accuracy": False,
    "truth_sensitivity": False,
    "truth_specificity": False,
    "truth_balanced_accuracy": False,
}

ranking_rows = []
for test_set in TEST_ORDER:
    d = performance.loc[performance["test_set"] == test_set].copy()
    for metric, lower_better in ranking_specs.items():
        ds = d.sort_values(metric, ascending=lower_better)
        for rank, (_, row) in enumerate(ds.iterrows(), start=1):
            ranking_rows.append({
                "test_set": test_set,
                "metric": metric,
                "rank": rank,
                "model": row["model"],
                "value": row[metric],
            })

rankings = pd.DataFrame(ranking_rows)
rankings.to_csv(TABLE_DIR / "module09_model_rankings.csv", index=False)


# ==============================================================================
# 12. LIGHTWEIGHT FIGURES
# ==============================================================================

print_header("CREATING LIGHTWEIGHT FIGURES")

x = np.arange(len(MODEL_ORDER))
width = 0.22

# Figure 1: RMSE across tests
fig, ax = plt.subplots(figsize=(9, 5))
for i, test_set in enumerate(TEST_ORDER):
    d = performance.loc[performance["test_set"] == test_set].set_index("model").loc[MODEL_ORDER]
    ax.bar(x + (i - 1) * width, d["probability_rmse"], width=width, label=TEST_LABELS[test_set])
ax.set_xticks(x)
ax.set_xticklabels(MODEL_ORDER)
ax.set_ylabel("RMSE for Bayesian p(VRA)")
ax.set_xlabel("Model")
ax.set_title("Surrogate probability fidelity across generalization tests")
ax.legend()
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_probability_rmse_by_test.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# Figure 2: Bayesian decision agreement across tests
fig, ax = plt.subplots(figsize=(9, 5))
for i, test_set in enumerate(TEST_ORDER):
    d = performance.loc[performance["test_set"] == test_set].set_index("model").loc[MODEL_ORDER]
    ax.bar(x + (i - 1) * width, d["bayesian_agreement"], width=width, label=TEST_LABELS[test_set])
ax.set_xticks(x)
ax.set_xticklabels(MODEL_ORDER)
ax.set_ylabel("Agreement with Bayesian decision")
ax.set_xlabel("Model")
ax.set_ylim(0, 1)
ax.set_title("Decision fidelity to Bayesian recommendation")
ax.legend()
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_bayesian_decision_agreement.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# Figure 3: Test C truth sensitivity and specificity
fig, ax = plt.subplots(figsize=(9, 5))
d = test_c.set_index("model").loc[MODEL_ORDER]
ax.bar(x - width / 2, d["truth_sensitivity"], width=width, label="Sensitivity")
ax.bar(x + width / 2, d["truth_specificity"], width=width, label="Specificity")
ax.set_xticks(x)
ax.set_xticklabels(MODEL_ORDER)
ax.set_ylabel("Performance against simulation truth")
ax.set_xlabel("Model")
ax.set_ylim(0, 1)
ax.set_title("Test C: validity against simulation truth")
ax.legend()
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_test_C_truth_sensitivity_specificity.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# Figure 4: Test C calibration to Bayesian p_vra
fig, ax = plt.subplots(figsize=(7, 7))
for model in MODEL_ORDER:
    d = calibration.loc[
        (calibration["model"] == model) & (calibration["test_set"] == PRIMARY_TEST)
    ].sort_values("mean_predicted_probability")
    ax.plot(
        d["mean_predicted_probability"],
        d["mean_bayesian_target_probability"],
        marker="o",
        label=model,
    )
ax.plot([0, 1], [0, 1], linestyle="--", label="Ideal calibration")
ax.set_xlabel("Mean ML-predicted p(VRA)")
ax.set_ylabel("Mean Bayesian p(VRA)")
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.set_title("Test C: surrogate calibration to Bayesian probability")
ax.legend()
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_test_C_calibration.png", dpi=300, bbox_inches="tight")
plt.close(fig)

# Figure 5: Test C agreement by threshold distance
fig, ax = plt.subplots(figsize=(9, 5))
band_x = np.arange(len(THRESHOLD_BANDS))
for model in MODEL_ORDER:
    d = threshold_table.loc[
        (threshold_table["model"] == model) & (threshold_table["test_set"] == PRIMARY_TEST)
    ].set_index("threshold_distance_band").reindex(THRESHOLD_BANDS)
    ax.plot(band_x, d["bayesian_agreement"], marker="o", label=model)
ax.set_xticks(band_x)
ax.set_xticklabels(THRESHOLD_BANDS)
ax.set_ylabel("Agreement with Bayesian decision")
ax.set_xlabel("Distance of Bayesian p(VRA) from 0.80 threshold")
ax.set_ylim(0, 1)
ax.set_title("Test C: decision fidelity by threshold proximity")
ax.legend()
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_test_C_threshold_distance_agreement.png", dpi=300, bbox_inches="tight")
plt.close(fig)



# ==============================================================================
# 12A. EXTENDED THRESHOLD DIAGNOSTICS — NO MODEL FITTING
# ==============================================================================

print_header("MODULE 09 — THRESHOLD-SPECIFIC ERROR DIAGNOSTICS")

# Each case has a known Bayesian target. These are conditional diagnostics,
# NOT uncertainty intervals or calibration of Bayesian posterior probabilities.
# The signed error is ML prediction minus Bayesian target.
# Group membership is defined by the BAYESIAN target, never the ML prediction.

SIDE_BANDS = [
    ("below_0.70", -np.inf, 0.70),
    ("0.70_to_0.75", 0.70, 0.75),
    ("0.75_to_0.80", 0.75, 0.80),
    ("0.80_to_0.85", 0.80, 0.85),
    ("0.85_to_0.90", 0.85, 0.90),
    ("above_0.90", 0.90, np.inf),
]

extended_rows = []
confusion_rows = []
for model in MODEL_ORDER:
    for test_set in TEST_ORDER:
        subset = predictions.loc[(predictions.model == model) &
                                 (predictions.test_set == test_set)]
        for band, lo, hi in SIDE_BANDS:
            # 0.80 belongs to the recommending side (>= 0.80).
            if lo == -np.inf:
                mask = subset.p_vra < hi
            elif hi == np.inf:
                mask = subset.p_vra >= lo
            else:
                mask = (subset.p_vra >= lo) & (subset.p_vra < hi)
            d = subset.loc[mask]
            if d.empty:
                continue
            error = d.probability_error.to_numpy(float)
            ml = d.ml_recommend_vra.to_numpy(bool)
            bay = d.bayesian_recommend_vra.to_numpy(bool)
            extended_rows.append({
                "model": model, "test_set": test_set, "target_band": band,
                "n": len(d), "mean_target": d.p_vra.mean(),
                "mean_prediction": d.prediction.mean(),
                "mean_signed_error": error.mean(),
                "median_signed_error": np.median(error),
                "mae": np.abs(error).mean(),
                "rmse": np.sqrt(np.mean(error**2)),
                "q90_absolute_error": np.quantile(np.abs(error), .90),
                "agreement": np.mean(ml == bay),
                "false_positive_count": int(np.sum(ml & ~bay)),
                "false_negative_count": int(np.sum(~ml & bay)),
                "disagreement_count": int(np.sum(ml != bay)),
            })
        for band in THRESHOLD_BANDS:
            d = subset.loc[subset.threshold_distance_band == band]
            if d.empty:
                continue
            ml = d.ml_recommend_vra.to_numpy(bool)
            bay = d.bayesian_recommend_vra.to_numpy(bool)
            confusion_rows.append({
                "model": model, "test_set": test_set, "distance_band": band,
                "n": len(d), "agreement": float(np.mean(ml == bay)),
                "false_positive": int(np.sum(ml & ~bay)),
                "false_negative": int(np.sum(~ml & bay)),
                "disagreements": int(np.sum(ml != bay)),
                "mean_signed_error": float(d.probability_error.mean()),
                "mae": float(d.absolute_probability_error.mean()),
            })

extended = pd.DataFrame(extended_rows)
confusion = pd.DataFrame(confusion_rows)
extended.to_csv(TABLE_DIR / "module09_threshold_side_diagnostics.csv", index=False)
confusion.to_csv(TABLE_DIR / "module09_threshold_disagreement_types.csv", index=False)

# Decision disagreement is compared to a Bayesian recommendation, not truth.
# Report conditional disagreement rates and counts separately.
fig, axes = plt.subplots(1, 2, figsize=(12, 4.7))
for model in MODEL_ORDER:
    d = extended.loc[(extended.model == model) &
                     (extended.test_set == PRIMARY_TEST)].set_index("target_band")
    d = d.reindex([x[0] for x in SIDE_BANDS])
    axes[0].plot(range(len(d)), d.mae, marker="o", label=model)
    axes[1].plot(range(len(d)), 100 * (1 - d.agreement), marker="o", label=model)
for ax in axes:
    ax.set_xticks(range(len(SIDE_BANDS)))
    ax.set_xticklabels([x[0].replace("_", " ") for x in SIDE_BANDS],
                       rotation=35, ha="right")
    ax.grid(axis="y", alpha=.2)
axes[0].set_ylabel("Mean absolute probability error")
axes[1].set_ylabel("Disagreement with Bayesian decision (%)")
axes[0].set_title("A. Probability approximation error")
axes[1].set_title("B. Decision disagreement")
axes[1].legend(loc="best", fontsize=8)
fig.tight_layout()
fig.savefig(FIGURE_DIR / "modul09_test_C_threshold_error_and_disagreement.png", dpi=300)
fig.savefig(FIGURE_DIR / "module09_test_C_threshold_error_and_disagreement.pdf")
plt.close(fig)

# ==============================================================================
# 12B. EXPLORATORY OUTER-FOLD-HELD-OUT RESIDUAL INTERVALS
# ==============================================================================

print_header("MODULE 09 — EXPLORATORY RESIDUAL INTERVALS")

# This is NOT a formal conformal guarantee. Four folds' out-of-sample residuals
# set a symmetric interval radius; the fifth fold is evaluated separately.
# Cross-fold model training sets overlap and the contexts are shared, so the
# exchangeability assumptions needed for guaranteed coverage are not established.
# Intervals concern the ML approximation of Bayesian p_vra, NOT posterior
# uncertainty about the true profitability of VRA.
# No residuals from the evaluated outer fold enter its interval radius.

INTERVAL_LEVELS = (0.80, 0.90, 0.95)
interval_rows = []
for model in MODEL_ORDER:
    dmodel = predictions.loc[(predictions.model == model) &
                             (predictions.test_set == PRIMARY_TEST)]
    folds = sorted(dmodel.outer_fold.unique())
    if len(folds) != 5:
        raise RuntimeError(f"Expected five Test C folds for {model}")
    for fold in folds:
        cal = dmodel.loc[dmodel.outer_fold != fold]
        ev = dmodel.loc[dmodel.outer_fold == fold]
        residuals = np.abs(cal.prediction.to_numpy(float) - cal.p_vra.to_numpy(float))
        pred = ev.prediction.to_numpy(float)
        target = ev.p_vra.to_numpy(float)
        for level in INTERVAL_LEVELS:
            # Descriptive empirical quantile; not labeled conformal.
            radius = float(np.quantile(residuals, level))
            lower = np.maximum(0, pred - radius)
            upper = np.minimum(1, pred + radius)
            covered = (target >= lower) & (target <= upper)
            crosses = (lower < DECISION_THRESHOLD) & (upper >= DECISION_THRESHOLD)
            for group, mask in [
                ("all", np.ones(len(ev), dtype=bool)),
                ("target_within_0.05", np.abs(target - DECISION_THRESHOLD) <= .05),
                ("target_within_0.10", np.abs(target - DECISION_THRESHOLD) <= .10),
                ("target_more_than_0.20", np.abs(target - DECISION_THRESHOLD) > .20),
            ]:
                if not mask.any():
                    continue
                interval_rows.append({
                    "model": model, "test_set": PRIMARY_TEST,
                    "evaluation_outer_fold": int(fold), "nominal_level": level,
                    "group": group, "n": int(mask.sum()),
                    "calibration_n": len(cal), "radius": radius,
                    "empirical_coverage": float(covered[mask].mean()),
                    "mean_interval_width": float((upper[mask] - lower[mask]).mean()),
                    "fraction_intervals_crossing_0_80": float(crosses[mask].mean()),
                })

intervals = pd.DataFrame(interval_rows)
intervals.to_csv(TABLE_DIR / "module09_exploratory_interval_by_fold.csv", index=False)
interval_summary = (intervals.groupby(["model", "nominal_level", "group"])
                    .apply(lambda g: pd.Series({
                        "n_evaluated": int(g.n.sum()),
                        "empirical_coverage": np.average(g.empirical_coverage, weights=g.n),
                        "mean_interval_width": np.average(g.mean_interval_width, weights=g.n),
                        "fraction_crossing_threshold": np.average(
                            g.fraction_intervals_crossing_0_80, weights=g.n),
                        "min_fold_coverage": g.empirical_coverage.min(),
                        "max_fold_coverage": g.empirical_coverage.max(),
                    })).reset_index())
interval_summary.to_csv(TABLE_DIR / "module09_exploratory_interval_summary.csv", index=False)

fig, ax = plt.subplots(figsize=(7.5, 5))
for model in MODEL_ORDER:
    d = interval_summary.loc[(interval_summary.model == model) &
                             (interval_summary.group == "all")].sort_values("nominal_level")
    ax.plot(d.nominal_level, d.empirical_coverage, marker="o", label=model)
ax.plot([.75, 1], [.75, 1], linestyle="--", color="black", linewidth=1,
        label="Nominal = empirical")
ax.set(xlabel="Nominal interval level", ylabel="Empirical coverage in held-out fold",
       xlim=(.77, .98), ylim=(0, 1.01))
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(FIGURE_DIR / "module09_exploratory_interval_coverage.png", dpi=300)
fig.savefig(FIGURE_DIR / "module09_exploratory_interval_coverage.pdf")
plt.close(fig)

# Validation of extension: the six target-side bands partition each model/test.
for (model, test_set), g in extended.groupby(["model", "test_set"]):
    expected = int(((predictions.model == model) &
                    (predictions.test_set == test_set)).sum())
    if g.n.sum() != expected:
        raise AssertionError(f"Side bands do not partition {model}/{test_set}")
for (model, level), g in intervals.loc[intervals.group == "all"].groupby(
        ["model", "nominal_level"]):
    if g.n.sum() != 24000 or len(g) != 5:
        raise AssertionError(f"Interval evaluation count mismatch: {model}/{level}")

# ==============================================================================
# 13. FINAL VALIDATION
# ==============================================================================

print_header("MODULE 09 FINAL VALIDATION")

validation = {
    "module07_validation_all_passed": bool(module07_validation["passed"].astype(str).str.strip().str.lower().eq("true").all()),
    "prediction_file_count_60": len(prediction_files) == 60,
    "four_models_present": set(predictions["model"].unique()) == set(MODEL_ORDER),
    "three_test_sets_present": set(predictions["test_set"].unique()) == set(TEST_ORDER),
    "five_outer_folds_present": sorted(predictions["outer_fold"].astype(int).unique().tolist()) == [1, 2, 3, 4, 5],
    "primary_performance_rows_12": len(performance) == 12,
    "test_C_rows_4": len(test_c) == 4,
    "threshold_side_rows_present": len(extended) > 0,
    "exploratory_interval_rows_present": len(intervals) > 0,
    "paired_rows_12": len(paired) == 12,
    "predictions_bounded_0_1": bool(predictions["prediction"].between(0, 1).all()),
    "targets_bounded_0_1": bool(predictions["p_vra"].between(0, 1).all()),
}

validation_df = pd.DataFrame({
    "validation_check": list(validation.keys()),
    "passed": list(validation.values()),
})
validation_df.to_csv(OUTPUT_DIR / "module09_validation.csv", index=False)
print(validation_df.to_string(index=False))

if not all(validation.values()):
    raise RuntimeError("One or more Module 09 validation checks failed.")


# ==============================================================================
# 14. METADATA AND CONSOLE SUMMARY
# ==============================================================================

metadata = {
    "decision_threshold": DECISION_THRESHOLD,
    "primary_test": PRIMARY_TEST,
    "models": MODEL_ORDER,
    "tests": TEST_ORDER,
    "prediction_file_count": len(prediction_files),
    "total_prediction_rows_loaded": int(len(predictions)),
    "output_directory": str(OUTPUT_DIR),
    "interval_warning": "Descriptive held-out-fold residual intervals only; no formal coverage guarantee.",
}

with open(OUTPUT_DIR / "module09_analysis_metadata.json", "w", encoding="utf-8") as f:
    json.dump(metadata, f, indent=2)

print_header("MODULE 09 — PRIMARY TEST C SUMMARY")
summary_cols = [
    "model",
    "probability_mae",
    "probability_rmse",
    "probability_r2",
    "probability_pearson_correlation",
    "bayesian_agreement",
    "truth_accuracy",
    "truth_sensitivity",
    "truth_specificity",
    "truth_balanced_accuracy",
]
print(test_c[summary_cols].to_string(index=False))

print_header("MODULE 09 COMPLETED")
print("Primary performance table:")
print(TABLE_DIR / "module09_primary_performance_table.csv")
print("\nPrimary Test C table:")
print(TABLE_DIR / "module09_primary_test_C_table.csv")
print("\nFold stability:")
print(TABLE_DIR / "module09_test_C_fold_stability.csv")
print("\nThreshold-distance analysis:")
print(TABLE_DIR / "module09_threshold_distance_analysis.csv")
print("\nPaired ML vs Bayesian correctness:")
print(TABLE_DIR / "module09_paired_truth_correctness.csv")
print("\nCalibration data:")
print(DATA_DIR / "module09_calibration_curve_data.csv")
print("\nFigures:")
print(FIGURE_DIR)
print("\nExtended threshold diagnostics:")
print(TABLE_DIR / "module09_threshold_side_diagnostics.csv")
print("\nExploratory uncertainty diagnostics:")
print(TABLE_DIR / "module09_exploratory_interval_summary.csv")
print("\nValidation:")
print(OUTPUT_DIR / "module09_validation.csv")
