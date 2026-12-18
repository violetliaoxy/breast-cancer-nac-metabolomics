#!/usr/bin/env python3
"""Develop and validate the four-metabolite non-pCR model from Supplementary Table S2."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression, LogisticRegressionCV
from sklearn.metrics import (average_precision_score, brier_score_loss, confusion_matrix,
                             roc_auc_score, roc_curve)
from sklearn.model_selection import (GridSearchCV, RepeatedStratifiedKFold,
                                     StratifiedKFold, train_test_split)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


SEED = 20260411
CANDIDATES = ["Adipic_acid_umolL", "Suberic_acid_umolL", "Azelaic_acid_umolL",
              "Sebacic_acid_umolL", "Dodecanedioic_acid_umolL"]


def read_cohort(path):
    # Table S2 may include a title row above the column names.
    raw = pd.read_excel(path, sheet_name="Cohort_Data", header=None)
    headers = raw.index[raw.iloc[:, 0] == "Sample_ID"]
    if len(headers) != 1:
        raise ValueError("Expected one Sample_ID header in Cohort_Data.")
    table = raw.iloc[headers[0] + 1:].set_axis(raw.iloc[headers[0]], axis=1)
    table = table.set_index("Sample_ID", verify_integrity=True)
    # Restore the order before the randomized split, even if Excel sorted the rows.
    ids = [f"S{i}" for i in range(1, 615)]
    if set(table.index) != set(ids):
        raise ValueError("Expected the 614 distinct study IDs in Table S2.")
    table = table.loc[ids]
    y = table["NAC_Response"].map({"pCR": 0, "non-pCR": 1})
    if y.isna().any():
        raise ValueError("NAC_Response must be pCR or non-pCR.")
    x = table[CANDIDATES].astype(float)
    if (x <= 0).any().any() or np.isinf(x).any().any():
        raise ValueError("Observed concentrations must be finite and positive.")
    train, valid = train_test_split(np.arange(len(y)), test_size=0.30,
                                    stratify=y, random_state=SEED)
    if not (table.Split_Set.iloc[train].eq("train").all() and
            table.Split_Set.iloc[valid].eq("validation").all()):
        raise ValueError("The seeded split disagrees with Split_Set in Table S2.")
    return np.log2(x), y.to_numpy(), train, valid


def select_panel(x, y):
    """Rank five candidates once in the development sample before ridge tuning."""
    scaled = make_pipeline(SimpleImputer(strategy="median"), StandardScaler()).fit_transform(x)
    ranking = pd.DataFrame(index=x.columns)
    for penalty, solver in [("l1", "liblinear"), ("elasticnet", "saga")]:
        coefficients = []
        for seed in range(SEED, SEED + 50):
            cv = StratifiedKFold(5, shuffle=True, random_state=seed)
            fit = LogisticRegressionCV(
                Cs=np.logspace(-2, 2, 25), cv=cv, scoring="roc_auc",
                solver=solver, penalty=penalty, random_state=seed, max_iter=5000,
                l1_ratios=[0.5] if penalty == "elasticnet" else None,
            ).fit(scaled, y)
            coefficients.append(fit.coef_[0])
        ranking[penalty + "_frequency"] = (np.abs(coefficients) > 1e-8).mean(axis=0)
        ranking[penalty + "_mean_coef"] = np.mean(coefficients, axis=0)
    ranking["frequency"] = ranking[["l1_frequency", "elasticnet_frequency"]].mean(axis=1)
    ranking["magnitude"] = ranking[["l1_mean_coef", "elasticnet_mean_coef"]].abs().mean(axis=1)
    ranking = ranking.rename_axis("feature").reset_index().sort_values(
        ["frequency", "magnitude", "feature"], ascending=[False, False, True])
    ranking["selected"] = np.arange(len(ranking)) < 4
    return ranking


def tune_ridge(x, y, cv):
    pipeline = make_pipeline(
        SimpleImputer(strategy="median"), StandardScaler(),
        LogisticRegression(penalty="l2", solver="liblinear", max_iter=5000, random_state=SEED))
    grid = {"logisticregression__C": np.logspace(-2, 1, 7)}
    search = GridSearchCV(pipeline, grid, cv=cv, scoring="roc_auc", refit=True)
    return search.fit(x, y).best_estimator_


def train_model(x, y):
    """Estimate the cutoff from repeated out-of-fold probabilities on the selected panel."""
    outer = RepeatedStratifiedKFold(n_splits=5, n_repeats=30, random_state=SEED)
    inner = StratifiedKFold(5, shuffle=True, random_state=SEED)
    predictions = np.full((len(y), 30), np.nan)
    for fold, (train, test) in enumerate(outer.split(x, y)):
        fit = tune_ridge(x.iloc[train], y[train], inner)
        predictions[test, fold // 5] = fit.predict_proba(x.iloc[test])[:, 1]
    oof = predictions.mean(axis=1)
    fpr, tpr, cutoffs = roc_curve(y, oof)
    finite = np.isfinite(cutoffs)
    cutoff = cutoffs[finite][np.argmax((tpr - fpr)[finite])]
    final_cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED)
    return tune_ridge(x, y, final_cv), oof, cutoff


def metrics(y, p, cutoff):
    tn, fp, fn, tp = confusion_matrix(y, p >= cutoff, labels=[0, 1]).ravel()
    # Calibration is evaluated on the original predictions, without updating them.
    q = np.clip(p, 1e-6, 1 - 1e-6)
    design = sm.add_constant(np.log(q / (1 - q)))
    calibration = sm.GLM(y, design, family=sm.families.Binomial()).fit()
    if not calibration.converged:
        raise RuntimeError("Calibration model did not converge.")
    return dict(roc_auc=roc_auc_score(y, p), average_precision=average_precision_score(y, p),
                brier=brier_score_loss(y, p), accuracy=(tp + tn) / len(y),
                sensitivity=tp / (tp + fn), specificity=tn / (tn + fp),
                ppv=tp / (tp + fp), npv=tn / (tn + fn), f1=2 * tp / (2 * tp + fp + fn),
                calibration_intercept=calibration.params[0], calibration_slope=calibration.params[1])


def validation_intervals(y, p, cutoff):
    rng = np.random.default_rng(SEED)
    estimates = []
    for _ in range(1000):
        idx = rng.integers(0, len(y), len(y))
        if np.unique(y[idx]).size == 2:
            estimates.append(metrics(y[idx], p[idx], cutoff))
    intervals = pd.DataFrame(estimates).quantile([0.025, 0.975]).T
    intervals.columns = ["ci_low", "ci_high"]
    return intervals


def decision_curve(y, p):
    thresholds = np.arange(0.05, 0.81, 0.01)
    positive = p[:, None] >= thresholds
    odds = thresholds / (1 - thresholds)
    benefit = (y[:, None] - (1 - y[:, None]) * odds) * positive
    return pd.DataFrame({"threshold": thresholds, "model": benefit.mean(axis=0),
                         "treat_all": y.mean() - (1 - y.mean()) * odds, "treat_none": 0.0})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Supplementary Table S2.xlsx")
    parser.add_argument("--output", type=Path, required=True, help="New directory for local results")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a new output directory.")
    x, y, train, valid = read_cohort(args.input)
    print("Selecting features in the training set...", flush=True)
    ranking = select_panel(x.iloc[train], y[train])
    panel = ranking.loc[ranking.selected, "feature"].tolist()
    print("Tuning the ridge model and deriving the cutoff...", flush=True)
    fit, oof, cutoff = train_model(x.iloc[train][panel], y[train])
    holdout = fit.predict_proba(x.iloc[valid][panel])[:, 1]
    performance = pd.DataFrame({"training_oof": metrics(y[train], oof, cutoff),
                                "validation": metrics(y[valid], holdout, cutoff)})
    performance = performance.join(validation_intervals(y[valid], holdout, cutoff))
    imputer, scaler, ridge = fit.steps[0][1], fit.steps[1][1], fit.steps[2][1]
    coefficients = pd.DataFrame({
        "feature": panel, "median_train": imputer.statistics_, "mean_train": scaler.mean_,
        "sd_train": scaler.scale_, "coef_standardized": ridge.coef_[0],
        "intercept_standardized": ridge.intercept_[0], "C": ridge.C, "cutoff": cutoff})
    args.output.mkdir(parents=True)
    ranking.to_csv(args.output / "selection.csv", index=False)
    coefficients.to_csv(args.output / "coefficients.csv", index=False)
    performance.to_csv(args.output / "performance.csv", index_label="metric")
    decision_curve(y[valid], holdout).to_csv(args.output / "decision_curve.csv", index=False)
    for name, indices, probs in [("training_oof", train, oof), ("validation", valid, holdout)]:
        pd.DataFrame({"Sample_ID": x.index[indices], "probability": probs}).to_csv(
            args.output / (name + ".csv"), index=False)
    print(performance.round(4))


if __name__ == "__main__":
    main()
