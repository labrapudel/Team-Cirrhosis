"""Compare fixed Random Forest and RBF-SVM models using the E0–E3 cohorts."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import balanced_accuracy_score, roc_auc_score, roc_curve
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/processed"
OUT = ROOT / "results/ml"
SEED = 42


def read_cohort(folder, matrix_name, metadata_name, panel):
    directory = DATA / "ml" / folder
    matrix = pd.read_csv(directory / matrix_name).set_index("sample_id", verify_integrity=True)
    metadata = pd.read_csv(directory / metadata_name).set_index("sample_id", verify_integrity=True)
    if set(matrix.index) != set(metadata.index) or set(matrix.columns) != set(panel):
        raise ValueError(f"{folder}: sample IDs or genes do not match")
    metadata = metadata.loc[matrix.index]
    values = matrix.loc[:, panel].to_numpy(dtype=float)
    if not np.isfinite(values).all() or set(metadata.label) != {0, 1}:
        raise ValueError(f"{folder}: invalid expression or labels")
    return values, metadata


def score(model, matrix):
    if isinstance(model[-1], SVC):
        return model.decision_function(matrix)
    return model.predict_proba(matrix)[:, 1]


def main():
    panel = pd.read_csv(DATA / "panel_genes.csv").symbol.tolist()
    if len(panel) != 767 or len(set(panel)) != len(panel):
        raise ValueError("Expected 767 unique genes")
    x, tcga = read_cohort("tcga", "X_tcga_767_vst.csv", "meta_tcga.csv", panel)
    geo_a, meta_a = read_cohort("geo_A", "X_geoA_767_log2.csv", "meta_geoA.csv", panel)
    geo_b, meta_b = read_cohort("geo_B", "X_geoB_767_log2.csv", "meta_geoB.csv", panel)
    folds = tcga[["fold_r1", "fold_r2", "fold_r3"]]
    if tcga.patient_id.isna().any() or any(
        set(fold) != set(range(1, 6)) or fold.groupby(tcga.patient_id).nunique().max() != 1
        for _, fold in folds.items()
    ):
        raise ValueError("Invalid grouped TCGA folds")

    models = {
        "Random Forest": (lambda: make_pipeline(
            StandardScaler(), RandomForestClassifier(n_estimators=300, max_features="sqrt",
                                                      random_state=SEED, n_jobs=4)), 0.5),
        "SVM (RBF)": (lambda: make_pipeline(
            StandardScaler(), SVC(C=1.0, gamma="scale", kernel="rbf")), 0.0),
    }
    # Match the E2/E3 target-side batch centering and scaling without target labels.
    # Convert standardized target values back to the fitted pipeline's input scale.
    train_scale = StandardScaler().fit(x)
    targets = {
        "GEO_A": (train_scale.inverse_transform(StandardScaler().fit_transform(geo_a)), meta_a),
        "GEO_B": (train_scale.inverse_transform(StandardScaler().fit_transform(geo_b)), meta_b),
    }
    y = tcga.label.to_numpy()
    forecasts = {}
    rows = []
    for name, (create_model, threshold) in models.items():
        prediction = np.full((len(y), len(folds.columns)), np.nan)
        for repeat, (_, fold) in enumerate(folds.items()):
            for held_out in sorted(fold.unique()):
                test = fold.to_numpy() == held_out
                model = create_model().fit(x[~test], y[~test])
                prediction[test, repeat] = score(model, x[test])
        final = create_model().fit(x, y)
        evaluations = {"TCGA": (y, prediction.mean(axis=1))}
        for cohort, (values, metadata) in targets.items():
            evaluations[cohort] = metadata.label.to_numpy(), score(final, values)
        for cohort, (labels, scores) in evaluations.items():
            if not np.isfinite(scores).all():
                raise ValueError(f"{name} / {cohort}: incomplete predictions")
            predictions = scores >= threshold
            auc = roc_auc_score(labels, scores)
            balanced = balanced_accuracy_score(labels, predictions)
            forecasts[(name, cohort)] = labels, scores, auc
            rows.append(dict(model=name, cohort=cohort, n=len(labels), threshold=threshold,
                             roc_auc=auc, balanced_accuracy=balanced,
                             sensitivity=predictions[labels == 1].mean(),
                             specificity=(~predictions[labels == 0]).mean()))

    for row in pd.read_csv(OUT / "e0_e3_metrics.csv").query('model == "LASSO"').to_dict("records"):
        rows.append({**{k: row[k] for k in rows[0] if k != "model"}, "model": "LASSO"})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(OUT / "rf_svm_comparison.csv", index=False, float_format="%.8f")

    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout="constrained")
    colors = {"Random Forest": "#20765b", "SVM (RBF)": "#6b4ba5"}
    for ax, cohort in zip(axes, ("TCGA", "GEO_A", "GEO_B")):
        ax.plot([0, 1], [0, 1], "--", color="#777777", linewidth=1)
        for name, color in colors.items():
            labels, scores, auc = forecasts[(name, cohort)]
            fpr, tpr, _ = roc_curve(labels, scores)
            ax.step(fpr, tpr, where="post", label=f"{name} ({auc:.4f})", color=color)
        ax.set(title=cohort, xlabel="False positive rate", ylabel="True positive rate",
               xlim=(0, 1), ylim=(0, 1.02))
        ax.legend(loc="lower right", fontsize=8)
    fig.savefig(OUT / "rf_svm_roc.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    plot_colors = ["#20765b", "#6b4ba5", "#637788"]
    for ax, metric, title in zip(axes, ("roc_auc", "balanced_accuracy"),
                                 ("ROC AUC", "Balanced accuracy")):
        metrics.pivot(index="cohort", columns="model", values=metric).reindex(
            index=["TCGA", "GEO_A", "GEO_B"], columns=["Random Forest", "SVM (RBF)", "LASSO"]
        ).plot.bar(ax=ax, rot=0, color=plot_colors)
        ax.axhline(0.5, color="#777777", linewidth=1, linestyle="--")
        ax.set(xlabel="", ylim=(0, 1.05), title=title)
        ax.legend(loc="lower left", fontsize=8)
    fig.savefig(OUT / "rf_svm_metric_comparison.png", dpi=180)
    print(metrics[["model", "cohort", "roc_auc", "balanced_accuracy"]].to_string(index=False))


if __name__ == "__main__":
    main()
