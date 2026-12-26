"""
Step 10: Solving Problem 2 — Blood Cell-Type Confounding & Residual Signal Check
Tests whether ALS-SG vs. ALS-Ox is merely a neutrophil/lymphocyte/monocyte/erythroid
cell-count artifact or retains independent intracellular molecular signal after
mathematically regressing out all 4 major whole-blood cell lineages.
"""

import os
import gzip
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from sklearn.linear_model import LinearRegression, LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline

OUT_DIR = "als_ideathon_outputs"
GZ_TRAIN = "GSE234297_gene_raw_counts.txt.gz"
LABELS_CSV = os.path.join(OUT_DIR, "sals_subtype_assignments.csv")
CONSENSUS_CSV = os.path.join(OUT_DIR, "consensus_biomarker_panel_k20.csv")
FALLBACK_CSV = os.path.join(OUT_DIR, "top20_biomarker_panel.csv")

# Canonical Whole-Blood Lineage Marker Entrez IDs
LINEAGE_MARKERS = {
    "Neutrophil": ["1441", "2215", "3579", "6279", "6280"],   # CSF3R, FCGR3B, CXCR2, S100A8, S100A9
    "Lymphocyte": ["915", "916", "930", "931", "4818"],       # CD3D, CD3E, CD19, MS4A1, NKG7
    "Monocyte": ["929", "4069", "1462", "2219"],              # CD14, LYZ, VCAN, FCN1
    "Erythroid_RBC": ["3039", "3040", "3043", "212", "2993"], # HBA1, HBA2, HBB, ALAS2, GYPA
}


def load_data():
    with gzip.open(GZ_TRAIN, "rt") as f:
        df = pd.read_csv(f, sep=None, engine="python", index_col=0)
    labels_df = pd.read_csv(LABELS_CSV)
    samples = labels_df["Sample"].tolist()

    df = df[samples].apply(pd.to_numeric, errors="coerce").fillna(0)
    df.index = df.index.astype(str)
    cpm = df.div(df.sum(axis=0), axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    y = (labels_df["Subtype"] == "ALS-Subtype-1").astype(int).values  # 1=ALS-SG, 0=ALS-Ox

    panel_path = CONSENSUS_CSV if os.path.exists(CONSENSUS_CSV) else FALLBACK_CSV
    panel_df = pd.read_csv(panel_path)
    panel_eids = [str(x) for x in panel_df["Entrez_ID"].tolist() if str(x) in log_cpm.index]
    print(f"[INFO] Loaded {len(samples)} sALS samples | Panel: {os.path.basename(panel_path)} ({len(panel_eids)} genes)")
    return log_cpm, y, labels_df, panel_eids


def compute_lineage_scores(log_cpm: pd.DataFrame) -> pd.DataFrame:
    """Compute per-sample Z-scored lineage activity across the 4 major whole-blood cell types."""
    scores = {}
    for lineage, eids in LINEAGE_MARKERS.items():
        present = [e for e in eids if e in log_cpm.index]
        if not present:
            continue
        sub = log_cpm.loc[present]
        z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1) + 1e-8, axis=0)
        scores[lineage] = z.mean(axis=0)
    return pd.DataFrame(scores)


def main():
    log_cpm, y, labels_df, panel_eids = load_data()
    cell_df = compute_lineage_scores(log_cpm)
    cell_df["Subtype"] = ["ALS-SG" if v == 1 else "ALS-Ox" for v in y]

    # 1. Test whether blood cell proportions differ between ALS-SG and ALS-Ox
    print("\n=== TEST 1: Whole-Blood Lineage Differences (ALS-SG vs. ALS-Ox) ===")
    lineage_cols = [c for c in cell_df.columns if c != "Subtype"]
    for col in lineage_cols:
        g_sg = cell_df.loc[cell_df["Subtype"] == "ALS-SG", col]
        g_ox = cell_df.loc[cell_df["Subtype"] == "ALS-Ox", col]
        _, p_val = stats.mannwhitneyu(g_sg, g_ox)
        print(f"  {col:14s} | ALS-SG mean: {g_sg.mean():+.3f} | ALS-Ox mean: {g_ox.mean():+.3f} | Mann-Whitney p = {p_val:.4e}")

    # 2. Regress out all 4 blood cell lineage scores from every gene in the 20-gene panel
    X_cells = cell_df[lineage_cols].values
    X_panel = log_cpm.loc[panel_eids].T.values  # 96 x 20

    X_resid = np.zeros_like(X_panel)
    r2_list = []
    for j in range(X_panel.shape[1]):
        ols = LinearRegression().fit(X_cells, X_panel[:, j])
        pred_j = ols.predict(X_cells)
        X_resid[:, j] = X_panel[:, j] - pred_j
        r2_list.append(ols.score(X_cells, X_panel[:, j]))

    print(f"\n[INFO] Mean variance of 20-gene panel explained by blood cell counts (R^2): {np.mean(r2_list):.3f}")

    # 3. 5-Fold CV ROC-AUC Comparison: Cell Counts Alone vs. Residualized 20 Genes vs. Full 20 Genes
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    clf_pipe = Pipeline([("scale", StandardScaler()), ("clf", LogisticRegression(C=1.0, max_iter=1000, random_state=42))])

    auc_cells = cross_val_score(clf_pipe, X_cells, y, cv=cv, scoring="roc_auc")
    auc_resid = cross_val_score(clf_pipe, X_resid, y, cv=cv, scoring="roc_auc")
    auc_full = cross_val_score(clf_pipe, X_panel, y, cv=cv, scoring="roc_auc")

    print("\n=== TEST 2: Independent Molecular Signal After Removing Cell Counts (5-Fold CV ROC-AUC) ===")
    print(f"  1) Blood Cell Counts Alone (4 lineages):          {auc_cells.mean():.4f} (+/- {auc_cells.std():.4f})")
    print(f"  2) Cell-Type-Adjusted 20-Gene Residuals ONLY:     {auc_resid.mean():.4f} (+/- {auc_resid.std():.4f})")
    print(f"  3) Full 20-Gene Consensus Panel (Unadjusted):     {auc_full.mean():.4f} (+/- {auc_full.std():.4f})")

    # Save summary CSV
    summary_df = pd.DataFrame(
        [
            {"Model": "Blood Cell Counts Alone (4 lineages)", "CV_ROC_AUC": round(auc_cells.mean(), 4), "SD": round(auc_cells.std(), 4)},
            {"Model": "Cell-Type-Adjusted 20-Gene Residuals", "CV_ROC_AUC": round(auc_resid.mean(), 4), "SD": round(auc_resid.std(), 4)},
            {"Model": "Full 20-Gene Consensus Panel", "CV_ROC_AUC": round(auc_full.mean(), 4), "SD": round(auc_full.std(), 4)},
        ]
    )
    summary_df.to_csv(os.path.join(OUT_DIR, "celltype_confounding_summary.csv"), index=False)

    # 4. Plot 2-Panel Publication Figure
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8), dpi=150)

    melt_df = cell_df.melt(id_vars="Subtype", value_vars=lineage_cols, var_name="Lineage", value_name="Z_Score")
    sns.boxplot(data=melt_df, x="Lineage", y="Z_Score", hue="Subtype", palette={"ALS-SG": "#2575fc", "ALS-Ox": "#f59e0b"}, ax=axes[0])
    axes[0].set_title("Whole-Blood Lineage Marker Scores by Subtype")
    axes[0].set_ylabel("Mean Marker Expression (Z-Score)")
    axes[0].set_xlabel("")
    axes[0].tick_params(axis="x", rotation=15)

    bars = axes[1].bar(
        ["Cell Counts\nAlone", "Cell-Adjusted\n20-Gene Residuals", "Full 20-Gene\nPanel"],
        [auc_cells.mean(), auc_resid.mean(), auc_full.mean()],
        yerr=[auc_cells.std(), auc_resid.std(), auc_full.std()],
        color=["#94a3b8", "#0ea5e9", "#2575fc"],
        capsize=5,
        width=0.55,
    )
    axes[1].set_ylim(0.5, 1.05)
    axes[1].set_ylabel("5-Fold CV ROC-AUC")
    axes[1].set_title("Independent Molecular Signal After Cell-Type Adjustment")
    for bar in bars:
        h = bar.get_height()
        axes[1].text(bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.3f}", ha="center", fontweight="bold")
    axes[1].grid(axis="y", alpha=0.25)

    plt.tight_layout()
    out_img = os.path.join(OUT_DIR, "celltype_confounding_check.png")
    plt.savefig(out_img)
    plt.close()
    print(f"\n[DONE] Saved figure to {out_img}")


if __name__ == "__main__":
    main()