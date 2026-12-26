"""
Step 8: Multi-Cohort Cross-Platform Consensus Panel Benchmark (k = 10, 20, 30, 50)
- Intersects GSE234297 (Australia Whole-Blood RNA-seq, N=96) and GSE112680
  (Netherlands Whole-Blood Microarray, N=376) via NCBI GPL10558.annot.gz.
- Guarantees 100% of selected biomarkers exist on BOTH RNA-seq and Microarray platforms.
- Benchmarks k = 10, 20, 30, 50 via zero-leakage 5-fold CV + 20% unseen hold-out + GSE112680 stability.
- Exports hot-swap-ready .pkl and panel .csv for Team AXIS v2.1 (app.py sidebar).
"""

import os
import gzip
import pickle
import requests
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.model_selection import train_test_split, StratifiedKFold, cross_val_score
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.metrics import accuracy_score, roc_auc_score

OUT_DIR = "als_ideathon_outputs"
GZ_TRAIN = "GSE234297_gene_raw_counts.txt.gz"
LABELS_CSV = os.path.join(OUT_DIR, "sals_subtype_assignments.csv")
LOCAL_MATRIX = "GSE112680_series_matrix.txt.gz"
LOCAL_ANNOT = "GPL10558.annot.gz"

K_CANDIDATES = [10, 20, 30, 50]


def map_entrez_to_symbol(entrez_ids: list) -> dict:
    try:
        resp = requests.post(
            "https://mygene.info/v3/gene",
            data={"ids": ",".join(map(str, entrez_ids)), "fields": "symbol"},
            timeout=25,
        )
        resp.raise_for_status()
        return {
            str(item.get("query", "")): item.get("symbol", str(item.get("query", "")))
            for item in resp.json()
        }
    except Exception:
        return {str(i): str(i) for i in entrez_ids}


def load_gse234297():
    with gzip.open(GZ_TRAIN, "rt") as f:
        df = pd.read_csv(f, sep=None, engine="python", index_col=0)
    labels_df = pd.read_csv(LABELS_CSV)
    samples = labels_df["Sample"].tolist()
    df = df[samples].apply(pd.to_numeric, errors="coerce").fillna(0)
    df.index = df.index.astype(str)

    keep = (df >= 10).sum(axis=1) >= int(0.20 * df.shape[1])
    df_f = df.loc[keep]
    cpm = df_f.div(df_f.sum(axis=0), axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    y = (labels_df["Subtype"] == "ALS-Subtype-1").astype(int).values
    return log_cpm, y


def load_gse112680_entrez():
    """Load GSE112680 confirmed ALS whole-blood samples mapped to Entrez Gene IDs."""
    # 1. Read GPL10558 probe -> Entrez ID mapping
    skip_annot = 0
    with gzip.open(LOCAL_ANNOT, "rt", errors="replace") as f:
        for idx, line in enumerate(f):
            if line.startswith("!platform_table_begin"):
                skip_annot = idx + 1
                break

    annot = pd.read_csv(
        LOCAL_ANNOT,
        compression="gzip",
        sep="\t",
        skiprows=skip_annot,
        comment="!",
        low_memory=False,
    )
    gene_id_col = [c for c in annot.columns if "gene id" in c.lower()][0]
    probe_to_eid = {}
    for _, row in annot[["ID", gene_id_col]].dropna().iterrows():
        probe = str(row["ID"]).strip()
        first_eid = str(row[gene_id_col]).split("///")[0].strip().split(".")[0]
        if first_eid.isdigit():
            probe_to_eid[probe] = first_eid

    # 2. Read GSE112680 metadata & expression matrix
    titles, char_rows, data_start = [], [], 0
    with gzip.open(LOCAL_MATRIX, "rt", errors="replace") as f:
        for idx, line in enumerate(f):
            clean = line.rstrip("\r\n")
            if clean.startswith("!Sample_title"):
                titles = [x.strip('"') for x in clean.split("\t")[1:]]
            elif clean.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in clean.split("\t")[1:]])
            elif clean.startswith("!series_matrix_table_begin"):
                data_start = idx + 1
                break

    expr = pd.read_csv(
        LOCAL_MATRIX,
        compression="gzip",
        sep="\t",
        skiprows=data_start,
        comment="!",
        index_col=0,
    )
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]

    als_cols = []
    for i, col in enumerate(expr.columns):
        parts = [titles[i]] if i < len(titles) else []
        for crow in char_rows:
            if i < len(crow):
                parts.append(crow[i])
        meta = " | ".join(parts).lower()
        if "als" in meta and "mimic" not in meta and "control" not in meta:
            als_cols.append(col)

    expr_als = expr[als_cols].apply(pd.to_numeric, errors="coerce")
    expr_als["Entrez_ID"] = expr_als.index.map(probe_to_eid)
    expr_als = expr_als.dropna(subset=["Entrez_ID"]).groupby("Entrez_ID").mean()
    return expr_als


def main():
    for req in [GZ_TRAIN, LABELS_CSV, LOCAL_MATRIX, LOCAL_ANNOT]:
        if not os.path.exists(req):
            raise FileNotFoundError(f"Missing required file: {req}. Run scripts 01 and 07 first.")

    print("[INFO] Loading GSE234297 (Australia RNA-seq) and GSE112680 (Netherlands Whole Blood)...")
    train_mat, y = load_gse234297()
    ext_mat = load_gse112680_entrez()

    common_eids = sorted(list(set(train_mat.index).intersection(set(ext_mat.index))))
    print(f"[INFO] Shared cross-platform Whole-Blood gene universe: {len(common_eids)} genes")

    X = train_mat.loc[common_eids].T  # 96 x common_eids
    X_ext_raw = ext_mat.loc[common_eids]  # common_eids x 376

    # Align GSE112680 to GSE234297 gene-wise mean/std for cross-platform evaluation
    tr_mean = train_mat.loc[common_eids].mean(axis=1)
    tr_std = train_mat.loc[common_eids].std(axis=1) + 1e-8
    ex_mean = X_ext_raw.mean(axis=1)
    ex_std = X_ext_raw.std(axis=1) + 1e-8
    X_ext_aligned = X_ext_raw.sub(ex_mean, axis=0).div(ex_std, axis=0).mul(tr_std, axis=0).add(tr_mean, axis=0).T

    # Strict 80/20 split BEFORE feature selection
    X_train, X_test, y_train, y_test = train_test_split(
        X, y, test_size=0.20, stratify=y, random_state=42
    )
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

    results = []
    best_k, best_score, best_pipe = None, -1.0, None

    print("\n=== BENCHMARKING CROSS-PLATFORM CONSENSUS PANEL SIZES (k = 10, 20, 30, 50) ===")
    for k in K_CANDIDATES:
        pipe = Pipeline(
            [
                ("select", SelectKBest(score_func=f_classif, k=k)),
                ("scale", StandardScaler()),
                ("clf", LogisticRegression(C=1.0, max_iter=1000, random_state=42)),
            ]
        )
        cv_auc = cross_val_score(pipe, X_train, y_train, cv=cv, scoring="roc_auc")
        cv_acc = cross_val_score(pipe, X_train, y_train, cv=cv, scoring="accuracy")

        pipe.fit(X_train, y_train)
        y_pred = pipe.predict(X_test)
        y_prob = pipe.predict_proba(X_test)[:, 1]
        test_acc = accuracy_score(y_test, y_pred)
        test_auc = roc_auc_score(y_test, y_prob)

        # Evaluate stability on Dutch Whole-Blood cohort (N=376)
        ext_preds = pipe.predict(X_ext_aligned)
        ext_probs = pipe.predict_proba(X_ext_aligned)[:, 1]
        pct_ox = float((ext_preds == 0).mean() * 100)
        pct_sg = float((ext_preds == 1).mean() * 100)
        high_conf = float(((ext_probs >= 0.80) | (ext_probs <= 0.20)).mean() * 100)

        print(
            f"  k = {k:2d} | CV AUC: {cv_auc.mean():.4f} (+/-{cv_auc.std():.4f}) | "
            f"CV Acc: {cv_acc.mean():.3f} | Test AUC: {test_auc:.3f} | "
            f"GSE112680: {pct_ox:.1f}% Ox / {pct_sg:.1f}% SG (High-Conf: {high_conf:.1f}%)"
        )

        results.append(
            {
                "Panel_Size_k": k,
                "CV_ROC_AUC": round(cv_auc.mean(), 4),
                "CV_AUC_SD": round(cv_auc.std(), 4),
                "CV_Accuracy": round(cv_acc.mean(), 4),
                "HoldOut_AUC": round(test_auc, 4),
                "HoldOut_Acc": round(test_acc, 4),
                "GSE112680_Pct_Ox": round(pct_ox, 1),
                "GSE112680_Pct_SG": round(pct_sg, 1),
                "GSE112680_HighConf_Pct": round(high_conf, 1),
            }
        )

        # Pick highest CV AUC (prefer smaller k on ties within 0.002 for assay cost efficiency)
        if cv_auc.mean() > best_score + 0.002:
            best_score = cv_auc.mean()
            best_k = k
            best_pipe = pipe

    res_df = pd.DataFrame(results)
    res_df.to_csv(os.path.join(OUT_DIR, "consensus_panel_benchmark.csv"), index=False)

    # Refit optimal pipeline on full GSE234297 (N=96) for deployment hot-swap
    best_pipe.fit(X, y)
    mask = best_pipe.named_steps["select"].get_support()
    sel_ids = [common_eids[i] for i, keep in enumerate(mask) if keep]
    coefs = best_pipe.named_steps["clf"].coef_[0]
    sym_map = map_entrez_to_symbol(sel_ids)

    panel_df = pd.DataFrame(
        {
            "Entrez_ID": sel_ids,
            "Gene_Symbol": [sym_map.get(i, i) for i in sel_ids],
            "Model_Weight": coefs,
            "Direction": ["Higher in ALS-SG" if w >= 0 else "Higher in ALS-Ox" for w in coefs],
        }
    ).sort_values("Model_Weight", key=abs, ascending=False)

    pkl_out = os.path.join(OUT_DIR, f"als_consensus_classifier_k{best_k}.pkl")
    csv_out = os.path.join(OUT_DIR, f"consensus_biomarker_panel_k{best_k}.csv")

    with open(pkl_out, "wb") as f:
        pickle.dump({"pipeline": best_pipe, "gene_columns": common_eids}, f)
    panel_df.to_csv(csv_out, index=False)

    # Plot benchmark curve
    fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=150)
    ax.plot(res_df["Panel_Size_k"], res_df["CV_ROC_AUC"], marker="o", lw=2.2, color="#2575fc", label="5-Fold CV ROC-AUC")
    ax.plot(res_df["Panel_Size_k"], res_df["CV_Accuracy"], marker="s", lw=2.0, color="#0ea5e9", linestyle="--", label="5-Fold CV Accuracy")
    ax.axvline(best_k, color="#f59e0b", linestyle=":", lw=1.8, label=f"Optimal Panel (k = {best_k})")
    ax.set_xticks(K_CANDIDATES)
    ax.set_ylim(0.85, 1.02)
    ax.set_xlabel("Number of Cross-Platform Biomarker Genes (k)")
    ax.set_ylabel("Score")
    ax.set_title("Team AXIS: Consensus Biomarker Panel Size Benchmark (GSE234297 ∩ GSE112680)")
    ax.legend(loc="lower right")
    ax.grid(alpha=0.25)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "panel_size_benchmark_k10_50.png"))
    plt.close()

    print(f"\n[SELECTED] Optimal Consensus Panel: k = {best_k} genes (100% present on RNA-seq & Microarray)")
    print(f"[SAVED] Hot-swap Model: {pkl_out}")
    print(f"[SAVED] Hot-swap Panel: {csv_out}")
    print("[INFO] Top 10 consensus biomarkers:")
    print(panel_df.head(10).to_string(index=False))


if __name__ == "__main__":
    main()