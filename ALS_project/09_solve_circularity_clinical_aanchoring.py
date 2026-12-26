"""
Step 9: Solving Problem 1 (Circularity / Double-Dipping) via External Clinical Anchoring
- Properly filters GSE112680 into its exact 3 diagnostic groups:
  164 confirmed ALS patients, 137 Healthy Controls, and 75 ALS-Mimics.
- Extracts real clinical endpoints from GSE112680_series_matrix.txt.gz
  (Survival time, Survival status, Age at onset, Site of onset, Sex).
- Predicts ALS-SG vs. ALS-Ox on the 164 confirmed ALS patients using our saved
  consensus 20-gene model (which has NEVER seen clinical outcomes).
- Computes Kaplan-Meier survival curves + Mantel-Haenszel Log-Rank p-value,
  Mann-Whitney U (age at onset), and Chi-Square (bulbar vs. spinal onset) using
  pure NumPy/SciPy (no extra libraries required).
"""

import os
import gzip
import pickle
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats

OUT_DIR = "als_ideathon_outputs"
GZ_TRAIN = "GSE234297_gene_raw_counts.txt.gz"
LOCAL_MATRIX = "GSE112680_series_matrix.txt.gz"
LOCAL_ANNOT = "GPL10558.annot.gz"
CONSENSUS_PKL = os.path.join(OUT_DIR, "als_consensus_classifier_k20.pkl")
FALLBACK_PKL = os.path.join(OUT_DIR, "als_subtype_classifier.pkl")


def kaplan_meier_and_logrank(t1, e1, t2, e2):
    """Pure NumPy/SciPy Kaplan-Meier estimator + two-sample Mantel-Haenszel log-rank test."""
    def km_curve(times, events):
        order = np.argsort(times)
        times, events = times[order], events[order]
        uniq_t = np.unique(times[events == 1])
        surv = 1.0
        xs, ys = [0.0], [1.0]
        for t in uniq_t:
            at_risk = np.sum(times >= t)
            died = np.sum((times == t) & (events == 1))
            if at_risk > 0:
                surv *= (1.0 - died / at_risk)
            xs.extend([t, t])
            ys.extend([ys[-1], surv])
        return np.array(xs), np.array(ys)

    # Mantel-Haenszel Log-Rank test
    all_events = np.unique(np.concatenate([t1[e1 == 1], t2[e2 == 1]]))
    O1, E1, V = 0.0, 0.0, 0.0
    for t in all_events:
        n1 = np.sum(t1 >= t)
        n2 = np.sum(t2 >= t)
        d1 = np.sum((t1 == t) & (e1 == 1))
        d2 = np.sum((t2 == t) & (e2 == 1))
        n = n1 + n2
        d = d1 + d2
        if n > 1 and d > 0:
            O1 += d1
            E1 += d * (n1 / n)
            V += (n1 * n2 * d * (n - d)) / (n * n * (n - 1))

    z2 = ((O1 - E1) ** 2) / V if V > 0 else 0.0
    p_val = float(1.0 - stats.chi2.cdf(z2, df=1))
    return km_curve(t1, e1), km_curve(t2, e2), p_val


def load_gpl10558_probe_map():
    skip = 0
    with gzip.open(LOCAL_ANNOT, "rt", errors="replace") as f:
        for idx, line in enumerate(f):
            if line.startswith("!platform_table_begin"):
                skip = idx + 1
                break
    annot = pd.read_csv(LOCAL_ANNOT, compression="gzip", sep="\t", skiprows=skip, comment="!", low_memory=False)
    gene_id_col = [c for c in annot.columns if "gene id" in c.lower()][0]
    p2e = {}
    for _, row in annot[["ID", gene_id_col]].dropna().iterrows():
        eid = str(row[gene_id_col]).split("///")[0].strip().split(".")[0]
        if eid.isdigit():
            p2e[str(row["ID"]).strip()] = eid
    return p2e


def parse_gse112680_full():
    """Parse expression matrix AND every !Sample_characteristics_ch1 key-value field."""
    acc_ids, char_rows, data_start = [], [], 0
    with gzip.open(LOCAL_MATRIX, "rt", errors="replace") as f:
        for idx, line in enumerate(f):
            clean = line.rstrip("\r\n")
            if clean.startswith("!Sample_geo_accession"):
                acc_ids = [x.strip('"') for x in clean.split("\t")[1:]]
            elif clean.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in clean.split("\t")[1:]])
            elif clean.startswith("!series_matrix_table_begin"):
                data_start = idx + 1
                break

    # Build clinical metadata DataFrame (one row per GSM sample)
    records = []
    for i, gsm in enumerate(acc_ids):
        rec = {"Sample": gsm}
        for row in char_rows:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                rec[k.strip().lower().replace(" ", "_")] = v.strip()
        records.append(rec)
    meta_df = pd.DataFrame(records).set_index("Sample")

    print("[INFO] Parsed GSE112680 clinical columns:", list(meta_df.columns))

    expr = pd.read_csv(LOCAL_MATRIX, compression="gzip", sep="\t", skiprows=data_start, comment="!", index_col=0)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [str(c).strip('"') for c in expr.columns]
    return expr, meta_df


def load_gse234297_train_stats(gene_cols):
    with gzip.open(GZ_TRAIN, "rt") as f:
        df = pd.read_csv(f, sep=None, engine="python", index_col=0)
    case_cols = [c for c in df.columns if "case" in c.lower() or "als" in c.lower()]
    df = df[case_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    df.index = df.index.astype(str)
    cpm = df.div(df.sum(axis=0), axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0).reindex(gene_cols, fill_value=0)
    return log_cpm.mean(axis=1), log_cpm.std(axis=1) + 1e-8


def main():
    model_path = CONSENSUS_PKL if os.path.exists(CONSENSUS_PKL) else FALLBACK_PKL
    with open(model_path, "rb") as f:
        saved = pickle.load(f)
    pipe = saved["pipeline"]
    gene_cols = [str(c) for c in saved["gene_columns"]]
    print(f"[INFO] Loaded model: {model_path} ({len(gene_cols)} universe genes)")

    expr_raw, meta_df = parse_gse112680_full()

    # Strictly identify the diagnosis column (ALS vs CON vs MIM)
    diag_col = next((c for c in meta_df.columns if "diag" in c or "status" in c or "disease" in c), None)
    if diag_col is None:
        raise ValueError(f"Could not locate diagnosis column in {list(meta_df.columns)}")

    print(f"[INFO] Diagnostic breakdown ({diag_col}):")
    print(meta_df[diag_col].value_counts().to_string())

    # Filter strictly to confirmed ALS patients (exact match 'als', excluding CON/MIM)
    als_mask = meta_df[diag_col].astype(str).str.strip().str.lower().isin(["als", "case", "sals"])
    als_meta = meta_df.loc[als_mask].copy()
    als_ids = [s for s in als_meta.index if s in expr_raw.columns]
    print(f"\n[INFO] Isolated {len(als_ids)} confirmed ALS patients (excluding controls & mimics)")

    # Map probes -> Entrez IDs & align to GSE234297 scale
    p2e = load_gpl10558_probe_map()
    expr_als = expr_raw[als_ids].apply(pd.to_numeric, errors="coerce")
    expr_als["Entrez_ID"] = expr_als.index.map(p2e)
    expr_als = expr_als.dropna(subset=["Entrez_ID"]).groupby("Entrez_ID").mean()

    tr_mean, tr_std = load_gse234297_train_stats(gene_cols)
    common = [g for g in gene_cols if g in expr_als.index]
    sub = expr_als.loc[common]
    sub_aligned = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1) + 1e-8, axis=0)
    sub_aligned = sub_aligned.mul(tr_std.loc[common], axis=0).add(tr_mean.loc[common], axis=0)

    X_ext = pd.DataFrame(0.0, index=als_ids, columns=gene_cols)
    for g in common:
        X_ext[g] = sub_aligned.loc[g, als_ids].values

    preds = pipe.predict(X_ext)
    probs = pipe.predict_proba(X_ext)[:, 1]
    als_meta = als_meta.loc[als_ids].copy()
    als_meta["Predicted_Subtype"] = ["ALS-SG" if p == 1 else "ALS-Ox" for p in preds]
    als_meta["Prob_ALS_SG"] = np.round(probs, 4)

    n_sg = int((preds == 1).sum())
    n_ox = int((preds == 0).sum())
    print(f"[RESULT] Confirmed ALS Split (N={len(als_ids)}): {n_ox} ALS-Ox ({n_ox/len(als_ids):.1%}) | {n_sg} ALS-SG ({n_sg/len(als_ids):.1%})")

    # --- NON-CIRCULAR EXTERNAL CLINICAL ANCHORING TESTS ---
    # 1. Age at onset (Mann-Whitney U)
    age_col = next((c for c in als_meta.columns if "age" in c and "onset" in c), None)
    if age_col:
        a_sg = pd.to_numeric(als_meta.loc[als_meta["Predicted_Subtype"] == "ALS-SG", age_col], errors="coerce").dropna()
        a_ox = pd.to_numeric(als_meta.loc[als_meta["Predicted_Subtype"] == "ALS-Ox", age_col], errors="coerce").dropna()
        if len(a_sg) > 2 and len(a_ox) > 2:
            _, p_age = stats.mannwhitneyu(a_sg, a_ox)
            print(f"[CLINICAL] Age at Onset -> ALS-SG median: {a_sg.median():.1f}y | ALS-Ox median: {a_ox.median():.1f}y (Mann-Whitney p = {p_age:.4f})")

    # 2. Site of onset (Chi-square)
    site_col = next((c for c in als_meta.columns if "site" in c or "onset" in c and "age" not in c), None)
    if site_col:
        ct = pd.crosstab(als_meta["Predicted_Subtype"], als_meta[site_col])
        if ct.shape[0] == 2 and ct.shape[1] >= 2:
            _, p_site, _, _ = stats.chi2_contingency(ct)
            print(f"[CLINICAL] Site of Onset ({site_col}) Chi-Square p = {p_site:.4f}")
            print(ct.to_string())

    # 3. Survival (Kaplan-Meier + Log-Rank)
    surv_col = next((c for c in als_meta.columns if "surv" in c or "time" in c or "duration" in c), None)
    stat_col = next((c for c in als_meta.columns if c != diag_col and ("status" in c or "vital" in c or "event" in c or "dead" in c)), None)
    if surv_col:
        t_all = pd.to_numeric(als_meta[surv_col], errors="coerce")
        if stat_col:
            raw_st = als_meta[stat_col].astype(str).str.lower()
            e_all = raw_st.isin(["1", "dead", "deceased", "yes", "true", "event"]).astype(int)
        else:
            e_all = pd.Series(1, index=als_meta.index)

        valid = t_all.notna()
        df_surv = pd.DataFrame({"time": t_all[valid], "event": e_all[valid], "sub": als_meta.loc[valid, "Predicted_Subtype"]})
        g_sg = df_surv[df_surv["sub"] == "ALS-SG"]
        g_ox = df_surv[df_surv["sub"] == "ALS-Ox"]

        if len(g_sg) > 5 and len(g_ox) > 5:
            (x1, y1), (x2, y2), p_lr = kaplan_meier_and_logrank(
                g_sg["time"].values, g_sg["event"].values, g_ox["time"].values, g_ox["event"].values
            )
            print(
                f"[CLINICAL] Survival ({surv_col}) -> ALS-SG median: {g_sg['time'].median():.2f} | "
                f"ALS-Ox median: {g_ox['time'].median():.2f} | Log-Rank p = {p_lr:.4f}"
            )
            plt.figure(figsize=(7.5, 5), dpi=150)
            plt.step(x1, y1, where="post", lw=2.2, color="#2575fc", label=f"ALS-SG (n={len(g_sg)})")
            plt.step(x2, y2, where="post", lw=2.2, color="#f59e0b", label=f"ALS-Ox (n={len(g_ox)})")
            plt.xlabel(f"Survival Time ({surv_col})")
            plt.ylabel("Survival Probability")
            plt.title(f"External Clinical Anchoring: GSE112680 Confirmed ALS (Log-Rank p = {p_lr:.4f})")
            plt.legend(frameon=True)
            plt.grid(alpha=0.25)
            plt.tight_layout()
            plt.savefig(os.path.join(OUT_DIR, "clinical_anchoring_survival_km.png"))
            plt.close()
            print(f"[SAVED] Kaplan-Meier plot: {OUT_DIR}/clinical_anchoring_survival_km.png")

    out_csv = os.path.join(OUT_DIR, "gse112680_164_als_clinical_validation.csv")
    als_meta.to_csv(out_csv)
    print(f"[DONE] Saved clinical validation table to {out_csv}")


if __name__ == "__main__":
    main()