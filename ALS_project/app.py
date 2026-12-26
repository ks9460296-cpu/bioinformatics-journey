"""
Team AXIS (Adaptive eXpression & Intervention System) — Research & Drug Discovery Platform (v2.0)
Strictly Research Use Only (RUO) | Clinical-Trial Stratification & Drug Repurposing Engine

Key v2.0 Upgrades:
- Dynamic N-Gene Panel Architecture: Zero hardcoded gene counts; automatically adapts if your
  biomarker panel scales from 20 -> 50 -> 100+ genes, and supports live .pkl + panel CSV hot-swap.
- Tab 1: Single-Sample Stratification + Per-Gene Explainable ML Attribution + Report Export
- Tab 2: Batch Cohort Stratification (Trial Arm Builder) with Cross-Platform Z-Score Alignment
- Tab 3: LINCS L1000 Drug Repurposing Explorer with PubMed Links
- Tab 4: STRING-db Mechanistic PPI Network Viewer & Edge Filter
- Tab 5: Active Biomarker Panel & Cross-Cohort Validation Benchmarks

Run locally:
    streamlit run app.py
"""

import os
import io
import gzip
import pickle
from datetime import datetime
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import streamlit as st

st.set_page_config(
    page_title="Team AXIS | Precision Research & Drug Discovery",
    page_icon="🧬",
    layout="wide",
)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "als_ideathon_outputs")
DEFAULT_MODEL_PATH = os.path.join(OUT_DIR, "als_subtype_classifier.pkl")
DEFAULT_PANEL_CSV = os.path.join(OUT_DIR, "top20_biomarker_panel.csv")
GZ_PATH = os.path.join(BASE_DIR, "GSE234297_gene_raw_counts.txt.gz")
DRUGS_CSV = os.path.join(OUT_DIR, "TOP_REPURPOSED_DRUGS_SUMMARY.csv")
PPI_CSV = os.path.join(OUT_DIR, "string_ppi_edges.csv")
PPI_IMG = os.path.join(OUT_DIR, "string_ppi_network.png")

SUBTYPE_META = {
    1: {
        "short": "ALS-SG / Interferon-Stress",
        "code": "Subtype 1 (ALS-SG)",
        "pathway": "Stress Granule Assembly (C9ORF72, TIA1, DDX3X; Adj. p=2.32e-4) & Defense Response to Virus (Adj. p=2.58e-6)",
        "drugs": [
            {
                "name": "Withaferin A",
                "stat": "Adj. p = 5.82e-8 (FDR < 0.05)",
                "score": 477.55,
                "mechanism": "NF-kB inhibitor; induces autophagy and mitigates TDP-43 pathology in ALS/FTLD models",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/33078279/",
            },
            {
                "name": "Celastrol",
                "stat": "Adj. p = 6.19e-4 (FDR < 0.05)",
                "score": 153.45,
                "mechanism": "HSP70 activator; reduces glial neuroinflammation and extends survival in SOD1-G93A mice",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/16909005/",
            },
        ],
    },
    0: {
        "short": "ALS-Ox / Vascular-Immune",
        "code": "Subtype 2 (ALS-Ox)",
        "pathway": "Hydrogen Peroxide Catabolic Process (HBM, HBA1, HBQ1; Adj. p=2.26e-5) & Complement Activation (Adj. p=0.051)",
        "drugs": [
            {
                "name": "PHA-767491",
                "stat": "Adj. p = 0.108 (Exploratory)",
                "score": 932.21,
                "mechanism": "CDC7 kinase inhibitor; blocks pathological TDP-43 phosphorylation in ALS/FTD models",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/33525757/",
            },
            {
                "name": "Docetaxel",
                "stat": "Adj. p = 0.108 (Exploratory)",
                "score": 799.14,
                "mechanism": "Microtubule-stabilizing compound ranked via LINCS L1000 signature reversal",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/?term=docetaxel+ALS+microtubule",
            },
        ],
    },
}


# ---------------------------------------------------------------------------
# Dynamic Loaders (Supports Any Panel Size N & Live Model Hot-Swap)
# ---------------------------------------------------------------------------
@st.cache_resource
def load_default_model():
    with open(DEFAULT_MODEL_PATH, "rb") as f:
        saved = pickle.load(f)
    return saved["pipeline"], [str(c) for c in saved["gene_columns"]]


@st.cache_data
def load_default_panel():
    df = pd.read_csv(DEFAULT_PANEL_CSV)
    df["Entrez_ID"] = df["Entrez_ID"].astype(str).str.strip()
    df["Gene_Symbol"] = df["Gene_Symbol"].astype(str).str.strip()
    return df


@st.cache_data
def load_cohort_reference(gene_cols: tuple):
    """Load GSE234297 sALS samples for Quick Test & cross-platform Z-score alignment."""
    if not os.path.exists(GZ_PATH):
        return pd.DataFrame()
    with gzip.open(GZ_PATH, "rt") as f:
        df = pd.read_csv(f, sep=None, engine="python", index_col=0)
    case_cols = [c for c in df.columns if "case" in c.lower() or "als" in c.lower()]
    df = df[case_cols].apply(pd.to_numeric, errors="coerce").fillna(0)
    df.index = df.index.astype(str)
    cpm = df.div(df.sum(axis=0), axis=1) * 1e6
    log_cpm = np.log2(cpm + 1.0)
    return log_cpm.reindex(list(gene_cols), fill_value=0).T


def extract_active_panel_from_model(pipe, gene_cols: list, panel_df: pd.DataFrame) -> pd.DataFrame:
    """
    Dynamically syncs panel metadata with whatever N biomarkers are inside the active model.
    If the model is retrained with 30, 50, or 100 biomarkers, the UI updates automatically.
    """
    if hasattr(pipe, "named_steps") and "select" in pipe.named_steps:
        mask = pipe.named_steps["select"].get_support()
        selected_ids = [str(g) for g, keep in zip(gene_cols, mask) if keep]
    else:
        selected_ids = panel_df["Entrez_ID"].tolist()

    sym_lookup = dict(zip(panel_df["Entrez_ID"], panel_df["Gene_Symbol"])) if not panel_df.empty else {}
    coefs = None
    if hasattr(pipe, "named_steps") and "clf" in pipe.named_steps and hasattr(pipe.named_steps["clf"], "coef_"):
        coefs = pipe.named_steps["clf"].coef_[0]

    rows = []
    for idx, eid in enumerate(selected_ids):
        w = float(coefs[idx]) if (coefs is not None and idx < len(coefs)) else 0.0
        rows.append(
            {
                "Entrez_ID": eid,
                "Gene_Symbol": sym_lookup.get(eid, eid),
                "Model_Weight": round(w, 6),
                "Direction": "Higher in ALS-SG" if w >= 0 else "Higher in ALS-Ox",
            }
        )
    return pd.DataFrame(rows)


def compute_gene_attributions(pipe, row_df: pd.DataFrame, active_panel: pd.DataFrame) -> pd.DataFrame:
    """Compute per-gene linear attribution (weight * scaled_expression) for explainable ML."""
    if not (hasattr(pipe, "named_steps") and {"select", "scale", "clf"}.issubset(pipe.named_steps.keys())):
        return pd.DataFrame()
    X_sel = pipe.named_steps["select"].transform(row_df)
    X_scl = pipe.named_steps["scale"].transform(X_sel)[0]
    coefs = pipe.named_steps["clf"].coef_[0]
    contribs = X_scl * coefs

    df_attr = pd.DataFrame(
        {
            "Gene_Symbol": active_panel["Gene_Symbol"].values[: len(contribs)],
            "Entrez_ID": active_panel["Entrez_ID"].values[: len(contribs)],
            "Contribution": contribs,
        }
    )
    return df_attr.sort_values("Contribution", key=abs, ascending=False)


def build_template_csv(active_panel: pd.DataFrame, ref_df: pd.DataFrame) -> bytes:
    """Generate a dynamic N-gene CSV template matching the currently loaded model."""
    vals = []
    for eid in active_panel["Entrez_ID"]:
        if not ref_df.empty and eid in ref_df.columns:
            vals.append(round(float(ref_df[eid].median()), 3))
        else:
            vals.append(5.0)
    tpl = pd.DataFrame(
        {
            "Gene_Symbol": active_panel["Gene_Symbol"],
            "Entrez_ID": active_panel["Entrez_ID"],
            "Log2_CPM_Expression": vals,
        }
    )
    return tpl.to_csv(index=False).encode("utf-8")


def build_research_report_md(sample_label: str, pred: int, conf: float, matched: int, total_n: int, attr_df: pd.DataFrame) -> bytes:
    info = SUBTYPE_META[pred]
    lines = [
        "# Team AXIS — Research Stratification & Drug-Matching Report",
        f"- **Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M')}",
        f"- **Sample ID:** {sample_label}",
        f"- **Predicted Subtype:** {info['short']} ({info['code']})",
        f"- **Model Confidence:** {conf:.1%}",
        f"- **Biomarker Panel Coverage:** {matched} / {total_n} genes",
        f"- **Core Pathway:** {info['pathway']}",
        "",
        "## Matched Repurposed Drug Candidates (LINCS L1000)",
    ]
    for d in info["drugs"]:
        lines.append(f"- **{d['name']}** ({d['stat']}, Combined Score: {d['score']}) — {d['mechanism']} ([PubMed]({d['pubmed']}))")
    if not attr_df.empty:
        lines.append("\n## Top Biomarker Drivers for This Sample")
        for _, r in attr_df.head(8).iterrows():
            direction = "toward ALS-SG" if r["Contribution"] >= 0 else "toward ALS-Ox"
            lines.append(f"- `{r['Gene_Symbol']}` (Entrez {r['Entrez_ID']}): `{r['Contribution']:+.3f}` ({direction})")
    lines.append("\n---\n*Disclaimer: Research Use Only (RUO). Not validated for clinical diagnosis or prescribing.*")
    return "\n".join(lines).encode("utf-8")


def render_single_report(sample_label: str, pred: int, conf: float, matched: int, total_n: int, attr_df: pd.DataFrame):
    info = SUBTYPE_META[pred]
    st.subheader(f"Research Stratification Card — {sample_label}")

    coverage_ratio = matched / max(total_n, 1)
    if coverage_ratio < 0.80:
        st.warning(
            f"QC Alert: Only {matched}/{total_n} panel biomarkers ({coverage_ratio:.0%}) matched. "
            "Verify Whole-Blood tissue type (non-PBMC) and Log2(CPM+1) normalization."
        )

    c1, c2, c3 = st.columns(3)
    c1.metric("Predicted Subtype", info["short"], info["code"])
    c2.metric("Model Confidence", f"{conf:.1%}")
    c3.metric("Active Panel Coverage", f"{matched} / {total_n} genes")
    st.progress(min(max(conf, 0.0), 1.0))

    left, right = st.columns(2)
    with left:
        st.markdown("#### Enriched Biological Pathway")
        st.info(info["pathway"])
        st.markdown("#### Matched LINCS L1000 Compounds")
        for d in info["drugs"]:
            st.markdown(f"- **[{d['name']}]({d['pubmed']})** — {d['stat']}  \n  *{d['mechanism']}*")

    with right:
        st.markdown("#### Explainable ML: Top Biomarker Drivers")
        if not attr_df.empty:
            top_k = attr_df.head(10).iloc[::-1]
            fig, ax = plt.subplots(figsize=(6, 3.8), dpi=130)
            colors = ["#2575fc" if v >= 0 else "#e07a5f" for v in top_k["Contribution"]]
            ax.barh(top_k["Gene_Symbol"], top_k["Contribution"], color=colors)
            ax.axvline(0, color="#666666", lw=0.9)
            ax.set_xlabel("Weighted Attribution  (← ALS-Ox  |  ALS-SG →)")
            ax.set_title("Per-Sample Gene Contributions")
            plt.tight_layout()
            st.pyplot(fig)
            plt.close(fig)

    report_bytes = build_research_report_md(sample_label, pred, conf, matched, total_n, attr_df)
    st.download_button(
        "Download Research Report (.md)",
        data=report_bytes,
        file_name=f"AXIS_Report_{sample_label.replace(' ', '_')}.md",
        mime="text/markdown",
    )


# ---------------------------------------------------------------------------
# Main App
# ---------------------------------------------------------------------------
def main():
    st.title("🧬 Team AXIS — Adaptive eXpression & Intervention System")
    st.caption(
        "Research & Drug Discovery Platform (RUO) | Blood Transcriptomic Stratification & Subtype-Matched Drug Repurposing"
    )

    if not os.path.exists(DEFAULT_MODEL_PATH):
        st.error(f"Model file missing at {DEFAULT_MODEL_PATH}. Run 03_train_and_validate_ml.py first.")
        return

    pipe, gene_cols = load_default_model()
    panel_df = load_default_panel()

    # Sidebar: Dynamic Biomarker Panel Manager & Model Hot-Swap
    with st.sidebar:
        st.header("AXIS Model & Panel Manager")
        st.caption(
            "Future-proof architecture: when your biomarker panel scales (20 → 50 → 100+ genes), "
            "upload the updated `.pkl` and panel `.csv` below to hot-swap immediately."
        )
        custom_pkl = st.file_uploader("Hot-swap Classifier (.pkl)", type=["pkl"])
        custom_panel = st.file_uploader("Hot-swap Biomarker Panel (.csv)", type=["csv"])

        if custom_pkl is not None:
            try:
                loaded = pickle.load(custom_pkl)
                pipe = loaded["pipeline"]
                gene_cols = [str(c) for c in loaded["gene_columns"]]
                st.success("Loaded custom classifier (.pkl)")
            except Exception as exc:
                st.error(f"Invalid .pkl model: {exc}")

        if custom_panel is not None:
            try:
                panel_df = pd.read_csv(custom_panel)
                panel_df["Entrez_ID"] = panel_df["Entrez_ID"].astype(str).str.strip()
                panel_df["Gene_Symbol"] = panel_df["Gene_Symbol"].astype(str).str.strip()
                st.success(f"Loaded custom panel ({len(panel_df)} genes)")
            except Exception as exc:
                st.error(f"Invalid panel CSV: {exc}")

        active_panel = extract_active_panel_from_model(pipe, gene_cols, panel_df)
        n_panel = len(active_panel)

        st.metric("Active Biomarker Panel", f"{n_panel} Genes")
        st.markdown("---")
        st.markdown("**Scope:** Research Use Only (RUO)  \n**Primary Cohort:** GSE234297 (N=96 sALS)  \n**External Validated:** GSE112680 (N=376)")

    ref_df = load_cohort_reference(tuple(gene_cols))
    n_panel = len(active_panel)
    sym_to_entrez = dict(zip(active_panel["Gene_Symbol"], active_panel["Entrez_ID"]))

    tab1, tab2, tab3, tab4, tab5 = st.tabs(
        [
            "🔬 Single-Sample Analysis",
            "📊 Batch Cohort (Trial Builder)",
            "💊 Drug Repurposing (L1000)",
            "🕸️ Mechanistic PPI (STRING-db)",
            f"🧬 Active {n_panel}-Gene Panel & Benchmarks",
        ]
    )

    # ------------------------------------------------------------------
    # TAB 1: Single-Sample Analysis
    # ------------------------------------------------------------------
    with tab1:
        mode = st.radio(
            "Input Source:",
            ["Upload External Sample CSV", "Select GSE234297 Reference Sample"],
            horizontal=True,
        )

        if mode == "Upload External Sample CSV":
            st.download_button(
                f"Download Dynamic {n_panel}-Gene Sample Template (.csv)",
                data=build_template_csv(active_panel, ref_df),
                file_name=f"AXIS_{n_panel}gene_template.csv",
                mime="text/csv",
            )
            uploaded = st.file_uploader(
                f"Upload sample CSV (columns: Entrez_ID or Gene_Symbol, plus Log2_CPM_Expression)",
                type=["csv"],
                key="single_csv",
            )
            if uploaded is not None:
                df_in = pd.read_csv(uploaded)
                if "Log2_CPM_Expression" not in df_in.columns:
                    st.error("CSV must contain a 'Log2_CPM_Expression' column.")
                else:
                    if "Entrez_ID" not in df_in.columns and "Gene_Symbol" in df_in.columns:
                        df_in["Entrez_ID"] = df_in["Gene_Symbol"].astype(str).str.strip().map(sym_to_entrez)

                    row_vec = pd.Series(0.0, index=gene_cols)
                    # Pre-fill missing genes with cohort median when available to prevent zero-skew
                    if not ref_df.empty:
                        for eid in active_panel["Entrez_ID"]:
                            if eid in ref_df.columns:
                                row_vec[eid] = float(ref_df[eid].median())

                    matched = 0
                    for _, r in df_in.iterrows():
                        eid = str(r.get("Entrez_ID", "")).strip()
                        if eid in row_vec.index:
                            row_vec[eid] = float(r["Log2_CPM_Expression"])
                            matched += 1

                    row_df = pd.DataFrame([row_vec], columns=gene_cols)
                    pred = int(pipe.predict(row_df)[0])
                    prob_sg = float(pipe.predict_proba(row_df)[0, 1])
                    conf = prob_sg if pred == 1 else (1.0 - prob_sg)
                    attr_df = compute_gene_attributions(pipe, row_df, active_panel)
                    render_single_report(uploaded.name, pred, conf, matched, n_panel, attr_df)

        else:
            if ref_df.empty:
                st.warning("GSE234297_gene_raw_counts.txt.gz not found in project directory.")
            else:
                sample_list = ref_df.index.tolist()
                default_idx = next((i for i, s in enumerate(sample_list) if "case27" in s.lower()), 0)
                chosen = st.selectbox("Select sALS sample:", sample_list, index=default_idx)
                if st.button("Run Stratification & Attribution", type="primary"):
                    row_df = ref_df.loc[[chosen]]
                    pred = int(pipe.predict(row_df)[0])
                    prob_sg = float(pipe.predict_proba(row_df)[0, 1])
                    conf = prob_sg if pred == 1 else (1.0 - prob_sg)
                    attr_df = compute_gene_attributions(pipe, row_df, active_panel)
                    render_single_report(chosen, pred, conf, n_panel, n_panel, attr_df)

    # ------------------------------------------------------------------
    # TAB 2: Batch Cohort Stratification (Trial Arm Builder)
    # ------------------------------------------------------------------
    with tab2:
        st.markdown(
            f"Upload a multi-sample expression matrix (`Gene_Symbol` or `Entrez_ID` as the first column, "
            f"sample IDs as remaining columns) to stratify an entire cohort using the active **{n_panel}-gene panel**."
        )
        apply_z = st.checkbox(
            "Apply Cross-Platform Z-Score Alignment (recommended for external microarray/NextSeq cohorts)",
            value=True,
        )
        batch_file = st.file_uploader("Upload Multi-Sample Cohort Matrix (.csv)", type=["csv"], key="batch_csv")
        if batch_file is not None:
            mat = pd.read_csv(batch_file, index_col=0)
            mat.index = mat.index.astype(str).str.strip()
            # Map gene symbols -> Entrez IDs where applicable
            mapped_idx = [sym_to_entrez.get(idx, idx) for idx in mat.index]
            mat.index = mapped_idx
            mat = mat.groupby(mat.index).mean()

            panel_eids = active_panel["Entrez_ID"].tolist()
            matched_eids = [e for e in panel_eids if e in mat.index]
            st.info(f"Detected **{mat.shape[1]} samples** | Matched **{len(matched_eids)}/{n_panel}** active panel biomarkers.")

            if len(matched_eids) == 0:
                st.error("No panel biomarkers matched the first column (use HGNC symbols or Entrez IDs).")
            else:
                sub = mat.loc[matched_eids].apply(pd.to_numeric, errors="coerce").fillna(0)
                if apply_z and not ref_df.empty and sub.shape[1] >= 3:
                    ext_mean = sub.mean(axis=1)
                    ext_std = sub.std(axis=1) + 1e-8
                    sub = sub.sub(ext_mean, axis=0).div(ext_std, axis=0)
                    for eid in sub.index:
                        if eid in ref_df.columns:
                            sub.loc[eid] = sub.loc[eid] * (ref_df[eid].std() + 1e-8) + ref_df[eid].mean()

                X_batch = pd.DataFrame(0.0, index=sub.columns, columns=gene_cols)
                if not ref_df.empty:
                    for eid in panel_eids:
                        if eid in ref_df.columns:
                            X_batch[eid] = float(ref_df[eid].median())
                for eid in sub.index:
                    if eid in X_batch.columns:
                        X_batch[eid] = sub.loc[eid].values

                preds = pipe.predict(X_batch)
                probs = pipe.predict_proba(X_batch)[:, 1]
                n_sg = int((preds == 1).sum())
                n_ox = int((preds == 0).sum())

                b1, b2, b3 = st.columns(3)
                b1.metric("Total Samples Stratified", len(preds))
                b2.metric("ALS-SG (Arm A: Withaferin A)", f"{n_sg} ({n_sg/len(preds):.1%})")
                b3.metric("ALS-Ox (Arm B: Exploratory)", f"{n_ox} ({n_ox/len(preds):.1%})")

                res_df = pd.DataFrame(
                    {
                        "Sample_ID": X_batch.index,
                        "Predicted_Subtype": ["ALS-SG / Interferon-Stress" if p == 1 else "ALS-Ox / Vascular-Immune" for p in preds],
                        "Prob_ALS_SG": np.round(probs, 4),
                        "Recommended_Trial_Arm": ["Arm A (Withaferin A / Celastrol)" if p == 1 else "Arm B (PHA-767491 Exploratory)" for p in preds],
                    }
                )
                st.dataframe(res_df, width="stretch")
                st.download_button(
                    "Download Stratified Trial Assignments (.csv)",
                    data=res_df.to_csv(index=False).encode("utf-8"),
                    file_name="AXIS_Batch_Trial_Stratification.csv",
                    mime="text/csv",
                )

    # ------------------------------------------------------------------
    # TAB 3: Drug Repurposing Explorer (LINCS L1000)
    # ------------------------------------------------------------------
    with tab3:
        st.subheader("Subtype-Matched LINCS L1000 Repurposing Candidates")
        if os.path.exists(DRUGS_CSV):
            drugs_df = pd.read_csv(DRUGS_CSV)
            sub_filter = st.multiselect(
                "Filter by Subtype:",
                options=drugs_df["Subtype"].unique().tolist(),
                default=drugs_df["Subtype"].unique().tolist(),
            )
            view_df = drugs_df[drugs_df["Subtype"].isin(sub_filter)]
            st.dataframe(view_df, width="stretch")
        else:
            st.info("Showing verified LINCS L1000 summary from GSE234297.")

        c_left, c_right = st.columns(2)
        with c_left:
            st.markdown("#### ALS-SG / Interferon-Stress (FDR < 0.05)")
            for d in SUBTYPE_META[1]["drugs"]:
                st.markdown(f"- **[{d['name']}]({d['pubmed']})** ({d['stat']}) — {d['mechanism']}")
        with c_right:
            st.markdown("#### ALS-Ox / Vascular-Immune (Exploratory)")
            for d in SUBTYPE_META[0]["drugs"]:
                st.markdown(f"- **[{d['name']}]({d['pubmed']})** ({d['stat']}) — {d['mechanism']}")

    # ------------------------------------------------------------------
    # TAB 4: Mechanistic PPI Network (STRING-db)
    # ------------------------------------------------------------------
    with tab4:
        st.subheader("STRING-db Protein-Protein Interaction Bridges")
        col_img, col_tbl = st.columns([1.15, 1])
        with col_img:
            if os.path.exists(PPI_IMG):
                st.image(PPI_IMG, caption="Human PPI Network (STRING-db, score >= 0.400)")
            else:
                st.info("Run 06_string_ppi_network.py to render string_ppi_network.png here.")

        with col_tbl:
            if os.path.exists(PPI_CSV):
                ppi_df = pd.read_csv(PPI_CSV)
                min_score = st.slider("Minimum STRING Confidence Score", 0.40, 0.95, 0.40, 0.05)
                filt_ppi = ppi_df[ppi_df["Combined_Score"] >= min_score]
                st.dataframe(filt_ppi, width="stretch")
            else:
                st.markdown(
                    "- **SOD1 ↔ RNF19A** (`0.954`) — E3 ligase targeting mutant SOD1\n"
                    "- **TARDBP ↔ FMR1** (`0.686`) — Core RNA-binding & TDP-43 bridge\n"
                    "- **IQGAP2 ↔ RELA / NFKB1** (`0.654` / `0.418`) — Withaferin A NF-κB axis\n"
                    "- **FMR1 ↔ TIA1 / DDX3X** (`0.648` / `0.568`) — Stress granule network"
                )

    # ------------------------------------------------------------------
    # TAB 5: Active Biomarker Panel & Cross-Cohort Benchmarks
    # ------------------------------------------------------------------
    with tab5:
        st.subheader(f"Active {n_panel}-Gene Biomarker Panel & Validation Benchmarks")
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("GSE234297 5-Fold CV AUC", "0.996", "94.8% Accuracy")
        m2.metric("GSE234297 Hold-Out AUC", "1.000", "20 / 20 Unseen")
        m3.metric("GSE112680 Dutch Whole Blood", "N = 376", "79.8% Ox / 20.2% SG")
        m4.metric("GSE115259 Italian PBMCs", "N = 11", "Tissue-Shift QC Proof")

        st.dataframe(
            active_panel.sort_values("Model_Weight", key=abs, ascending=False),
            width="stretch",
        )


if __name__ == "__main__":
    main()