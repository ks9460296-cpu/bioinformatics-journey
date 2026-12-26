"""
Team AXIS (Adaptive eXpression & Intervention System) — Research & Drug Discovery Platform (v2.1 UI)
Strictly Research Use Only (RUO) | Clinical-Trial Stratification & Drug Repurposing Engine
"""

import os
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
    initial_sidebar_state="expanded",
)

# ---------------------------------------------------------------------------
# Custom Biotech SaaS Interface Styling (Deep Navy & Electric Cyan Theme)
# ---------------------------------------------------------------------------
st.markdown(
    """
    <style>
    /* Global canvas & typography */
    .stApp {
        background: radial-gradient(circle at top right, #0f213d 0%, #09111f 48%, #060b14 100%);
        color: #e6eef8;
    }
    section[data-testid="stSidebar"] {
        background: #0b1424;
        border-right: 1px solid rgba(56, 189, 248, 0.16);
    }

    /* Hero header banner */
    .axis-hero {
        background: linear-gradient(135deg, rgba(16, 38, 72, 0.92) 0%, rgba(11, 22, 42, 0.96) 100%);
        border: 1px solid rgba(56, 189, 248, 0.28);
        border-radius: 16px;
        padding: 24px 28px;
        margin-bottom: 20px;
        box-shadow: 0 12px 32px rgba(0, 0, 0, 0.35);
    }
    .axis-kicker {
        font-size: 0.78rem;
        letter-spacing: 0.14em;
        text-transform: uppercase;
        color: #38bdf8;
        font-weight: 600;
        margin-bottom: 6px;
    }
    .axis-title {
        font-size: 2.05rem;
        font-weight: 700;
        color: #f8fafc;
        margin: 0 0 8px 0;
        line-height: 1.2;
    }
    .axis-sub {
        font-size: 0.98rem;
        color: #94a3b8;
        margin: 0 0 14px 0;
    }
    .axis-pill-row {
        display: flex;
        flex-wrap: wrap;
        gap: 8px;
    }
    .axis-pill {
        background: rgba(56, 189, 248, 0.12);
        border: 1px solid rgba(56, 189, 248, 0.32);
        color: #bae6fd;
        font-size: 0.78rem;
        padding: 4px 11px;
        border-radius: 999px;
        font-weight: 500;
    }
    .axis-pill-amber {
        background: rgba(245, 158, 11, 0.14);
        border: 1px solid rgba(245, 158, 11, 0.36);
        color: #fde68a;
    }

    /* Subtype decision banner */
    .axis-result-banner {
        border-radius: 14px;
        padding: 18px 22px;
        margin: 12px 0 18px 0;
        border-left: 5px solid #38bdf8;
        background: rgba(15, 31, 56, 0.85);
        border-top: 1px solid rgba(148, 163, 184, 0.16);
        border-right: 1px solid rgba(148, 163, 184, 0.16);
        border-bottom: 1px solid rgba(148, 163, 184, 0.16);
    }
    .axis-result-ox {
        border-left-color: #f59e0b;
    }

    /* Styled info & drug cards */
    .axis-card {
        background: rgba(15, 25, 45, 0.82);
        border: 1px solid rgba(148, 163, 184, 0.18);
        border-radius: 12px;
        padding: 16px 18px;
        margin-bottom: 12px;
    }
    .axis-card h4 {
        margin: 0 0 6px 0;
        color: #f1f5f9;
        font-size: 1.0rem;
    }
    .axis-card p {
        margin: 0;
        color: #cbd5e1;
        font-size: 0.9rem;
        line-height: 1.5;
    }
    .axis-drug-tag {
        display: inline-block;
        font-size: 0.74rem;
        padding: 2px 8px;
        border-radius: 6px;
        background: rgba(56, 189, 248, 0.16);
        color: #7dd3fc;
        margin-bottom: 6px;
        font-weight: 600;
    }
    .axis-drug-tag-exp {
        background: rgba(245, 158, 11, 0.16);
        color: #fcd34d;
    }

    /* Metric cards polish */
    div[data-testid="stMetric"] {
        background: rgba(15, 27, 48, 0.86);
        border: 1px solid rgba(56, 189, 248, 0.2);
        border-radius: 12px;
        padding: 14px 16px;
    }
    div[data-testid="stMetricLabel"] {
        color: #94a3b8 !important;
        font-size: 0.82rem !important;
    }
    div[data-testid="stMetricValue"] {
        color: #f8fafc !important;
    }

    /* Tabs polish */
    button[data-baseweb="tab"] {
        background: rgba(15, 27, 48, 0.55) !important;
        border-radius: 10px 10px 0 0 !important;
        padding: 8px 16px !important;
        color: #cbd5e1 !important;
        font-weight: 500 !important;
    }
    button[data-baseweb="tab"][aria-selected="true"] {
        background: rgba(56, 189, 248, 0.16) !important;
        color: #38bdf8 !important;
        border-bottom: 2px solid #38bdf8 !important;
    }

    /* Buttons polish */
    .stButton > button, .stDownloadButton > button {
        border-radius: 10px !important;
        font-weight: 600 !important;
    }
    </style>
    """,
    unsafe_allow_html=True,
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
        "pathway": "Stress Granule Assembly (C9ORF72, TIA1, DDX3X; Adj. p = 2.32e-4) & Defense Response to Virus (Adj. p = 2.58e-6)",
        "drugs": [
            {
                "name": "Withaferin A",
                "stat": "Adj. p = 5.82e-8 · FDR < 0.05",
                "exploratory": False,
                "score": 477.55,
                "mechanism": "NF-kB inhibitor; induces autophagy and mitigates TDP-43 pathology in ALS/FTLD models.",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/33078279/",
            },
            {
                "name": "Celastrol",
                "stat": "Adj. p = 6.19e-4 · FDR < 0.05",
                "exploratory": False,
                "score": 153.45,
                "mechanism": "HSP70 activator; reduces glial neuroinflammation and extends survival in SOD1-G93A mice.",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/16909005/",
            },
        ],
    },
    0: {
        "short": "ALS-Ox / Vascular-Immune",
        "code": "Subtype 2 (ALS-Ox)",
        "pathway": "Hydrogen Peroxide Catabolic Process (HBM, HBA1, HBQ1; Adj. p = 2.26e-5) & Complement Activation (Adj. p = 0.051)",
        "drugs": [
            {
                "name": "PHA-767491",
                "stat": "Adj. p = 0.108 · Exploratory",
                "exploratory": True,
                "score": 932.21,
                "mechanism": "CDC7 kinase inhibitor; blocks pathological TDP-43 phosphorylation in ALS/FTD models.",
                "pubmed": "https://pubmed.ncbi.nlm.nih.gov/33525757/",
            },
            {
                "name": "Docetaxel",
                "stat": "Adj. p = 0.108 · Exploratory",
                "exploratory": True,
                "score": 799.14,
                "mechanism": "Microtubule-stabilizing compound ranked via LINCS L1000 signature reversal.",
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


def render_drug_cards(drugs: list):
    for d in drugs:
        tag_cls = "axis-drug-tag axis-drug-tag-exp" if d["exploratory"] else "axis-drug-tag"
        st.markdown(
            f"""
            <div class="axis-card">
                <span class="{tag_cls}">{d['stat']} · Score {d['score']}</span>
                <h4>{d['name']}</h4>
                <p>{d['mechanism']} <a href="{d['pubmed']}" target="_blank" style="color:#38bdf8; text-decoration:none; font-weight:600;">PubMed ↗</a></p>
            </div>
            """,
            unsafe_allow_html=True,
        )


def render_single_report(sample_label: str, pred: int, conf: float, matched: int, total_n: int, attr_df: pd.DataFrame):
    info = SUBTYPE_META[pred]
    banner_cls = "axis-result-banner" if pred == 1 else "axis-result-banner axis-result-ox"
    accent_hex = "#38bdf8" if pred == 1 else "#f59e0b"

    st.markdown(
        f"""
        <div class="{banner_cls}">
            <div style="font-size:0.76rem; letter-spacing:0.12em; text-transform:uppercase; color:{accent_hex}; font-weight:600;">
                Stratification Output · {sample_label}
            </div>
            <div style="font-size:1.45rem; font-weight:700; color:#f8fafc; margin-top:4px;">
                {info['short']} <span style="font-size:0.95rem; font-weight:500; color:#94a3b8;">({info['code']})</span>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    coverage_ratio = matched / max(total_n, 1)
    if coverage_ratio < 0.80:
        st.warning(
            f"QC Alert: Only {matched}/{total_n} panel biomarkers ({coverage_ratio:.0%}) matched. "
            "Verify Whole-Blood tissue type (non-PBMC) and Log2(CPM+1) normalization."
        )

    c1, c2, c3 = st.columns(3)
    c1.metric("Predicted Subtype", info["short"].split(" / ")[0], info["code"])
    c2.metric("Model Confidence", f"{conf:.1%}")
    c3.metric("Active Panel Coverage", f"{matched} / {total_n} genes")
    st.progress(min(max(conf, 0.0), 1.0))

    st.write("")
    left, right = st.columns([1.05, 1.0])
    with left:
        st.markdown("#### Enriched Biological Pathway")
        st.markdown(
            f'<div class="axis-card"><p>{info["pathway"]}</p></div>',
            unsafe_allow_html=True,
        )
        st.markdown("#### Matched LINCS L1000 Compounds")
        render_drug_cards(info["drugs"])

    with right:
        st.markdown("#### Explainable ML: Top Biomarker Drivers")
        if not attr_df.empty:
            top_k = attr_df.head(10).iloc[::-1]
            fig, ax = plt.subplots(figsize=(6.2, 4.1), dpi=140)
            fig.patch.set_facecolor("#0f192d")
            ax.set_facecolor("#0f192d")
            colors = ["#38bdf8" if v >= 0 else "#f59e0b" for v in top_k["Contribution"]]
            ax.barh(top_k["Gene_Symbol"], top_k["Contribution"], color=colors, height=0.68)
            ax.axvline(0, color="#64748b", lw=1.0, linestyle="--")
            ax.set_xlabel("Weighted Attribution  (← ALS-Ox  |  ALS-SG →)", color="#cbd5e1", fontsize=9.5)
            ax.set_title("Per-Sample Gene Contributions", color="#f8fafc", fontsize=11, pad=10)
            ax.tick_params(colors="#cbd5e1", labelsize=9)
            for spine in ["top", "right"]:
                ax.spines[spine].set_visible(False)
            for spine in ["left", "bottom"]:
                ax.spines[spine].set_color("#334155")
            ax.grid(axis="x", color="#1e293b", linestyle=":", linewidth=0.8)
            ax.set_axisbelow(True)
            plt.tight_layout()
            st.pyplot(fig)
            plt.close(fig)

    report_bytes = build_research_report_md(sample_label, pred, conf, matched, total_n, attr_df)
    st.download_button(
        "⬇ Download Research Report (.md)",
        data=report_bytes,
        file_name=f"AXIS_Report_{sample_label.replace(' ', '_')}.md",
        mime="text/markdown",
    )


# ---------------------------------------------------------------------------
# Main App
# ---------------------------------------------------------------------------
def main():
    if not os.path.exists(DEFAULT_MODEL_PATH):
        st.error(f"Model file missing at {DEFAULT_MODEL_PATH}. Run 03_train_and_validate_ml.py first.")
        return

    pipe, gene_cols = load_default_model()
    panel_df = load_default_panel()

    # Sidebar: Dynamic Biomarker Panel Manager & Model Hot-Swap
    with st.sidebar:
        st.markdown("### 🧬 Team AXIS Controls")
        st.caption(
            "Dynamic N-gene architecture: hot-swap a retrained `.pkl` and panel `.csv` "
            "(20 → 50 → 100+ genes) without changing any code."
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
        st.markdown(
            """
            <div class="axis-card" style="margin-top:12px;">
                <h4>Platform Guardrails</h4>
                <p>
                <b>Scope:</b> Research & Drug Discovery (RUO)<br>
                <b>Primary Train:</b> GSE234297 (N = 96 sALS)<br>
                <b>External WB:</b> GSE112680 (N = 376)<br>
                <b>External PBMC:</b> GSE115259 (N = 11)
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    # Top Hero Header
    st.markdown(
        f"""
        <div class="axis-hero">
            <div class="axis-kicker">Team AXIS · Adaptive eXpression & Intervention System</div>
            <div class="axis-title">Precision Transcriptomic Stratification & Drug Discovery</div>
            <div class="axis-sub">
                Blood-derived molecular subtyping, dynamic {n_panel}-gene biomarker compression, STRING-db mechanistic bridging, and LINCS L1000 compound matching.
            </div>
            <div class="axis-pill-row">
                <span class="axis-pill">Active Panel: {n_panel} Biomarkers</span>
                <span class="axis-pill">CV ROC-AUC: 0.996</span>
                <span class="axis-pill">Cross-Cohort Validated: N = 387</span>
                <span class="axis-pill axis-pill-amber">Research Use Only (RUO)</span>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    ref_df = load_cohort_reference(tuple(gene_cols))
    sym_to_entrez = dict(zip(active_panel["Gene_Symbol"], active_panel["Entrez_ID"]))

    tab1, tab2, tab3, tab4, tab5 = st.tabs(
        [
            "🔬 Single-Sample Analysis",
            "📊 Batch Trial Stratification",
            "💊 Drug Repurposing (L1000)",
            "🕸️ Mechanistic PPI (STRING-db)",
            f"🧬 {n_panel}-Gene Panel & Benchmarks",
        ]
    )

    # ------------------------------------------------------------------
    # TAB 1: Single-Sample Analysis
    # ------------------------------------------------------------------
    with tab1:
        mode = st.radio(
            "Select Input Mode:",
            ["Upload External Sample CSV", "Inspect GSE234297 Reference Sample"],
            horizontal=True,
        )

        if mode == "Upload External Sample CSV":
            col_dl, col_up = st.columns([1, 2])
            with col_dl:
                st.markdown("#### 1. Template Format")
                st.caption(f"Auto-generated for the currently loaded {n_panel}-gene panel.")
                st.download_button(
                    f"⬇ Download {n_panel}-Gene Template (.csv)",
                    data=build_template_csv(active_panel, ref_df),
                    file_name=f"AXIS_{n_panel}gene_template.csv",
                    mime="text/csv",
                )
            with col_up:
                st.markdown("#### 2. Upload Sample Expression CSV")
                uploaded = st.file_uploader(
                    "Columns required: Entrez_ID or Gene_Symbol, plus Log2_CPM_Expression",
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
                c_sel, c_btn = st.columns([2, 1])
                with c_sel:
                    chosen = st.selectbox("Select sALS Cohort Sample:", sample_list, index=default_idx)
                with c_btn:
                    st.write("")
                    st.write("")
                    run_clicked = st.button("Run Stratification & Attribution", type="primary")
                if run_clicked:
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
            f"""
            <div class="axis-card">
                <h4>Clinical Trial Arm Stratification (Multi-Sample Matrix)</h4>
                <p>Upload a wide CSV matrix (first column: <code>Gene_Symbol</code> or <code>Entrez_ID</code>; remaining columns: sample IDs) to assign an entire cohort using the active <b>{n_panel}-gene panel</b>.</p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        apply_z = st.checkbox(
            "Apply Cross-Platform Z-Score Alignment (recommended for external microarray / NextSeq cohorts)",
            value=True,
        )
        batch_file = st.file_uploader("Upload Multi-Sample Cohort Matrix (.csv)", type=["csv"], key="batch_csv")
        if batch_file is not None:
            mat = pd.read_csv(batch_file, index_col=0)
            mat.index = mat.index.astype(str).str.strip()
            mat.index = [sym_to_entrez.get(idx, idx) for idx in mat.index]
            mat = mat.groupby(mat.index).mean()

            panel_eids = active_panel["Entrez_ID"].tolist()
            matched_eids = [e for e in panel_eids if e in mat.index]
            st.info(f"Detected **{mat.shape[1]} samples** · Matched **{len(matched_eids)} / {n_panel}** active biomarkers.")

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
                    "⬇ Download Stratified Trial Assignments (.csv)",
                    data=res_df.to_csv(index=False).encode("utf-8"),
                    file_name="AXIS_Batch_Trial_Stratification.csv",
                    mime="text/csv",
                )

    # ------------------------------------------------------------------
    # TAB 3: Drug Repurposing Explorer (LINCS L1000)
    # ------------------------------------------------------------------
    with tab3:
        st.markdown("#### Subtype-Matched LINCS L1000 Compound Rankings")
        c_left, c_right = st.columns(2)
        with c_left:
            st.markdown("##### ALS-SG / Interferon-Stress (Validated FDR < 0.05)")
            render_drug_cards(SUBTYPE_META[1]["drugs"])
        with c_right:
            st.markdown("##### ALS-Ox / Vascular-Immune (Exploratory Hypothesis)")
            render_drug_cards(SUBTYPE_META[0]["drugs"])

        if os.path.exists(DRUGS_CSV):
            st.markdown("#### Full LINCS L1000 Perturbation Table")
            drugs_df = pd.read_csv(DRUGS_CSV)
            sub_filter = st.multiselect(
                "Filter by Subtype:",
                options=drugs_df["Subtype"].unique().tolist(),
                default=drugs_df["Subtype"].unique().tolist(),
            )
            st.dataframe(drugs_df[drugs_df["Subtype"].isin(sub_filter)], width="stretch")

    # ------------------------------------------------------------------
    # TAB 4: Mechanistic PPI Network (STRING-db)
    # ------------------------------------------------------------------
    with tab4:
        st.markdown("#### STRING-db Mechanistic Bridges (Blood Panel ↔ ALS & Drug Targets)")
        col_img, col_tbl = st.columns([1.15, 1])
        with col_img:
            if os.path.exists(PPI_IMG):
                st.image(PPI_IMG, caption="Human Protein-Protein Interaction Network (STRING-db, score >= 0.400)")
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
                    """
                    <div class="axis-card">
                        <h4>Key Validated Bridges</h4>
                        <p>
                        • <b>SOD1 ↔ RNF19A</b> (0.954) — E3 ligase targeting mutant SOD1<br>
                        • <b>TARDBP ↔ FMR1</b> (0.686) — Core RNA-binding & TDP-43 bridge<br>
                        • <b>IQGAP2 ↔ RELA / NFKB1</b> (0.654 / 0.418) — Withaferin A NF-κB axis<br>
                        • <b>FMR1 ↔ TIA1 / DDX3X</b> (0.648 / 0.568) — Stress granule network
                        </p>
                    </div>
                    """,
                    unsafe_allow_html=True,
                )

    # ------------------------------------------------------------------
    # TAB 5: Active Biomarker Panel & Cross-Cohort Benchmarks
    # ------------------------------------------------------------------
    with tab5:
        st.markdown(f"#### Active {n_panel}-Gene Biomarker Panel & Cross-Cohort Benchmarks")
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("GSE234297 5-Fold CV AUC", "0.996", "94.8% Accuracy")
        m2.metric("GSE234297 Hold-Out AUC", "1.000", "20 / 20 Unseen")
        m3.metric("GSE112680 Dutch Whole Blood", "N = 376", "79.8% Ox / 20.2% SG")
        m4.metric("GSE115259 Italian PBMCs", "N = 11", "Tissue-Shift QC Proof")

        st.write("")
        st.dataframe(
            active_panel.sort_values("Model_Weight", key=abs, ascending=False),
            width="stretch",
        )


if __name__ == "__main__":
    main()