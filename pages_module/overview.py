"""
Cohort Overview Page
====================
KPI metrics, demographic distributions, and clinical summary table.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np


PLOT_TEMPLATE = "plotly_dark"
ACCENT = "#00d4aa"
ACCENT_ALT = "#7c4dff"
COLORS_GRADE = ["#2ecc71", "#3498db", "#f1c40f", "#e67e22", "#e74c3c"]


def _metric_card(label: str, value: str, delta: str = "") -> str:
    delta_html = f'<div class="metric-delta">{delta}</div>' if delta else ""
    return f"""
    <div class="metric-card">
        <div class="metric-label">{label}</div>
        <div class="metric-value">{value}</div>
        {delta_html}
    </div>
    """


def render(data: dict):
    clinical = data["clinical"]
    mutations = data["mutations"]

    # ── Header ──────────────────────────────────────────────────────────
    st.markdown("""
    <div class="page-header">
        <h1>🏠 Cohort Overview</h1>
        <p>Summary of clinical characteristics and mutation burden across the SAPCS cohort</p>
    </div>
    """, unsafe_allow_html=True)

    # ── KPI Row ─────────────────────────────────────────────────────────
    col1, col2, col3, col4 = st.columns(4)
    with col1:
        st.markdown(_metric_card(
            "Total Patients",
            str(len(clinical)),
            f"Avg age {clinical['Age'].mean():.0f} yrs"
        ), unsafe_allow_html=True)
    with col2:
        st.markdown(_metric_card(
            "Median TMB",
            f"{clinical['TMB_mutations_per_Mb'].median():.1f}",
            "mutations / Mb"
        ), unsafe_allow_html=True)
    with col3:
        top_sub = clinical["Oncogenic_Subtype"].value_counts().idxmax()
        st.markdown(_metric_card(
            "Most Common Subtype",
            top_sub,
            f"{clinical['Oncogenic_Subtype'].value_counts().max()} patients"
        ), unsafe_allow_html=True)
    with col4:
        st.markdown(_metric_card(
            "Median PSA",
            f"{clinical['PSA_ng_ml'].median():.1f}",
            "ng/mL"
        ), unsafe_allow_html=True)

    st.markdown("<div style='height:1.5rem'></div>", unsafe_allow_html=True)

    # ── Charts row 1 ───────────────────────────────────────────────────
    col_a, col_b = st.columns(2)

    with col_a:
        st.markdown('<div class="section-card"><h3>ISUP Grade Group Distribution</h3>', unsafe_allow_html=True)
        grade_counts = clinical["ISUP_Grade_Group"].value_counts().sort_index()
        fig = go.Figure(go.Bar(
            x=[f"Grade {g}" for g in grade_counts.index],
            y=grade_counts.values,
            marker=dict(
                color=COLORS_GRADE,
                line=dict(width=0),
            ),
            text=grade_counts.values,
            textposition="outside",
            textfont=dict(color="#e0e0e0", size=13, family="Inter"),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)",
            plot_bgcolor="rgba(0,0,0,0)",
            height=340,
            margin=dict(l=40, r=20, t=20, b=40),
            yaxis=dict(title="Number of Patients", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title=""),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Tumor Mutational Burden Distribution</h3>', unsafe_allow_html=True)
        fig = px.histogram(
            clinical, x="TMB_mutations_per_Mb", nbins=25,
            color_discrete_sequence=[ACCENT],
            template=PLOT_TEMPLATE,
        )
        fig.update_layout(
            paper_bgcolor="rgba(0,0,0,0)",
            plot_bgcolor="rgba(0,0,0,0)",
            height=340,
            margin=dict(l=40, r=20, t=20, b=40),
            xaxis=dict(title="TMB (mutations/Mb)"),
            yaxis=dict(title="Count", gridcolor="rgba(255,255,255,0.06)"),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Charts row 2 ───────────────────────────────────────────────────
    col_c, col_d = st.columns(2)

    with col_c:
        st.markdown('<div class="section-card"><h3>Age Distribution</h3>', unsafe_allow_html=True)
        fig = px.histogram(
            clinical, x="Age", nbins=20,
            color_discrete_sequence=[ACCENT_ALT],
            template=PLOT_TEMPLATE,
        )
        fig.update_layout(
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=300, margin=dict(l=40, r=20, t=20, b=40),
            xaxis=dict(title="Age (years)"),
            yaxis=dict(title="Count", gridcolor="rgba(255,255,255,0.06)"),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_d:
        st.markdown('<div class="section-card"><h3>Ethnicity Distribution</h3>', unsafe_allow_html=True)
        eth_counts = clinical["Ethnicity"].value_counts()
        fig = go.Figure(go.Pie(
            labels=eth_counts.index,
            values=eth_counts.values,
            hole=0.55,
            marker=dict(colors=["#00d4aa", "#7c4dff", "#ff6b6b", "#ffd93d"]),
            textinfo="label+percent",
            textfont=dict(size=12, color="#e0e0e0"),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)",
            height=300, margin=dict(l=20, r=20, t=20, b=20),
            showlegend=False,
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Clinical table ─────────────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Clinical Data Summary</h3>', unsafe_allow_html=True)

    col_f1, col_f2 = st.columns([1, 3])
    with col_f1:
        grade_filter = st.multiselect(
            "Filter by Grade Group",
            options=sorted(clinical["ISUP_Grade_Group"].unique()),
            default=sorted(clinical["ISUP_Grade_Group"].unique()),
        )
    with col_f2:
        search = st.text_input("Search Patient ID", placeholder="e.g. SAPCS-012")

    filtered = clinical[clinical["ISUP_Grade_Group"].isin(grade_filter)]
    if search:
        filtered = filtered[filtered["Patient_ID"].str.contains(search, case=False)]

    st.dataframe(
        filtered.style.format({
            "PSA_ng_ml": "{:.1f}",
            "TMB_mutations_per_Mb": "{:.2f}",
        }),
        use_container_width=True,
        height=350,
    )
    st.markdown('</div>', unsafe_allow_html=True)
