"""
Mutational Signatures Page
==========================
Signature contributions, 96-trinucleotide profile, correlations, grade associations.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import pandas as pd
import numpy as np


PLOT_TEMPLATE = "plotly_dark"

SIG_COLORS = {
    "SBS1":  "#00d4aa",
    "SBS5":  "#3498db",
    "SBS8":  "#e74c3c",
    "SBS18": "#f39c12",
    "SBS40": "#9b59b6",
    "SBS44": "#1abc9c",
}

# 6 substitution type colors for 96-trinucleotide plot
SUB_TYPE_COLORS = {
    "C>A": "#3498db",
    "C>G": "#2c3e50",
    "C>T": "#e74c3c",
    "T>A": "#95a5a6",
    "T>C": "#2ecc71",
    "T>G": "#e91e63",
}

GRADE_COLORS = {1: "#2ecc71", 2: "#3498db", 3: "#f1c40f", 4: "#e67e22", 5: "#e74c3c"}


def render(data: dict):
    clinical = data["clinical"]
    signatures = data["signatures"]
    sig_profile = data["signature_profile"]

    st.markdown("""
    <div class="page-header">
        <h1>📊 Mutational Signatures</h1>
        <p>COSMIC SBS signature decomposition and association with clinical features</p>
    </div>
    """, unsafe_allow_html=True)

    # ── Per-patient signature stacked bar ──────────────────────────────
    st.markdown('<div class="section-card"><h3>Per-Patient Signature Contributions (sorted by Grade Group)</h3>',
                unsafe_allow_html=True)

    # Merge with grade, sort
    sig_merged = signatures.merge(clinical[["Patient_ID", "ISUP_Grade_Group"]], on="Patient_ID")
    patient_order = sig_merged.drop_duplicates("Patient_ID").sort_values(
        ["ISUP_Grade_Group", "Patient_ID"]
    )["Patient_ID"].tolist()

    fig = go.Figure()
    for sig_name in SIG_COLORS:
        subset = sig_merged[sig_merged["Signature"] == sig_name].set_index("Patient_ID").reindex(patient_order)
        fig.add_trace(go.Bar(
            x=list(range(len(patient_order))),
            y=subset["Contribution"].values,
            name=sig_name,
            marker_color=SIG_COLORS[sig_name],
            hovertext=[f"{pid}<br>{sig_name}: {c:.1%}" for pid, c in
                       zip(patient_order, subset["Contribution"].values)],
            hoverinfo="text",
        ))

    # Add grade group separators
    grade_counts = clinical.set_index("Patient_ID").loc[patient_order]["ISUP_Grade_Group"]
    cum = 0
    for grade in sorted(grade_counts.unique()):
        n = (grade_counts == grade).sum()
        fig.add_vline(x=cum - 0.5, line=dict(color="rgba(255,255,255,0.15)", width=1, dash="dot"))
        fig.add_annotation(x=cum + n / 2, y=1.05, text=f"Grade {grade}",
                          showarrow=False, font=dict(size=10, color="#8892a4"), yref="paper")
        cum += n

    fig.update_layout(
        barmode="stack",
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=380, margin=dict(l=50, r=20, t=30, b=40),
        xaxis=dict(title="Patients", showticklabels=False),
        yaxis=dict(title="Relative Contribution", gridcolor="rgba(255,255,255,0.06)",
                   range=[0, 1]),
        legend=dict(orientation="h", yanchor="bottom", y=-0.18, xanchor="center", x=0.5,
                    font=dict(size=11, color="#e0e0e0")),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── 96-Trinucleotide Profile ───────────────────────────────────────
    st.markdown('<div class="section-card"><h3>96-Trinucleotide Mutational Signature Profiles</h3>',
                unsafe_allow_html=True)

    selected_sig = st.selectbox("Select Signature", list(SIG_COLORS.keys()), index=0)

    profile = sig_profile[sig_profile["Signature"] == selected_sig].copy()

    # Extract substitution type from trinucleotide context
    profile["Sub_Type"] = profile["Trinucleotide"].str.extract(r'\[(.+?)\]')[0]
    profile["Color"] = profile["Sub_Type"].map(SUB_TYPE_COLORS)

    fig = go.Figure(go.Bar(
        x=list(range(96)),
        y=profile["Probability"].values,
        marker=dict(color=profile["Color"].values, line=dict(width=0)),
        hovertext=[f"{ctx}<br>Prob: {p:.4f}" for ctx, p in
                   zip(profile["Trinucleotide"], profile["Probability"])],
        hoverinfo="text",
    ))

    # Add substitution type labels with colored rectangles
    sub_types = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
    for i, sub in enumerate(sub_types):
        fig.add_annotation(
            x=i * 16 + 8, y=1.08, text=sub,
            showarrow=False, font=dict(size=10, color=SUB_TYPE_COLORS[sub], family="monospace"),
            yref="paper",
        )
        fig.add_vrect(x0=i * 16 - 0.5, x1=(i + 1) * 16 - 0.5,
                      fillcolor=SUB_TYPE_COLORS[sub], opacity=0.04, line_width=0)

    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=300, margin=dict(l=50, r=20, t=30, b=30),
        xaxis=dict(title="Trinucleotide Context", showticklabels=False),
        yaxis=dict(title="Probability", gridcolor="rgba(255,255,255,0.06)"),
        showlegend=False,
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Row 3: Correlation + Grade association ─────────────────────────
    col_a, col_b = st.columns(2)

    with col_a:
        st.markdown('<div class="section-card"><h3>Signature Correlation Matrix</h3>', unsafe_allow_html=True)
        sig_pivot = signatures.pivot(index="Patient_ID", columns="Signature", values="Contribution")
        corr = sig_pivot.corr()

        fig = go.Figure(go.Heatmap(
            z=corr.values,
            x=corr.columns.tolist(),
            y=corr.index.tolist(),
            colorscale=[[0, "#e74c3c"], [0.5, "#0e1117"], [1, "#00d4aa"]],
            zmin=-1, zmax=1,
            hovertemplate="%{y} vs %{x}<br>r = %{z:.2f}<extra></extra>",
            colorbar=dict(title="r", titlefont=dict(color="#e0e0e0"),
                          tickfont=dict(color="#e0e0e0")),
        ))
        # Add correlation values as text
        annotations = []
        for i in range(len(corr)):
            for j in range(len(corr)):
                annotations.append(dict(
                    x=corr.columns[j], y=corr.index[i],
                    text=f"{corr.values[i, j]:.2f}",
                    showarrow=False, font=dict(size=10, color="#e0e0e0"),
                ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=380, margin=dict(l=60, r=20, t=10, b=60),
            annotations=annotations,
            yaxis=dict(autorange="reversed"),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Signature Contribution by Grade Group</h3>',
                    unsafe_allow_html=True)

        sig_grade = sig_merged.copy()
        sig_grade["Grade_Label"] = "Grade " + sig_grade["ISUP_Grade_Group"].astype(str)

        fig = px.box(
            sig_grade, x="Signature", y="Contribution", color="Grade_Label",
            color_discrete_map={f"Grade {g}": c for g, c in GRADE_COLORS.items()},
            template=PLOT_TEMPLATE,
        )
        fig.update_layout(
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=380, margin=dict(l=50, r=20, t=10, b=60),
            yaxis=dict(title="Contribution", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title=""),
            legend=dict(orientation="h", yanchor="bottom", y=-0.25, xanchor="center", x=0.5,
                        font=dict(size=10, color="#e0e0e0"), title=""),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)
