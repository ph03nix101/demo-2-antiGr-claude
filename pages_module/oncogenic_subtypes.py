"""
Oncogenic Subtypes Page
=======================
Subtype distribution, subtype × grade, subtype-specific mutations, co-occurrence.
"""

import streamlit as st
import plotly.express as px
import plotly.graph_objects as go
import pandas as pd
import numpy as np


PLOT_TEMPLATE = "plotly_dark"
SUBTYPE_COLORS = {
    "ERG Fusion":       "#00d4aa",
    "ETV1/ETV4 Fusion": "#7c4dff",
    "SPOP Mutant":      "#ff6b6b",
    "FOXA1 Mutant":     "#ffd93d",
    "IDH1 Mutant":      "#45b7d1",
    "Other":            "#8892a4",
}
GRADE_COLORS = ["#2ecc71", "#3498db", "#f1c40f", "#e67e22", "#e74c3c"]


def render(data: dict):
    clinical = data["clinical"]
    mutations = data["mutations"]

    st.markdown("""
    <div class="page-header">
        <h1>🔬 Oncogenic Subtypes</h1>
        <p>Molecular subtype classification and their mutation landscape</p>
    </div>
    """, unsafe_allow_html=True)

    # ── Row 1: Donut + Subtype × Grade ─────────────────────────────────
    col_a, col_b = st.columns(2)

    with col_a:
        st.markdown('<div class="section-card"><h3>Subtype Distribution</h3>', unsafe_allow_html=True)
        sub_counts = clinical["Oncogenic_Subtype"].value_counts()
        fig = go.Figure(go.Pie(
            labels=sub_counts.index,
            values=sub_counts.values,
            hole=0.55,
            marker=dict(colors=[SUBTYPE_COLORS.get(s, "#888") for s in sub_counts.index]),
            textinfo="label+percent",
            textfont=dict(size=11, color="#e0e0e0"),
            pull=[0.03] * len(sub_counts),
        ))
        fig.update_layout(
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)",
            height=380, margin=dict(l=10, r=10, t=10, b=10),
            showlegend=False,
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    with col_b:
        st.markdown('<div class="section-card"><h3>Subtype × ISUP Grade Group</h3>', unsafe_allow_html=True)
        cross = pd.crosstab(
            clinical["Oncogenic_Subtype"],
            clinical["ISUP_Grade_Group"],
        )
        cross_pct = cross.div(cross.sum(axis=1), axis=0) * 100

        fig = go.Figure()
        for i, grade in enumerate(sorted(cross.columns)):
            fig.add_trace(go.Bar(
                x=cross_pct.index,
                y=cross_pct[grade],
                name=f"Grade {grade}",
                marker_color=GRADE_COLORS[i],
            ))
        fig.update_layout(
            barmode="stack",
            template=PLOT_TEMPLATE,
            paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
            height=380, margin=dict(l=40, r=20, t=10, b=60),
            yaxis=dict(title="Percentage (%)", gridcolor="rgba(255,255,255,0.06)"),
            xaxis=dict(title="", tickangle=-25),
            legend=dict(orientation="h", yanchor="bottom", y=-0.28, xanchor="center", x=0.5,
                        font=dict(size=11, color="#e0e0e0")),
        )
        st.plotly_chart(fig, use_container_width=True)
        st.markdown('</div>', unsafe_allow_html=True)

    # ── Subtype-specific mutation heatmap ──────────────────────────────
    st.markdown('<div class="section-card"><h3>Subtype-Specific Mutation Frequency</h3>', unsafe_allow_html=True)

    merged = mutations.merge(clinical[["Patient_ID", "Oncogenic_Subtype"]], on="Patient_ID")
    subtype_gene = merged.groupby(["Oncogenic_Subtype", "Gene"]).size().reset_index(name="Count")
    subtype_sizes = clinical["Oncogenic_Subtype"].value_counts().to_dict()
    subtype_gene["Frequency"] = subtype_gene.apply(
        lambda r: r["Count"] / subtype_sizes.get(r["Oncogenic_Subtype"], 1) * 100, axis=1
    )

    pivot = subtype_gene.pivot(index="Gene", columns="Oncogenic_Subtype", values="Frequency").fillna(0)

    # Sort genes by max frequency
    pivot = pivot.loc[pivot.max(axis=1).sort_values(ascending=False).index]

    fig = go.Figure(go.Heatmap(
        z=pivot.values,
        x=pivot.columns.tolist(),
        y=pivot.index.tolist(),
        colorscale=[[0, "#0e1117"], [0.5, "#7c4dff"], [1, "#00d4aa"]],
        zmin=0, zmax=80,
        hovertemplate="Gene: %{y}<br>Subtype: %{x}<br>Frequency: %{z:.1f}%<extra></extra>",
        colorbar=dict(title="Freq %", titlefont=dict(color="#e0e0e0"),
                      tickfont=dict(color="#e0e0e0")),
    ))
    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=500, margin=dict(l=80, r=20, t=10, b=80),
        xaxis=dict(tickangle=-30),
        yaxis=dict(autorange="reversed"),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)

    # ── Co-occurrence matrix ───────────────────────────────────────────
    st.markdown('<div class="section-card"><h3>Gene Co-occurrence Matrix (Top 12 Genes)</h3>', unsafe_allow_html=True)

    top_genes = mutations["Gene"].value_counts().head(12).index.tolist()
    patient_gene_sets = mutations[mutations["Gene"].isin(top_genes)].groupby("Patient_ID")["Gene"].apply(set)

    co_matrix = pd.DataFrame(0, index=top_genes, columns=top_genes, dtype=float)
    for genes_set in patient_gene_sets:
        for g1 in genes_set:
            for g2 in genes_set:
                if g1 in top_genes and g2 in top_genes:
                    co_matrix.loc[g1, g2] += 1

    # Normalize by total patients
    co_matrix = co_matrix / len(clinical) * 100

    fig = go.Figure(go.Heatmap(
        z=co_matrix.values,
        x=co_matrix.columns.tolist(),
        y=co_matrix.index.tolist(),
        colorscale=[[0, "#0e1117"], [0.5, "#e74c3c"], [1, "#ffd93d"]],
        hovertemplate="Gene1: %{y}<br>Gene2: %{x}<br>Co-occurrence: %{z:.1f}%<extra></extra>",
        colorbar=dict(title="Co-occ %", titlefont=dict(color="#e0e0e0"),
                      tickfont=dict(color="#e0e0e0")),
    ))
    fig.update_layout(
        template=PLOT_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=450, margin=dict(l=80, r=20, t=10, b=80),
        yaxis=dict(autorange="reversed"),
    )
    st.plotly_chart(fig, use_container_width=True)
    st.markdown('</div>', unsafe_allow_html=True)
