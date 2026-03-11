"""
Synthetic SAPCS (South African Prostate Cancer Study) Data Generator
===================================================================
Generates biologically realistic prostate cancer genomic data for dashboard demo.
"""

import numpy as np
import pandas as pd
from typing import Dict

SEED = 42
N_PATIENTS = 80

# ---------------------------------------------------------------------------
# Reference constants
# ---------------------------------------------------------------------------

DRIVER_GENES = [
    "TP53", "PTEN", "SPOP", "FOXA1", "CDH1", "RB1", "APC", "BRCA2",
    "ATM", "PIK3CA", "MED12", "IDH1", "KMT2C", "KMT2D", "CHD1",
    "AR", "CTNNB1", "MAP3K1", "ZFHX3", "NCOR1",
]

# Base mutation frequency per gene (higher-grade tumors get a multiplier)
GENE_BASE_FREQ = {
    "TP53": 0.20, "PTEN": 0.18, "SPOP": 0.12, "FOXA1": 0.08, "CDH1": 0.06,
    "RB1": 0.10, "APC": 0.05, "BRCA2": 0.07, "ATM": 0.08, "PIK3CA": 0.06,
    "MED12": 0.05, "IDH1": 0.03, "KMT2C": 0.09, "KMT2D": 0.07, "CHD1": 0.06,
    "AR": 0.10, "CTNNB1": 0.04, "MAP3K1": 0.04, "ZFHX3": 0.05, "NCOR1": 0.04,
}

# Grade-dependent frequency multiplier
GRADE_MULTIPLIER = {1: 0.6, 2: 0.8, 3: 1.0, 4: 1.3, 5: 1.7}

VARIANT_TYPES = ["Missense", "Nonsense", "Frameshift", "Splice Site", "In-frame Del"]
VARIANT_WEIGHTS = [0.55, 0.15, 0.12, 0.10, 0.08]

SUBTYPES = ["ERG Fusion", "ETV1/ETV4 Fusion", "SPOP Mutant",
            "FOXA1 Mutant", "IDH1 Mutant", "Other"]
SUBTYPE_WEIGHTS = [0.46, 0.10, 0.11, 0.03, 0.01, 0.29]

SIGNATURES = ["SBS1", "SBS5", "SBS8", "SBS18", "SBS40", "SBS44"]

PATHWAYS = {
    "PI3K/AKT/mTOR":        ["PTEN", "PIK3CA", "AKT1"],
    "DNA Damage Repair":    ["BRCA2", "ATM", "CDH1", "CHEK2"],
    "WNT/β-catenin":        ["APC", "CTNNB1", "RNF43"],
    "Cell Cycle / RB":      ["RB1", "TP53", "CDKN2A"],
    "Chromatin Remodeling": ["KMT2C", "KMT2D", "CHD1", "ARID1A"],
    "AR Signaling":         ["AR", "FOXA1", "NCOR1", "SPOP"],
    "MAPK/RAS":             ["MAP3K1", "BRAF", "KRAS"],
    "Epigenetic Regulation":["IDH1", "MED12", "ZFHX3", "TET2"],
}

# 96 trinucleotide contexts (simplified labels for SBS profile)
TRINUC_CONTEXTS = []
for sub in ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]:
    for five in ["A", "C", "G", "T"]:
        for three in ["A", "C", "G", "T"]:
            TRINUC_CONTEXTS.append(f"{five}[{sub}]{three}")


# ---------------------------------------------------------------------------
# Generator functions
# ---------------------------------------------------------------------------

def _generate_clinical(rng: np.random.Generator) -> pd.DataFrame:
    """Generate clinical/demographic data for patients."""
    patient_ids = [f"SAPCS-{i+1:03d}" for i in range(N_PATIENTS)]
    ages = rng.normal(66, 8, N_PATIENTS).astype(int).clip(45, 88)
    psa = np.round(rng.lognormal(2.5, 0.8, N_PATIENTS), 1).clip(1.0, 150.0)

    # ISUP Grade Group distribution skewed toward intermediate
    grade_groups = rng.choice(
        [1, 2, 3, 4, 5],
        size=N_PATIENTS,
        p=[0.15, 0.30, 0.25, 0.18, 0.12],
    )

    gleason_map = {1: "3+3=6", 2: "3+4=7", 3: "4+3=7", 4: "4+4=8", 5: "4+5=9"}
    gleason = [gleason_map[g] for g in grade_groups]

    t_stage_options = {
        1: ["T1c", "T2a"], 2: ["T2a", "T2b"], 3: ["T2b", "T2c"],
        4: ["T3a", "T3b"], 5: ["T3b", "T4"],
    }
    t_stage = [rng.choice(t_stage_options[g]) for g in grade_groups]

    # Higher grades → higher PSA
    psa = psa + grade_groups * rng.uniform(1, 4, N_PATIENTS)
    psa = np.round(psa, 1)

    # Ethnicity distribution representative of South Africa
    ethnicity = rng.choice(
        ["Black African", "Coloured", "White", "Indian/Asian"],
        size=N_PATIENTS,
        p=[0.60, 0.15, 0.18, 0.07],
    )

    return pd.DataFrame({
        "Patient_ID": patient_ids,
        "Age": ages,
        "PSA_ng_ml": psa,
        "ISUP_Grade_Group": grade_groups,
        "Gleason_Score": gleason,
        "T_Stage": t_stage,
        "Ethnicity": ethnicity,
    })


def _generate_subtypes(rng: np.random.Generator, clinical: pd.DataFrame) -> pd.DataFrame:
    """Assign oncogenic subtypes with constraints."""
    subtypes_arr = rng.choice(SUBTYPES, size=N_PATIENTS, p=SUBTYPE_WEIGHTS)
    clinical = clinical.copy()
    clinical["Oncogenic_Subtype"] = subtypes_arr
    return clinical


def _generate_mutation_matrix(rng: np.random.Generator, clinical: pd.DataFrame) -> pd.DataFrame:
    """Generate a gene × patient mutation matrix with variant types."""
    records = []
    for _, row in clinical.iterrows():
        pid = row["Patient_ID"]
        grade = row["ISUP_Grade_Group"]
        mult = GRADE_MULTIPLIER[grade]
        for gene in DRIVER_GENES:
            freq = min(GENE_BASE_FREQ[gene] * mult, 0.95)
            if rng.random() < freq:
                vtype = rng.choice(VARIANT_TYPES, p=VARIANT_WEIGHTS)
                records.append({"Patient_ID": pid, "Gene": gene, "Variant_Type": vtype})
    return pd.DataFrame(records)


def _generate_tmb(rng: np.random.Generator, clinical: pd.DataFrame,
                  mutations: pd.DataFrame) -> pd.DataFrame:
    """Generate TMB (mutations/Mb) correlated with grade and mutation count."""
    clinical = clinical.copy()
    mut_counts = mutations.groupby("Patient_ID").size().reindex(
        clinical["Patient_ID"], fill_value=0
    ).values

    base_tmb = rng.lognormal(1.0, 0.5, N_PATIENTS)
    grade_boost = clinical["ISUP_Grade_Group"].values * 0.8
    tmb = np.round(base_tmb + grade_boost + mut_counts * 0.3, 2).clip(0.5, 60.0)
    clinical["TMB_mutations_per_Mb"] = tmb
    clinical["Total_Mutations"] = mut_counts
    return clinical


def _generate_signatures(rng: np.random.Generator, clinical: pd.DataFrame) -> pd.DataFrame:
    """Generate mutational signature contributions per patient."""
    records = []
    for _, row in clinical.iterrows():
        pid = row["Patient_ID"]
        grade = row["ISUP_Grade_Group"]

        # Base weights (Dirichlet draw)
        alpha = np.array([3.0, 3.0, 2.0, 1.5, 2.0, 0.5])
        # Higher grades → more SBS8, SBS44
        if grade >= 4:
            alpha[2] += 2.0  # SBS8
            alpha[5] += 1.5  # SBS44
        weights = rng.dirichlet(alpha)

        for sig, w in zip(SIGNATURES, weights):
            records.append({
                "Patient_ID": pid,
                "Signature": sig,
                "Contribution": round(float(w), 4),
            })
    return pd.DataFrame(records)


def _generate_signature_profile(rng: np.random.Generator) -> pd.DataFrame:
    """Generate a 96-trinucleotide SBS profile (reference shape)."""
    records = []
    for sig in SIGNATURES:
        alpha = rng.uniform(0.1, 2.0, 96)
        probs = rng.dirichlet(alpha)
        for ctx, p in zip(TRINUC_CONTEXTS, probs):
            records.append({
                "Signature": sig,
                "Trinucleotide": ctx,
                "Probability": round(float(p), 6),
            })
    return pd.DataFrame(records)


def _generate_pathway_data(rng: np.random.Generator, clinical: pd.DataFrame,
                           mutations: pd.DataFrame) -> pd.DataFrame:
    """Calculate pathway-level alteration status per patient."""
    mutated_genes_per_patient = mutations.groupby("Patient_ID")["Gene"].apply(set).to_dict()
    records = []
    for _, row in clinical.iterrows():
        pid = row["Patient_ID"]
        patient_genes = mutated_genes_per_patient.get(pid, set())
        for pathway, genes in PATHWAYS.items():
            altered = bool(patient_genes & set(genes))
            # Add some noise: pathways can also be altered via CNA (not just mutations)
            if not altered and rng.random() < 0.08:
                altered = True
            records.append({
                "Patient_ID": pid,
                "Pathway": pathway,
                "Altered": altered,
            })
    return pd.DataFrame(records)


def _generate_pathway_enrichment(rng: np.random.Generator,
                                 pathway_data: pd.DataFrame) -> pd.DataFrame:
    """Calculate enrichment statistics per pathway."""
    records = []
    for pathway in PATHWAYS:
        subset = pathway_data[pathway_data["Pathway"] == pathway]
        freq = subset["Altered"].mean()
        # Simulate a p-value (lower for more commonly altered)
        pval = max(rng.exponential(0.01 / max(freq, 0.01)), 1e-15)
        pval = min(pval, 0.5)
        records.append({
            "Pathway": pathway,
            "Alteration_Frequency": round(freq, 3),
            "P_Value": pval,
            "Neg_Log10_P": round(-np.log10(pval), 2),
            "N_Genes": len(PATHWAYS[pathway]),
        })
    return pd.DataFrame(records).sort_values("P_Value")


# ---------------------------------------------------------------------------
# Main generator
# ---------------------------------------------------------------------------

def generate_all_data(seed: int = SEED) -> Dict[str, pd.DataFrame]:
    """Generate all synthetic datasets. Returns a dict of DataFrames."""
    rng = np.random.default_rng(seed)

    clinical = _generate_clinical(rng)
    clinical = _generate_subtypes(rng, clinical)
    mutations = _generate_mutation_matrix(rng, clinical)
    clinical = _generate_tmb(rng, clinical, mutations)
    signatures = _generate_signatures(rng, clinical)
    sig_profile = _generate_signature_profile(rng)
    pathway_patient = _generate_pathway_data(rng, clinical, mutations)
    pathway_enrichment = _generate_pathway_enrichment(rng, pathway_patient)

    return {
        "clinical": clinical,
        "mutations": mutations,
        "signatures": signatures,
        "signature_profile": sig_profile,
        "pathway_patient": pathway_patient,
        "pathway_enrichment": pathway_enrichment,
    }


if __name__ == "__main__":
    data = generate_all_data()
    for name, df in data.items():
        print(f"{name:25s}  shape={str(df.shape):12s}  columns={list(df.columns)}")
