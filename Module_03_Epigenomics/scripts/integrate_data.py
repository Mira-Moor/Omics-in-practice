import os
import pandas as pd

# Folder containing our analysis files
folder = "integration_UBTF/"

# 1. Read RNA-seq expression data
rna = pd.read_csv(
    os.path.join(os.environ.get("OMICS_REFERENCE_DIR", "/scratch/Omics_in_practice/data"), "RNAseq_polyA_K562/GRCh38-TPM.tsv"),
    sep="\t"
)

# Remove Ensembl version numbers
rna["gene_id"] = rna["gene"].str.replace(
    r"\.\d+$", "", regex=True
)

# 2. Calculate mean TPM across three replicates
replicates = [
    "K562RNAseqrep1",
    "K562RNAseqrep2",
    "K562RNAseqrep3"
]

rna[replicates] = rna[replicates].apply(
    pd.to_numeric, errors="raise"
)

rna["mean_TPM"] = rna[replicates].mean(axis=1)

# 3. Read the Ensembl-to-symbol mapping
mapping = pd.read_csv(
    folder + "gene_id_map.tsv",
    sep="\t"
)

# Exclude symbols linked to multiple Ensembl IDs
counts = mapping.groupby("Gene")["gene_id"].nunique()
ambiguous = counts[counts > 1].index

mapping = mapping[
    ~mapping["Gene"].isin(ambiguous)
]

# 4. Match RNA-seq genes with gene symbols
integrated = rna[
    ["gene_id", "mean_TPM"]
].merge(
    mapping,
    on="gene_id",
    how="inner",
    validate="one_to_one"
)

print("Unambiguously matched genes:", len(integrated))

# 5. Add UBTF and histone modification scores
for mark in ["UBTF", "H3K27ac", "H3K4me3"]:

    scores = pd.read_csv(
        folder + mark + "_gene_scores.tsv",
        sep="\t"
    )

    integrated = integrated.merge(
        scores,
        on="Gene",
        how="left",
        validate="one_to_one"
    )

    # Missing score means no promoter peak detected
    missing = integrated[mark].isna().sum()
    print(f"{mark}: {missing} genes without detected peaks")

    integrated[mark] = integrated[mark].fillna(0)

# 6. Arrange the columns
integrated = integrated[
    ["gene_id", "Gene", "mean_TPM",
     "UBTF", "H3K27ac", "H3K4me3"]
]

# 7. Save the complete integrated table
integrated.to_csv(
    folder + "Integrated_table.tsv",
    sep="\t",
    index=False
)

# 8. Filter genes with mean TPM >= 1
expressed = integrated[
    integrated["mean_TPM"] >= 1
].copy()

expressed.to_csv(
    folder + "Integrated_table_TPM1.tsv",
    sep="\t",
    index=False
)

# 9. Display summary
print("\nIntegration completed successfully!")
print("Total integrated genes:", len(integrated))
print("Genes with mean TPM >= 1:", len(expressed))
print("\nFirst five rows:")
print(expressed.head())
