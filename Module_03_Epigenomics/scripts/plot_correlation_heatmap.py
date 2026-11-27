import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# Folder containing our analysis results
folder = "integration_UBTF/"

# Read the Spearman correlation matrix
correlation = pd.read_csv(
    folder + "Spearman_correlation_matrix.tsv",
    sep="\t",
    index_col=0
)

# Derive the number of genes from the actual analysis input
n_genes = len(pd.read_csv(folder + "Integrated_table_TPM1.tsv", sep="\t"))

# Make the heatmap
plt.figure(figsize=(8, 6))

sns.heatmap(
    correlation,
    annot=True,
    fmt=".2f",
    cmap="coolwarm",
    vmin=-1,
    vmax=1,
    center=0,
    square=True,
    linewidths=0.5,
    cbar_kws={"label": "Spearman correlation"}
)

# Add a descriptive title
plt.title(
    "UBTF, Histone Modifications and Gene Expression\n"
    f"K562 cells (n = {n_genes:,} genes)"
)

plt.tight_layout()

# Save the figure
plt.savefig(
    folder + "UBTF_correlation_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.savefig(
    folder + "UBTF_correlation_heatmap.pdf",
    bbox_inches="tight"
)

plt.close()

print("Correlation heatmap saved successfully!")
