import pandas as pd
from scipy.stats import spearmanr

# Folder containing our results
folder = "integration_UBTF/"

# Read the expressed-gene dataset
data = pd.read_csv(
    folder + "Integrated_table_TPM1.tsv",
    sep="\t"
)

# Variables to compare
marks = ["UBTF", "H3K27ac", "H3K4me3"]
variables = marks + ["mean_TPM"]

print("Number of genes analyzed:", len(data))

# 1. Calculate the Spearman correlation matrix
correlation = data[variables].corr(method="spearman")

print("\nSpearman correlation matrix:")
print(correlation.round(3))

# Save the correlation matrix
correlation.to_csv(
    folder + "Spearman_correlation_matrix.tsv",
    sep="\t"
)

# 2. Calculate correlations with gene expression
results = []

print("\nCorrelations with gene expression:")

for mark in marks:

    rho, p_value = spearmanr(
        data[mark],
        data["mean_TPM"]
    )

    print(
        f"{mark}: rho = {rho:.3f}, "
        f"p-value = {p_value:.3g}"
    )

    results.append({
        "Modification": mark,
        "Spearman_rho": rho,
        "p_value": p_value,
        "n_genes": len(data)
    })

# Save the results
results_table = pd.DataFrame(results)

results_table.to_csv(
    folder + "Expression_correlations.tsv",
    sep="\t",
    index=False
)

print("\nCorrelation analysis completed!")
