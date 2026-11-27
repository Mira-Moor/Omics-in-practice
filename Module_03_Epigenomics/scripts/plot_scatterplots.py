import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

# Input and output folder
folder = "integration_UBTF/"

# Read the integrated expression data
data = pd.read_csv(
    folder + "Integrated_table_TPM1.tsv",
    sep="\t"
)

# Measurements to compare with expression
marks = ["UBTF", "H3K27ac", "H3K4me3"]

# Create one scatterplot for each measurement
for mark in marks:

    # Spearman correlation on the original values
    rho, p_value = spearmanr(
        data[mark],
        data["mean_TPM"]
    )

    # Log-transform values for visualization
    x = np.log10(1 + data[mark])
    y = np.log10(1 + data["mean_TPM"])

    plt.figure(figsize=(7, 5))

    plt.scatter(
        x,
        y,
        s=8,
        alpha=0.12,
        color="steelblue",
        edgecolors="none"
    )

    plt.xlabel(f"log10(1 + {mark} peak signal)")
    plt.ylabel("log10(1 + mean TPM)")

    plt.title(
        f"{mark} vs Gene Expression in K562\n"
        f"Spearman rho = {rho:.3f}, n = {len(data):,}"
    )

    plt.tight_layout()

    # Save figures
    plt.savefig(
        folder + f"{mark}_vs_expression.png",
        dpi=300
    )

    plt.savefig(
        folder + f"{mark}_vs_expression.pdf"
    )

    plt.close()

    print(f"{mark} scatterplot saved successfully!")

print("All scatterplots completed!")
