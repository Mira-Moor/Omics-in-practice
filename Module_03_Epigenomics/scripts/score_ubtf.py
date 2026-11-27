import pandas as pd

# Input and output files
input_file = "integration_UBTF/UBTF_promoter_overlap.tsv"
output_file = "integration_UBTF/UBTF_gene_scores.tsv"

# Read gene names (column 4) and UBTF signal values (column 11)
data = pd.read_csv(input_file, sep="\t", header=None, usecols=[3, 10])
data.columns = ["Gene", "UBTF"]

# Calculate the maximum UBTF signal for each gene
gene_scores = data.groupby("Gene", as_index=False)["UBTF"].max()

# Save results as a tab-separated file
gene_scores.to_csv(output_file, sep="\t", index=False)

# Display a summary
print("Number of promoter-peak overlaps:", len(data))
print("Number of genes with UBTF binding:", len(gene_scores))
print(gene_scores.head())
