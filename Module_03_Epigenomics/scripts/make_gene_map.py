import os
import gzip
import re
import pandas as pd

# Input: professor-provided GENCODE annotation
gtf_file = os.path.join(os.environ.get("OMICS_REFERENCE_DIR", "/scratch/Omics_in_practice/data"), "TSS_genes/gencode.v50.annotation.gtf.gz")

# Output: our own gene mapping table
output_file = "integration_UBTF/gene_id_map.tsv"

genes = []

# Read the compressed annotation
with gzip.open(gtf_file, "rt") as f:
    for line in f:

        # Skip comment lines
        if line.startswith("#"):
            continue

        columns = line.strip().split("\t")

        # Only keep gene entries
        if len(columns) < 9 or columns[2] != "gene":
            continue

        attributes = columns[8]

        # Extract gene ID and gene name
        gene_id = re.search(r'gene_id "([^"]+)"', attributes)
        gene_name = re.search(r'gene_name "([^"]+)"', attributes)

        if gene_id and gene_name:
            # Remove Ensembl version suffix
            stable_id = gene_id.group(1).split(".")[0]

            genes.append((stable_id, gene_name.group(1)))

# Build a mapping table
gene_map = pd.DataFrame(
    genes,
    columns=["gene_id", "Gene"]
).drop_duplicates()

# Save the mapping
gene_map.to_csv(output_file, sep="\t", index=False)

# Check potential ambiguities
ambiguous = (
    gene_map.groupby("Gene")["gene_id"].nunique() > 1
).sum()

print("Gene mapping created successfully")
print("Number of mapping rows:", len(gene_map))
print("Gene symbols with multiple Ensembl IDs:", ambiguous)
print(gene_map.head())
