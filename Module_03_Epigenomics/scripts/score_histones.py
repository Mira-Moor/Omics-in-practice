import pandas as pd

# Histone modifications to analyze
histones = ["H3K27ac", "H3K4me3"]

# Process each histone modification
for histone in histones:

    # Input and output filenames
    input_file = f"integration_UBTF/{histone}_promoter_overlap.tsv"
    output_file = f"integration_UBTF/{histone}_gene_scores.tsv"

    # Read gene names and peak signal values
    data = pd.read_csv(
        input_file,
        sep="\t",
        header=None,
        usecols=[3, 10]
    )

    data.columns = ["Gene", histone]

    # Take maximum signal per gene
    gene_scores = data.groupby(
        "Gene", as_index=False
    )[histone].max()

    # Save the gene-level scores
    gene_scores.to_csv(
        output_file,
        sep="\t",
        index=False
    )

    # Print summary
    print(f"\nHistone: {histone}")
    print(f"Promoter-peak overlaps: {len(data)}")
    print(f"Genes with overlapping peaks: {len(gene_scores)}")
    print(gene_scores.head())
